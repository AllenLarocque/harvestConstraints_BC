defineModule(sim, list(
  name = "harvestConstraints_BC",
  description = paste(
    "British Columbia land base for harvest planners, in the integrationSchemas schemas:",
    "the timber harvesting land base (`thlb`, matched to the official THLB area by default)",
    "and harvest-constraint zones with their rules (`harvestConstraints`). Layers and filters",
    "are those of timberSupply::harvestConstraintsBC(); area-share rules are kept as area",
    "shares so each planner can translate them."
  ),
  keywords = c("harvest", "constraints", "THLB", "British Columbia"),
  authors = c(
    person(c("Allen"), "Larocque", role = c("aut", "cre"),
           email = "38874024+AllenLarocque@users.noreply.github.com")
  ),
  childModules = character(0),
  version = list(harvestConstraints_BC = "0.0.3"),
  spatialExtent = terra::ext(rep(0, 4)),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md"),
  # init after the yield curves exist.
  loadOrder = list(after = c("Biomass_yieldTables")),
  reqdPkgs = list("data.table", "terra", "sf", "bcdata", "SpaDES.core",
                  "PredictiveEcology/timberSupply@development (>= 0.0.0.9005)",
                  "AllenLarocque/integrationSchemas@10e542c34c326820d4dd20d374f117730c82744a (>= 0.5.0)"),
  parameters = bindrows(
    defineParameter("greenupShare", "numeric", c(`3` = 0.026, `5` = 0.063, `6` = 0.085, `8.5` = 0.140), 0, 1,
                    paste("Share of a yield curve's maximum B at which a stand is taken to reach green-up",
                          "height, named by height (m); interpolated between heights. Calibrated on the",
                          "Southern Interior test-area curves of 2026-10-04 (balanceGrowth, initialB = 10; curves",
                          "with max B >= minMaxB) so the median green-up age is the",
                          "growth-intercept midpoint: 14, 21, 23.5 and 30 yr (Nigh 1999).")),
    defineParameter("minMaxB", "numeric", 6000, 0, NA,
                    paste("Curves whose maximum B (g/m2) is below this have no green-up age and are left",
                          "out of the class medians (the derived-THLB productivity rule).")),
    defineParameter("vegHeight", "numeric", 5, 3, 8.5,
                    paste("Visually effective green-up height (m) for visual quality objectives.",
                          "TSRs use 3-8.5 m by slope; one value here.")),
    defineParameter("vqoMaxDisturbed", "numeric", c(R = 0.03, PR = 0.10, M = 0.20), 0, 1,
                    paste("Maximum share of a visual quality class below `vegHeight`, by",
                          "REC_EVQO_CODE (midpoints in the 100 Mile House, Kamloops and Okanagan TSRs).",
                          "Kept as the rule's maxShare; belowAge is the class's median green-up age.",
                          "Preservation (P) is no harvest.")),
    defineParameter("cwHeight", "numeric", 6, 0, NA,
                    "Hydrological green-up height (m) in community watersheds."),
    defineParameter("cwMaxDisturbed", "numeric", 0.25, 0, 1,
                    paste("Maximum share of a community watershed below `cwHeight` (Kamloops 2015:",
                          "25.2% < 6.6 m; Okanagan 2017: 30% < 6 m).")),
    defineParameter("uwrConditionalRotation", "numeric",
                    c(`M-ODHE` = 160, `M-ORAM` = 150, `M-ALAM` = 120, `M-RATA-01` = 150), 1, NA,
                    paste("Rotation in conditional-harvest ungulate winter range, by SPECIES_1. Mule deer:",
                          "the 100 Mile House TSR's 120/160/200 by habitat class (middle). Goat: min 33%",
                          "> 100 yr gives 100 / 0.67. Moose and caribou: from the TSR cover rules.",
                          "No-harvest zones are always no harvest. Used as the rotationAge of one",
                          "`rotation` rule (zone) per species; species not listed are dropped.")),
    defineParameter("includeDeferrals", "logical", FALSE, NA, NA,
                    paste("Scenario: old-growth priority deferral areas as no harvest. Not in the base case",
                          "(100 Mile House TSR 2024).")),
    defineParameter("verbose", "numeric", 1, 0, NA, "Print the belowAge of each area-share zone (dropped rules are always reported)."),
    defineParameter("thlbMethod", "character", "matchArea", NA, NA,
                    paste("How the official THLB fraction becomes a 1/NA THLB: \"matchArea\" marks, per",
                          "management unit and within the cells it owns (a published-THLB TFL owns its",
                          "polygon; a TSA the rest of its polygon), the highest-fraction pixels until",
                          "the unit's official THLB area is matched (ties at the cutoff included);",
                          "\"threshold\" marks pixels with fraction >= thlbMinFraction (as",
                          "timberSupply::thlbBC()).")),
    defineParameter("thlbReadFailure", "character", "stop", NA, NA,
                    paste("What to do when a unit's official THLB cannot be downloaded or read:",
                          "\"stop\" stops init with a message naming the unit and the error;",
                          "\"yieldCurves\" uses the yield-curve rule on that unit's cells and",
                          "reports the unit with NA areas and the error in `note`. A unit with no",
                          "official polygon in the study area's bounding box is not a failure.")),
    defineParameter("thlbAge", "integer", 160L, 1L, NA,
                    paste("Stand age at which the yield-table biomass is compared with `thlbMinB`. The yield tables are",
                          "read only up to this age, so longer tables from Biomass_yieldTables change neither the",
                          "THLB nor the green-up ages.")),
    defineParameter("thlbMinB", "numeric", 6000, 0, NA,
                    paste("Total aboveground biomass (g/m2, all species) a yield curve must reach by `thlbAge`",
                          "to be harvestable. 6000 g/m2 is about 100 m3/ha, the low-productivity rule of",
                          "the 100 Mile House TSA Timber Supply Review (2024).")),
    defineParameter("thlbMinFraction", "numeric", 0.5, 0, 1,
                    "With thlbMethod \"threshold\", a pixel is in the official THLB if its THLB fraction is at least this."),
    defineParameter("availableTFLs", "character",
                    c("TFL1", "TFL3", "TFL19", "TFL23", "TFL26", "TFL30", "TFL38", "TFL41", "TFL49",
                      "TFL58", "TFL60"), NA, NA,
                    "Tree Farm Licences with a published THLB; other TFLs use the derived THLB."),
    defineParameter(".writeOutputs", "logical", TRUE, NA, NA,
                    paste("Write harvestConstraintZones.tif (when there are zones; an older one is removed",
                          "when there are none),",
                          "harvestConstraintRules.csv and thlbReport.csv to outputPath(sim)."))
  ),
  inputObjects = bindrows(
    expectsInput("rasterToMatch", "SpatRaster", "Template raster (NA outside the study area).",
                 sourceURL = NA),
    expectsInput("yieldTablesCumulative", "data.table",
                 "Yield curves: yieldTableIndex, age, speciesCode, biomass (g/m2). From Biomass_yieldTables.",
                 sourceURL = NA),
    expectsInput("yieldTablesId", "data.table", "pixelIndex to yieldTableIndex. From Biomass_yieldTables.",
                 sourceURL = NA)
  ),
  outputObjects = bindrows(
    createsOutput("harvestConstraints", "list",
                  paste("Harvest-constraint zones (1/NA SpatRaster layers, or NULL) and rules",
                        "(data.table, integrationSchemas::harvestConstraintRuleColumns()).")),
    createsOutput("thlb", "SpatRaster", "Timber harvesting land base: 1 = harvestable, NA = not."),
    createsOutput("thlbReport", "data.table",
                  "Per-unit THLB report (what thlbReport.csv holds); built in init so a cached init keeps it.")
  )
))

doEvent.harvestConstraints_BC <- function(sim, eventTime, eventType) {
  switch(
    eventType,
    init = {
      sim <- harvestConstraintsBCInit(sim)
      # Outputs are written in their own event, which is never cached, so a run
      # that takes init from the cache still writes them.
      sim <- scheduleEvent(sim, start(sim), "harvestConstraints_BC", "writeOutputs",
                           eventPriority = .first() + 1)
    },
    writeOutputs = {
      sim <- harvestConstraintsBCWrite(sim)
    },
    warning(noEventWarning(sim))
  )
  invisible(sim)
}

harvestConstraintsBCInit <- function(sim) {
  method <- match.arg(P(sim)$thlbMethod, c("threshold", "matchArea"))
  tables <- tablesToAge(sim$yieldTablesCumulative, P(sim)$thlbAge)
  th <- thlbBCMatched(sim$rasterToMatch, tables, sim$yieldTablesId,
                      destinationPath = file.path(inputPath(sim), "THLB"), method = method,
                      age = P(sim)$thlbAge, minB = P(sim)$thlbMinB,
                      minFraction = P(sim)$thlbMinFraction, availableTFLs = P(sim)$availableTFLs,
                      readFailure = P(sim)$thlbReadFailure)
  integrationSchemas::validateThlb(th$thlb, sim$rasterToMatch)
  sim$thlb <- th$thlb

  sim$harvestConstraints <- harvestConstraintsRulesBC(
    sim$rasterToMatch, tables, sim$yieldTablesId,
    greenupShare = P(sim)$greenupShare, minMaxB = P(sim)$minMaxB,
    vqoMaxDisturbed = P(sim)$vqoMaxDisturbed, vegHeight = P(sim)$vegHeight,
    cwMaxDisturbed = P(sim)$cwMaxDisturbed, cwHeight = P(sim)$cwHeight,
    uwrConditionalRotation = P(sim)$uwrConditionalRotation,
    includeDeferrals = P(sim)$includeDeferrals, verbose = P(sim)$verbose)

  sim$thlbReport <- th$report
  sim
}

harvestConstraintsBCWrite <- function(sim) {
  if (isTRUE(P(sim)$.writeOutputs)) {
    op <- outputPath(sim)
    dir.create(op, recursive = TRUE, showWarnings = FALSE)
    zonesFile <- file.path(op, "harvestConstraintZones.tif")
    if (!is.null(sim$harvestConstraints$zones)) {
      terra::writeRaster(sim$harvestConstraints$zones, zonesFile, overwrite = TRUE)
    } else if (file.exists(zonesFile)) {
      unlink(zonesFile)  # this module's file from an earlier run: no zones now
    }
    data.table::fwrite(sim$harvestConstraints$rules, file.path(op, "harvestConstraintRules.csv"))
    data.table::fwrite(sim$thlbReport, file.path(op, "thlbReport.csv"))
  }
  sim
}

# Offline fixtures. A 10 x 10 template (100 m pixels, BC Albers, 1 ha each).
# Columns 1-5 (x 0-500) use yield curve 1 (green-up at age 15), columns 6-10
# use curve 2 (green-up at age 25). Both curves reach 10000 g/m2 by age 100,
# so they pass minMaxB and thlb minB (6000 at age 160).

suppressPackageStartupMessages({
  library(terra)
  library(data.table)
})

moduleRoot <- function() {
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  stopifnot(file.exists(file.path(root, "harvestConstraints_BC.R")))
  root
}

# SpaDES sources R/ itself in a run; unit tests need the helpers directly.
local({
  for (f in list.files(file.path(moduleRoot(), "R"), "\\.R$", full.names = TRUE))
    source(f, local = FALSE)
})

template <- function() {
  terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
              crs = "EPSG:3005", vals = 1, names = "rasterToMatch")
}

# A rectangle polygon with attributes, in the template's CRS.
rect <- function(xmin, xmax, ymin, ymax, ...) {
  v <- terra::vect(terra::ext(xmin, xmax, ymin, ymax), crs = "EPSG:3005")
  attrs <- list(...)
  for (nm in names(attrs)) v[[nm]] <- attrs[[nm]]
  v
}

yieldFixture <- function(dropPixels = integer(0)) {
  ages <- 0:200
  curve <- function(id, start) {
    data.table(yieldTableIndex = id, age = ages, speciesCode = "Pinu_con",
               biomass = ifelse(ages < start, 0, 10000 * pmin(1, ages / 100)))
  }
  ytc <- rbind(curve(1L, 15), curve(2L, 25))
  col <- ((seq_len(100) - 1L) %% 10L) + 1L
  yid <- data.table(pixelIndex = seq_len(100), yieldTableIndex = ifelse(col <= 5L, 1L, 2L))
  yid <- yid[!pixelIndex %in% dropPixels]
  list(yieldTablesCumulative = ytc, yieldTablesId = yid)
}

layerNames <- c(
  parks = "WHSE_TANTALIS.TA_PARK_ECORES_PA_SVW",
  ogmaLegal = "WHSE_LAND_USE_PLANNING.RMP_OGMA_LEGAL_CURRENT_SVW",
  ogmaNonLegal = "WHSE_LAND_USE_PLANNING.RMP_OGMA_NON_LEGAL_CURRENT_SVW",
  wha = "WHSE_WILDLIFE_MANAGEMENT.WCP_WILDLIFE_HABITAT_AREA_POLY",
  uwr = "WHSE_WILDLIFE_MANAGEMENT.WCP_UNGULATE_WINTER_RANGE_SP",
  vli = "WHSE_FOREST_VEGETATION.REC_VISUAL_LANDSCAPE_INVENTORY",
  cws = "WHSE_WATER_MANAGEMENT.WLS_COMMUNITY_WS_PUB_SVW",
  deferral = "WHSE_FOREST_VEGETATION.OGSR_PRIORITY_DEF_AREA_CUR_SP"
)

# Mock timberSupply::bcLayer in timberSupply's namespace (so timberSupply's own
# functions see it too): returns layers[[id]], NULL for any other layer.
mockLayers <- function(layers = list(), env = parent.frame()) {
  testthat::local_mocked_bindings(
    bcLayer = function(id, rasterToMatch) layers[[id]],
    .package = "timberSupply", .env = env
  )
}

ruleArgs <- function() {
  list(greenupShare = c(`3` = 0.026, `5` = 0.063, `6` = 0.085, `8.5` = 0.140),
       minMaxB = 6000, vqoMaxDisturbed = c(R = 0.03, PR = 0.10, M = 0.20),
       vegHeight = 5, cwMaxDisturbed = 0.25, cwHeight = 6,
       uwrConditionalRotation = c(`M-ODHE` = 160, `M-ORAM` = 150, `M-ALAM` = 120,
                                  `M-RATA-01` = 150))
}

# Build zones and rules on the fixture and check the schema every time.
runRules <- function(yield = yieldFixture(), includeDeferrals = FALSE, verbose = 1) {
  rtm <- template()
  hc <- do.call(harvestConstraintsRulesBC,
                c(list(rasterToMatch = rtm,
                       yieldTablesCumulative = yield$yieldTablesCumulative,
                       yieldTablesId = yield$yieldTablesId),
                  ruleArgs(), list(includeDeferrals = includeDeferrals, verbose = verbose)))
  testthat::expect_silent(integrationSchemas::validateHarvestConstraints(hc, rtm))
  hc
}

zoneCells <- function(hc, layer) which(!is.na(terra::values(hc$zones[[layer]], mat = FALSE)))

# --- THLB fixtures ---------------------------------------------------------

# Fractions by row: top row 1.0 down to bottom row 0.1 (sum 55 pixels).
rowFractions <- function() rep(seq(1, 0.1, by = -0.1), each = 10)

fractionRaster <- function(vals) {
  r <- template()
  terra::values(r) <- vals
  names(r) <- "thlb_fact"
  r
}

emptyVect <- function() {
  v <- terra::vect()
  terra::crs(v) <- "EPSG:3005"
  v
}

# Mock bcAdminPolys and thlbOfficialBC in timberSupply's namespace.
# `fractions` is either one vector of 100 values (returned for any unit) or a
# list named by unit, each a vector of 100 values or the string "error" (that
# unit's read fails). A call for several units (the "threshold" path) combines
# them as thlbOfficialBC does: the first unit with a value > 0 wins.
mockThlb <- function(fractions, tsa = rect(0, 1000, 0, 1000, TSA_NUMBER = "40"),
                     tfl = emptyVect(), env = parent.frame()) {
  testthat::local_mocked_bindings(
    bcAdminPolys = function(rasterToMatch, layer = c("TSA", "TFL")) {
      if (match.arg(layer) == "TSA") tsa else tfl
    },
    thlbOfficialBC = function(rasterToMatch, units, destinationPath, fineFactor = 10L) {
      if (!is.list(fractions)) return(fractionRaster(fractions))
      out <- rep(NA_real_, 100)
      for (u in units) {
        f <- fractions[[u]]
        if (identical(f, "error")) stop("cannot download ", u)
        # as the real function: a unit with no polygon in the bbox leaves frac NULL
        if (identical(f, "empty")) {
          if (length(units) == 1L) stop("unable to find an inherited method for 'subst' (NULL)")
          next
        }
        if (is.null(f)) next
        take <- is.na(out) & f > 0
        out[take] <- f[take]
      }
      out[is.na(out)] <- 0
      fractionRaster(out)
    },
    .package = "timberSupply", .env = env
  )
}

# Fraction vector with `vals` in the given cells, 0 elsewhere.
cellFractions <- function(cells, vals) {
  f <- rep(0, 100)
  f[cells] <- vals
  f
}

colCells <- function(cols) sort(unlist(lapply(cols, function(cl) seq(cl, 100, by = 10))))

thlbCells <- function(r) which(!is.na(terra::values(r, mat = FALSE)) &
                                 terra::values(r, mat = FALSE) == 1)

# Write a fake official geodatabase for `unit` under destinationPath with the
# given polygons (e.g. one outside the template, for an empty unit).
writeOfficialGdb <- function(destinationPath, unit, v) {
  dir.create(file.path(destinationPath, unit), recursive = TRUE, showWarnings = FALSE)
  terra::writeVector(v, file.path(destinationPath, unit, paste0(unit, "_thlb.gdb")),
                     filetype = "OpenFileGDB", layer = paste0(unit, "_thlb"))
}

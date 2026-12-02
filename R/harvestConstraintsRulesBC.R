#' BC harvest-constraint zones and rules
#'
#' Reads the same BC Data Catalogue layers, with the same attribute filters, as
#' `timberSupply::harvestConstraintsBC()`, but keeps each constraint as a zone
#' (a 1/NA layer) plus a rule in the `harvestConstraints` schema of
#' integrationSchemas, instead of turning it into a rotation age. Area-share
#' rules (`maxShareBelowAge`) stay area shares, so each planner can translate
#' them its own way. A conditional-harvest ungulate winter range carries a
#' rotation for the zone, so it is a `rotation` rule (`rotationAge`), not a
#' per-pixel `minAge`.
#'
#' Zones are rasterized through `timberSupply::rotationLayer()` with a constant
#' field of 1, so their footprint is the one timberSupply uses. A layer that is
#' NULL or covers no pixel of `rasterToMatch` adds no zone. A `maxShareBelowAge`
#' rule whose `belowAge` is NA (no pixel of the zone has a green-up age) is
#' dropped, with its zone, and a message names the zone.
#'
#' `belowAge` is the median green-up age over the zone's pixels:
#' `timberSupply::classRotation(zone, ageGreenup, 1)`, i.e. the median that
#' `harvestConstraintsBC()` divides by the maximum share to get a rotation.
#'
#' @param rasterToMatch Template `SpatRaster` (NA outside the study area).
#' @param yieldTablesCumulative,yieldTablesId Yield curves and the pixel to curve
#'   key, from Biomass_yieldTables.
#' @param greenupShare,minMaxB,vqoMaxDisturbed,vegHeight,cwMaxDisturbed,cwHeight,uwrConditionalRotation,includeDeferrals
#'   As in `timberSupply::harvestConstraintsBC()`.
#' @param verbose Messages when > 0.
#' @return A validated `harvestConstraints` list (`zones`, `rules`).
harvestConstraintsRulesBC <- function(rasterToMatch, yieldTablesCumulative, yieldTablesId,
                                      greenupShare, minMaxB, vqoMaxDisturbed, vegHeight,
                                      cwMaxDisturbed, cwHeight, uwrConditionalRotation,
                                      includeDeferrals = FALSE, verbose = 1) {
  zones <- list()
  rules <- list()

  ## footprint (1/NA, not masked) of polygons v, as timberSupply rasterizes them
  footprint <- function(v, name) {
    if (!is.null(v) && nrow(v) > 0) {
      ## polygons wholly off the template would be cropped away with their fields
      bb <- terra::project(terra::as.polygons(terra::ext(rasterToMatch),
                                              crs = terra::crs(rasterToMatch)), terra::crs(v))
      v <- v[terra::is.related(v, bb, "intersects")]
    }
    if (!is.null(v) && nrow(v) > 0) {
      v <- v[, 0]
      v$one <- rep(1, nrow(v))
    }
    timberSupply::rotationLayer(v, "one", rasterToMatch, name)
  }
  addZone <- function(name, zone, type, category, source, minAge = NA_real_,
                      maxShare = NA_real_, belowAge = NA_real_, rotationAge = NA_real_) {
    zone <- terra::mask(zone, rasterToMatch)
    names(zone) <- name
    if (is.na(terra::global(zone, "max", na.rm = TRUE)[[1L]])) return(invisible())
    zones[[name]] <<- zone
    rules[[name]] <<- data.table::data.table(
      ruleID = paste0(name, ":", type), zoneLayer = name, type = type, category = category,
      minAge = as.numeric(minAge), maxShare = as.numeric(maxShare),
      belowAge = as.numeric(belowAge), rotationAge = as.numeric(rotationAge), source = source)
    invisible()
  }
  ## maxShareBelowAge zone: belowAge = median green-up age over the zone.
  ## A share of 0 allows no young stands at all: a noHarvest rule.
  addShareZone <- function(name, zone, ageGreenup, maxShare, category, source) {
    if (isTRUE(maxShare == 0))
      return(addZone(name, zone, "noHarvest", category, source))
    belowAge <- timberSupply::classRotation(zone, ageGreenup, 1)
    if (is.na(belowAge)) {
      message("harvestConstraintsRulesBC: zone ", name, " has no pixel with a green-up age;",
              " its rule (belowAge NA) is dropped")
      return(invisible())
    }
    if (verbose > 0)
      message("harvestConstraintsRulesBC: ", name, " maxShare ", maxShare,
              " below age ", round(belowAge, 1))
    addZone(name, zone, "maxShareBelowAge", category, source,
            maxShare = maxShare, belowAge = belowAge)
  }

  ## protected areas
  lyr <- "WHSE_TANTALIS.TA_PARK_ECORES_PA_SVW"
  addZone("protected", footprint(timberSupply::bcLayer(lyr, rasterToMatch), "protected"),
          "noHarvest", "protected", lyr)

  ## old-growth management areas, legal and non-legal combined
  lyrs <- c("WHSE_LAND_USE_PLANNING.RMP_OGMA_LEGAL_CURRENT_SVW",
            "WHSE_LAND_USE_PLANNING.RMP_OGMA_NON_LEGAL_CURRENT_SVW")
  ogma <- lapply(lyrs, timberSupply::bcLayer, rasterToMatch = rasterToMatch)
  have <- !vapply(ogma, is.null, logical(1))
  if (any(have)) {
    ogma <- do.call(rbind, lapply(ogma[have], function(v) v[, 0]))
    addZone("oldGrowthMgmtArea", footprint(ogma, "oldGrowthMgmtArea"), "noHarvest",
            "oldGrowth", paste(lyrs[have], collapse = "; "))
  }

  ## wildlife habitat areas: no-harvest zones only
  lyr <- "WHSE_WILDLIFE_MANAGEMENT.WCP_WILDLIFE_HABITAT_AREA_POLY"
  wha <- timberSupply::bcLayer(lyr, rasterToMatch)
  if (!is.null(wha)) {
    wha <- wha[wha$TIMBER_HARVEST_CODE %in% "NO HARVEST ZONE"]
    addZone("wildlifeHabitatNoHarvest", footprint(wha, "wildlifeHabitatNoHarvest"),
            "noHarvest", "wildlife", lyr)
  }

  ## ungulate winter range: no-harvest, and one rotation zone per listed SPECIES_1
  ## (the conditional-harvest rotation is a zone rotation, not a per-pixel age floor)
  lyr <- "WHSE_WILDLIFE_MANAGEMENT.WCP_UNGULATE_WINTER_RANGE_SP"
  uwr <- timberSupply::bcLayer(lyr, rasterToMatch)
  if (!is.null(uwr)) {
    noHarvest <- uwr$TIMBER_HARVEST_CODE %in% "NO HARVEST ZONE"
    addZone("ungulateWinterRange_noHarvest",
            footprint(uwr[noHarvest], "ungulateWinterRange_noHarvest"),
            "noHarvest", "wildlife", lyr)
    cond <- uwr[!noHarvest]
    rotationAge <- unname(uwrConditionalRotation[cond$SPECIES_1])
    cond <- cond[!is.na(rotationAge)]
    rotationAge <- rotationAge[!is.na(rotationAge)]
    species <- sort(unique(cond$SPECIES_1))
    zoneNames <- paste0("ungulateWinterRange_", gsub("[^A-Za-z0-9._-]", "_", species))
    if (anyDuplicated(zoneNames))
      stop("harvestConstraintsRulesBC: SPECIES_1 codes ",
           paste(species[zoneNames %in% zoneNames[duplicated(zoneNames)]], collapse = ", "),
           " give the same zone name once characters other than letters, digits, '.', '_'",
           " and '-' are replaced by '_'")
    for (k in seq_along(species)) {
      sp <- species[k]
      name <- zoneNames[k]
      addZone(name, footprint(cond[cond$SPECIES_1 == sp], name), "rotation", "wildlife", lyr,
              rotationAge = rotationAge[cond$SPECIES_1 == sp][1L])
    }
  }

  ## visual quality: P is no harvest; classes in vqoMaxDisturbed are area shares
  lyr <- "WHSE_FOREST_VEGETATION.REC_VISUAL_LANDSCAPE_INVENTORY"
  vli <- timberSupply::bcLayer(lyr, rasterToMatch)
  if (!is.null(vli)) {
    vli <- vli[vli$REC_EVQO_CODE %in% c("P", names(vqoMaxDisturbed))]
    classes <- intersect(c("P", names(vqoMaxDisturbed)), unique(vli$REC_EVQO_CODE))
    if (length(setdiff(classes, "P")))
      ageVEG <- timberSupply::greenupAge(rasterToMatch, yieldTablesCumulative, yieldTablesId,
                                         timberSupply::greenupShareAt(vegHeight, greenupShare),
                                         minMaxB)
    for (cls in classes) {
      name <- paste0("visualQuality_", cls)
      zone <- footprint(vli[vli$REC_EVQO_CODE == cls], name)
      if (cls == "P") {
        addZone(name, zone, "noHarvest", "visual", lyr)
      } else {
        addShareZone(name, zone, ageVEG, vqoMaxDisturbed[[cls]], "visual", lyr)
      }
    }
  }

  ## community watersheds
  lyr <- "WHSE_WATER_MANAGEMENT.WLS_COMMUNITY_WS_PUB_SVW"
  cws <- timberSupply::bcLayer(lyr, rasterToMatch)
  if (!is.null(cws)) {
    ageCW <- timberSupply::greenupAge(rasterToMatch, yieldTablesCumulative, yieldTablesId,
                                      timberSupply::greenupShareAt(cwHeight, greenupShare),
                                      minMaxB)
    addShareZone("communityWatershed", footprint(cws, "communityWatershed"), ageCW,
                 cwMaxDisturbed, "watershed", lyr)
  }

  ## old-growth priority deferrals (scenario)
  if (isTRUE(includeDeferrals)) {
    lyr <- "WHSE_FOREST_VEGETATION.OGSR_PRIORITY_DEF_AREA_CUR_SP"
    addZone("oldGrowthDeferral",
            footprint(timberSupply::bcLayer(lyr, rasterToMatch), "oldGrowthDeferral"),
            "noHarvest", "deferral", lyr)
  }

  hc <- if (length(zones)) {
    integrationSchemas::newHarvestConstraints(
      zones = terra::rast(unname(zones)),
      rules = data.table::rbindlist(unname(rules)))
  } else {
    integrationSchemas::newHarvestConstraints()
  }
  integrationSchemas::validateHarvestConstraints(hc, rasterToMatch)
  hc
}

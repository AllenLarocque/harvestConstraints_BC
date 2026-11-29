#' BC timber harvesting land base, matched to the official area
#'
#' The THLB as a 1/NA raster. Inside the coverage of a published official THLB
#' (TSAs, and the TFLs in `availableTFLs`), pixels are marked from the official
#' THLB fraction (`timberSupply::thlbOfficialBC()`); elsewhere a pixel is THLB if
#' its yield curve reaches `minB` by `age` (`timberSupply::thlbDerivedB()`).
#' The coverage logic and yield-curve fallback are those of
#' `timberSupply::thlbBC()`.
#'
#' - `"threshold"`: a pixel is THLB if its fraction (one `thlbOfficialBC()` call
#'   for all units, as `thlbBC()` makes) is at least `minFraction`. The raster is
#'   the one `timberSupply::thlbBC()` returns.
#' - `"matchArea"`: each unit's own fractions come from its own
#'   `thlbOfficialBC(rasterToMatch, unit, destinationPath)` call. First every
#'   covered cell is given to exactly one unit: a cell inside a published-THLB
#'   TFL polygon (read or not) belongs to that TFL; any other covered cell to the
#'   TSA whose polygon covers it. Each unit then ranks only the cells it owns,
#'   with its own fractions: the `N = round(sum(fraction))` owned cells with the
#'   highest fraction (> 0) are THLB, plus every cell tied at the cutoff, so the
#'   binary THLB area matches the unit's official THLB area in the study area (up
#'   to ties). The units' marks are disjoint; their union is the official THLB.
#'
#' A unit whose official THLB cannot be read (download or read error) stops the
#' function with a message naming the unit and the error when `readFailure =
#' "stop"` (the default). With `readFailure = "yieldCurves"`, that unit gets NA
#' in the report, with the error in `note`, and the cells it owns fall back to
#' the yield-curve rule. A unit whose geodatabase holds no polygon in the study
#' area's bounding box is not a failure: its fraction is 0 everywhere in its
#' coverage (as in the combined read): its pixels are THLB only where 0
#' qualifies ("threshold" with `minFraction = 0`). In `"threshold"`, a failure of
#' the combined read falls back to per-unit reads on the owned cells (then the
#' raster can differ from `thlbBC()`, which would stop).
#'
#' The report has one row per unit, from that unit's own fractions over the
#' cells it owns (under both methods): `officialArea_ha`, the sum of the
#' official polygons' `thlb_area_ha` inside the study area (polygons cut by the
#' study-area boundary count by their share of area inside; NA, with a `note`,
#' when the geodatabase cannot be read); `rasterisedArea_ha`, the sum of
#' fraction x cell area; `binaryArea_ha`, the area of the cells that unit marks;
#' `cutoff`, the smallest fraction it marks (NA if none); `targetCells`, `N`;
#' `markedCells`, the number of cells it marks; `tieOvershootCells`,
#' `markedCells - targetCells` under `"matchArea"` (cells added by ties at the
#' cutoff; NA under `"threshold"`); and `note`. Under `"threshold"` the rows
#' come from per-unit reads, so the official THLB is read twice (the downloads
#' are cached; the rasterization is repeated), and the rows can differ from the
#' combined raster where the combined read assigns an overlap differently.
#'
#' Areas are true cell areas on the ground, `terra::cellSize(rasterToMatch,
#' unit = "ha", transform = TRUE)`, so a conformal grid (e.g. Lambert Conformal
#' Conic) gives true hectares. `rasterToMatch` must have a projected CRS (WKT
#' containing a `PROJCRS`, also when wrapped in a compound or bound CRS; not
#' geographic or geocentric) in metres.
#'
#' @param rasterToMatch Template `SpatRaster` (NA outside the study area).
#' @param yieldTablesCumulative,yieldTablesId From Biomass_yieldTables.
#' @param destinationPath Folder for the official THLB downloads.
#' @param method `"threshold"` or `"matchArea"`.
#' @param age,minB,minFraction,availableTFLs As in `timberSupply::thlbBC()`.
#' @param readFailure `"stop"` (default) or `"yieldCurves"`: what to do when a
#'   unit's official THLB cannot be read.
#' @return `list(thlb, report)`.
thlbBCMatched <- function(rasterToMatch, yieldTablesCumulative, yieldTablesId, destinationPath,
                          method = c("threshold", "matchArea"), age = 160L, minB = 6000,
                          minFraction = 0.5,
                          availableTFLs = c("TFL1", "TFL3", "TFL19", "TFL23", "TFL26", "TFL30",
                                            "TFL38", "TFL41", "TFL49", "TFL58", "TFL60"),
                          readFailure = c("stop", "yieldCurves")) {
  method <- match.arg(method)
  readFailure <- match.arg(readFailure)
  wkt <- terra::crs(rasterToMatch)
  if (!grepl("PROJCRS[", wkt, fixed = TRUE) || terra::is.lonlat(rasterToMatch) ||
      !isTRUE(terra::linearUnits(rasterToMatch) == 1))
    stop("thlbBCMatched: rasterToMatch must have a projected CRS in metres (e.g. EPSG:3005), ",
         "not a geographic, geocentric or foot-based one, ",
         "so pixel areas are right")
  ## true area of each cell on the ground (ha); the grid need not be equal-area
  cellArea_ha <- terra::values(terra::cellSize(rasterToMatch, unit = "ha", transform = TRUE),
                               mat = FALSE)

  ## as timberSupply::thlbBC()
  tsa <- timberSupply::bcAdminPolys(rasterToMatch, "TSA")
  tfl <- timberSupply::bcAdminPolys(rasterToMatch, "TFL")
  tsaNumbers <- unique(as.integer(tsa$TSA_NUMBER))
  tsaUnits <- sprintf("tsa%02d", tsaNumbers)
  tflUnits <- intersect(unique(tfl$FOREST_FILE_ID), availableTFLs)
  units <- c(tsaUnits, tflUnits)
  covered <- terra::rasterize(tsa, rasterToMatch)
  noData <- tfl[!tfl$FOREST_FILE_ID %in% tflUnits]
  if (nrow(noData))
    covered <- terra::mask(covered, noData, inverse = TRUE)
  if (length(tflUnits))
    covered <- terra::cover(covered, terra::rasterize(tfl[tfl$FOREST_FILE_ID %in% tflUnits],
                                                      rasterToMatch))
  derived <- timberSupply::thlbDerivedB(rasterToMatch, yieldTablesCumulative, yieldTablesId,
                                        age, minB)
  inCover <- !is.na(terra::values(covered, mat = FALSE)) &
    !is.na(terra::values(rasterToMatch, mat = FALSE))
  nCell <- length(inCover)

  ## each unit's own fractions (NULL with a note when the read fails). A unit
  ## with no official polygon in the bbox makes thlbOfficialBC() fail (it has
  ## nothing to rasterize); when its geodatabase is there and holds no feature
  ## in the bbox, the unit has fraction 0, as in the combined read.
  readUnit <- function(u) {
    tryCatch({
      fr <- timberSupply::thlbOfficialBC(rasterToMatch, u, destinationPath)
      list(frac = terra::values(fr, mat = FALSE), note = NA_character_)
    },
             error = function(e) {
               if (identical(officialFeatureCount(u, rasterToMatch, destinationPath), 0L))
                 return(list(frac = rep(0, nCell), note = NA_character_))
               if (readFailure == "stop")
                 stop("thlbBCMatched: official THLB of ", u, " not read (",
                      conditionMessage(e), "). Retry later, or set thlbReadFailure = ",
                      "\"yieldCurves\" to use the yield-curve rule on its cells",
                      call. = FALSE)
               message("thlbBCMatched: official THLB of ", u, " not read (",
                       conditionMessage(e), "); its cells use the yield-curve rule")
               list(frac = NULL, note = paste0("official THLB not read: ", conditionMessage(e)))
             })
  }
  unitPoly <- function(i) {
    if (i <= length(tsaNumbers)) tsa[as.integer(tsa$TSA_NUMBER) %in% tsaNumbers[i]]
    else tfl[tfl$FOREST_FILE_ID %in% tflUnits[i - length(tsaNumbers)]]
  }
  inPoly <- function(i)
    !is.na(terra::values(terra::rasterize(unitPoly(i), rasterToMatch), mat = FALSE))
  isTFL <- seq_along(units) > length(tsaNumbers)

  ## cell ownership: each covered cell belongs to exactly one unit. A cell in a
  ## published-THLB TFL polygon (read or not) belongs to that TFL (TFL over TSA,
  ## as in the coverage); any other covered cell to the TSA whose polygon covers
  ## it. Where polygons of the same kind overlap, the first unit takes the cell.
  owned <- vector("list", length(units))
  taken <- !inCover
  for (i in c(which(isTFL), which(!isTFL))) {
    owned[[i]] <- inPoly(i) & !taken
    taken <- taken | owned[[i]]
  }

  markUnit <- function(f) {
    if (method == "threshold") return(f >= minFraction)
    n <- round(sum(f))
    if (n < 1) return(rep(FALSE, length(f)))
    cutoff <- sort(f[f > 0], decreasing = TRUE)[n]
    f >= cutoff & f > 0
  }

  ## each unit ranks (or thresholds) only its own cells, with its own fractions
  perUnit <- lapply(seq_along(units), function(i) {
    rd <- readUnit(units[i])
    if (is.null(rd$frac))
      return(list(frac = NULL, marked = NULL, note = rd$note))
    f <- rd$frac
    f[!owned[[i]] | is.na(f)] <- 0
    m <- markUnit(f) & owned[[i]]
    list(frac = f, marked = m, target = as.integer(round(sum(f))), note = rd$note)
  })

  ## official marks from the disjoint per-unit marks; NA (yield-curve rule)
  ## outside cover and on the cells of units that were not read
  combine <- function() {
    m <- rep(NA, nCell)
    m[inCover] <- FALSE
    for (i in seq_along(units)) {
      pu <- perUnit[[i]]
      if (is.null(pu$frac)) m[owned[[i]]] <- NA
      else m[pu$marked] <- TRUE
    }
    m
  }
  marked <- if (method == "threshold") {
    official <- tryCatch(timberSupply::thlbOfficialBC(rasterToMatch, units, destinationPath),
                         error = function(e) {
                           message("thlbBCMatched: combined official THLB read failed (",
                                   conditionMessage(e), "); using per-unit reads")
                           NULL
                         })
    if (is.null(official)) combine()
    else terra::values(terra::mask(official, covered), mat = FALSE) >= minFraction
  } else {
    combine()
  }

  ## as timberSupply::thlbBC(): official where covered, else the yield-curve rule
  officialMarked <- terra::setValues(terra::rast(rasterToMatch, nlyrs = 1), as.numeric(marked))
  thlb <- terra::cover(officialMarked == 1, derived == 1)
  thlb <- terra::mask(thlb, rasterToMatch)
  thlb <- terra::classify(thlb, cbind(0, NA))
  names(thlb) <- "thlb"

  report <- data.table::rbindlist(lapply(seq_along(units), function(i) {
    pu <- perUnit[[i]]
    oa <- officialAreaBC(units[i], rasterToMatch, destinationPath)
    note <- c(pu$note, oa$note)
    note <- if (all(is.na(note))) NA_character_ else paste(note[!is.na(note)], collapse = "; ")
    if (is.null(pu$frac)) {
      ras <- bin <- cut <- NA_real_
      target <- nMarked <- over <- NA_integer_
    } else {
      ras <- sum(pu$frac * cellArea_ha)
      bin <- sum(cellArea_ha[pu$marked])
      cut <- if (any(pu$marked)) min(pu$frac[pu$marked]) else NA_real_
      target <- pu$target
      nMarked <- sum(pu$marked)
      over <- if (method == "matchArea") max(0L, nMarked - target) else NA_integer_
    }
    data.table::data.table(unit = units[i], officialArea_ha = oa$area, rasterisedArea_ha = ras,
                           binaryArea_ha = bin, cutoff = cut, targetCells = target,
                           markedCells = nMarked, tieOvershootCells = as.integer(over),
                           note = note)
  }))
  list(thlb = thlb, report = report)
}

#' Official THLB area (ha) of one unit inside the study area
#'
#' Reads the unit's geodatabase downloaded by `timberSupply::thlbOfficialBC()`
#' (found the same way), keeps the polygons in the study area's bounding box
#' (EPSG:3005), reading only `thlb_area_ha`, and sums it: in full for polygons
#' wholly inside the study area, scaled by the share of area inside for polygons
#' across its boundary. Polygons with NA `thlb_area_ha` are dropped and noted.
#' @return `list(area, note)`; `area` is NA when the geodatabase is not readable.
officialAreaBC <- function(unit, rasterToMatch, destinationPath) {
  gdb <- list.files(destinationPath, paste0("^", unit, "_thlb\\.gdb$"), recursive = TRUE,
                    include.dirs = TRUE, full.names = TRUE, ignore.case = TRUE)[1]
  fail <- function(why) {
    message("thlbBCMatched: official THLB of ", unit, " not readable (", why,
            "); officialArea_ha is NA")
    list(area = NA_real_, note = paste0("official THLB vector not readable: ", why))
  }
  if (is.na(gdb)) return(fail("no geodatabase in destinationPath"))
  tryCatch({
    bb <- terra::project(terra::as.polygons(terra::ext(rasterToMatch),
                                            crs = terra::crs(rasterToMatch)), "EPSG:3005")
    lyr <- terra::vector_layers(gdb)[1]
    v <- terra::vect(gdb, filter = bb, query = paste0("SELECT thlb_area_ha FROM \"", lyr, "\""))
    if (!"thlb_area_ha" %in% names(v)) return(fail("no thlb_area_ha field"))
    nNA <- sum(is.na(v$thlb_area_ha))
    note <- if (nNA) paste(nNA, "polygon(s) with NA thlb_area_ha dropped") else NA_character_
    v <- v[!is.na(v$thlb_area_ha)]
    if (nrow(v) == 0) return(list(area = 0, note = note))
    sa <- terra::as.polygons(terra::ifel(is.na(rasterToMatch), NA, 1))
    sa <- terra::project(sa, terra::crs(v))
    ## polygons wholly inside count in full; only those across the boundary are cut
    whole <- terra::is.related(v, sa, "coveredby")
    area <- sum(v$thlb_area_ha[whole])
    edge <- v[!whole]
    if (nrow(edge)) {
      edge$fullArea <- terra::expanse(edge, transform = FALSE)
      inside <- terra::intersect(edge, sa[, 0])
      if (nrow(inside))
        area <- area + sum(inside$thlb_area_ha * terra::expanse(inside, transform = FALSE) /
                             inside$fullArea)
    }
    list(area = area, note = note)
  }, error = function(e) fail(conditionMessage(e)))
}

#' Number of official THLB polygons of one unit in the study area's bbox
#'
#' @return An integer, or NA when the geodatabase is missing or unreadable.
officialFeatureCount <- function(unit, rasterToMatch, destinationPath) {
  gdb <- list.files(destinationPath, paste0("^", unit, "_thlb\\.gdb$"), recursive = TRUE,
                    include.dirs = TRUE, full.names = TRUE, ignore.case = TRUE)[1]
  if (is.na(gdb)) return(NA_integer_)
  tryCatch({
    bb <- terra::project(terra::as.polygons(terra::ext(rasterToMatch),
                                            crs = terra::crs(rasterToMatch)), "EPSG:3005")
    as.integer(nrow(terra::vect(gdb, filter = bb, what = "attributes")))
  }, error = function(e) NA_integer_)
}

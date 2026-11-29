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
#'   `thlbOfficialBC(rasterToMatch, unit, destinationPath)` call. Within the unit,
#'   the `N = round(sum(fraction))` pixels with the highest fraction (> 0) are
#'   THLB, plus every pixel tied at the cutoff, so the binary THLB area matches
#'   the unit's official THLB area in the study area (up to ties). Units are then
#'   combined: a pixel is THLB if any unit marks it.
#'
#' A unit whose official THLB cannot be read (download or read error) gets NA
#' in the report, with the error in `note`, and its pixels (its admin polygon)
#' fall back to the yield-curve rule, except where a unit that was read covers
#' them. In
#' `"threshold"`, a failure of the combined read falls back to per-unit reads
#' (then the raster can differ from `thlbBC()`, which would stop).
#'
#' The report has one row per unit, from that unit's own fractions:
#' `officialArea_ha`, the sum of the official polygons' `thlb_area_ha` inside the
#' study area (polygons cut by the study-area boundary count by their share of
#' area inside; NA, with a `note`, when the geodatabase cannot be read);
#' `rasterisedArea_ha`, the sum of fraction x pixel area over covered pixels;
#' `binaryArea_ha`, the area of the pixels that unit marks; `cutoff`, the
#' smallest fraction it marks (NA if none); and `note`. The report is built from
#' per-unit reads under both methods, so "threshold" reads the official THLB
#' twice (the downloads are cached; the rasterization is repeated).
#'
#' Areas use the pixel size, so `rasterToMatch` must have a projected CRS in
#' metres (an equal-area projection such as BC Albers gives true areas).
#'
#' @param rasterToMatch Template `SpatRaster` (NA outside the study area).
#' @param yieldTablesCumulative,yieldTablesId From Biomass_yieldTables.
#' @param destinationPath Folder for the official THLB downloads.
#' @param method `"threshold"` or `"matchArea"`.
#' @param age,minB,minFraction,availableTFLs As in `timberSupply::thlbBC()`.
#' @return `list(thlb, report)`.
thlbBCMatched <- function(rasterToMatch, yieldTablesCumulative, yieldTablesId, destinationPath,
                          method = c("threshold", "matchArea"), age = 160L, minB = 6000,
                          minFraction = 0.5,
                          availableTFLs = c("TFL1", "TFL3", "TFL19", "TFL23", "TFL26", "TFL30",
                                            "TFL38", "TFL41", "TFL49", "TFL58", "TFL60")) {
  method <- match.arg(method)
  if (terra::is.lonlat(rasterToMatch) || !isTRUE(terra::linearUnits(rasterToMatch) == 1))
    stop("thlbBCMatched: rasterToMatch must have a projected CRS in metres (e.g. EPSG:3005) ",
         "so pixel areas are right")
  pixelArea_ha <- prod(terra::res(rasterToMatch)) / 1e4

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

  ## each unit's own fractions (NULL with a note when the read fails)
  readUnit <- function(u) {
    tryCatch(list(frac = terra::values(timberSupply::thlbOfficialBC(rasterToMatch, u,
                                                                     destinationPath),
                                       mat = FALSE), note = NA_character_),
             error = function(e) {
               message("thlbBCMatched: official THLB of ", u, " not read (",
                       conditionMessage(e), "); its pixels use the yield-curve rule")
               list(frac = NULL, note = paste0("official THLB not read: ", conditionMessage(e)))
             })
  }
  unitPoly <- function(i) {
    if (i <= length(tsaNumbers)) tsa[as.integer(tsa$TSA_NUMBER) %in% tsaNumbers[i]]
    else tfl[tfl$FOREST_FILE_ID %in% tflUnits[i - length(tsaNumbers)]]
  }
  markUnit <- function(f) {
    if (method == "threshold") return(f >= minFraction)
    n <- min(round(sum(f)), sum(f > 0))
    if (n < 1) return(rep(FALSE, length(f)))
    cutoff <- sort(f[f > 0], decreasing = TRUE)[n]
    f >= cutoff & f > 0
  }

  perUnit <- lapply(seq_along(units), function(i) {
    rd <- readUnit(units[i])
    if (is.null(rd$frac))
      return(list(frac = NULL, marked = NULL, note = rd$note))
    f <- rd$frac
    f[!inCover | is.na(f)] <- 0
    list(frac = f, marked = markUnit(f), note = rd$note)
  })

  ## official marks: TRUE if any unit marks; NA (yield-curve rule) outside cover
  ## and in failed units' polygons that no unit marks
  combine <- function() {
    m <- rep(NA, nCell)
    m[inCover] <- FALSE
    ok <- !vapply(perUnit, function(pu) is.null(pu$frac), logical(1))
    if (any(!ok)) {
      inPoly <- function(i) !is.na(terra::values(terra::rasterize(unitPoly(i), rasterToMatch),
                                                 mat = FALSE))
      failed <- Reduce(`|`, lapply(which(!ok), inPoly))
      ## pixels of a unit that was read stay on that unit's marks
      if (any(ok)) failed <- failed & !Reduce(`|`, lapply(which(ok), inPoly))
      m[failed & m %in% FALSE] <- NA
    }
    for (pu in perUnit) if (!is.null(pu$marked)) m[pu$marked] <- TRUE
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
    } else {
      ras <- sum(pu$frac) * pixelArea_ha
      bin <- sum(pu$marked) * pixelArea_ha
      cut <- if (any(pu$marked)) min(pu$frac[pu$marked]) else NA_real_
    }
    data.table::data.table(unit = units[i], officialArea_ha = oa$area, rasterisedArea_ha = ras,
                           binaryArea_ha = bin, cutoff = cut, note = note)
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

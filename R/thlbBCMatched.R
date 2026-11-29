#' BC timber harvesting land base, matched to the official area
#'
#' The THLB as a 1/NA raster. Inside the coverage of a published official THLB
#' (TSAs, and the TFLs in `availableTFLs`), pixels are marked from the official
#' THLB fraction (`timberSupply::thlbOfficialBC()`); elsewhere a pixel is THLB if
#' its yield curve reaches `minB` by `age` (`timberSupply::thlbDerivedB()`).
#' The coverage logic and yield-curve fallback are those of
#' `timberSupply::thlbBC()`.
#'
#' - `"threshold"`: a pixel is THLB if its fraction is at least `minFraction`.
#'   The raster is the one `timberSupply::thlbBC()` returns.
#' - `"matchArea"`: per management unit, the `N = round(sum(fraction))` pixels
#'   with the highest fraction (> 0) are THLB, plus every pixel tied at the
#'   cutoff, so the binary THLB area matches the unit's official THLB area in
#'   the study area (up to ties). Each pixel belongs to the first unit whose
#'   polygon covers its centre, in the order TSAs then TFLs, the precedence that
#'   `thlbOfficialBC()` uses when units overlap.
#'
#' The report has one row per unit: `officialArea_ha`, the sum of the official
#' polygons' `thlb_area_ha` inside the study area (polygons cut by the study-area
#' boundary count by their share of area inside; NA, with a `note`, when the
#' downloaded geodatabase cannot be read); `rasterisedArea_ha`, the sum of
#' fraction x pixel area over the unit's pixels; `binaryArea_ha`, the area of the
#' unit's pixels marked from the official fraction; and `cutoff`, the smallest
#' fraction marked (NA if none).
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

  ## as timberSupply::thlbBC()
  tsa <- timberSupply::bcAdminPolys(rasterToMatch, "TSA")
  tfl <- timberSupply::bcAdminPolys(rasterToMatch, "TFL")
  tsaNumbers <- unique(as.integer(tsa$TSA_NUMBER))
  tsaUnits <- sprintf("tsa%02d", tsaNumbers)
  tflUnits <- intersect(unique(tfl$FOREST_FILE_ID), availableTFLs)
  units <- c(tsaUnits, tflUnits)
  official <- timberSupply::thlbOfficialBC(rasterToMatch, units, destinationPath)
  covered <- terra::rasterize(tsa, rasterToMatch)
  noData <- tfl[!tfl$FOREST_FILE_ID %in% tflUnits]
  if (nrow(noData))
    covered <- terra::mask(covered, noData, inverse = TRUE)
  if (length(tflUnits))
    covered <- terra::cover(covered, terra::rasterize(tfl[tfl$FOREST_FILE_ID %in% tflUnits],
                                                      rasterToMatch))
  official <- terra::mask(official, covered)
  derived <- timberSupply::thlbDerivedB(rasterToMatch, yieldTablesCumulative, yieldTablesId,
                                        age, minB)

  frac <- terra::values(official, mat = FALSE)
  inArea <- !is.na(terra::values(rasterToMatch, mat = FALSE))

  ## unit of each pixel: first unit (TSAs, then TFLs) whose polygon covers it
  unitOf <- rep(NA_integer_, length(frac))
  unitPolys <- c(lapply(tsaNumbers, function(n) tsa[as.integer(tsa$TSA_NUMBER) %in% n]),
                 lapply(tflUnits, function(u) tfl[tfl$FOREST_FILE_ID %in% u]))
  for (i in seq_along(unitPolys)) {
    hit <- !is.na(terra::values(terra::rasterize(unitPolys[[i]], rasterToMatch), mat = FALSE))
    unitOf[hit & is.na(unitOf)] <- i
  }
  unitOf[is.na(frac) | !inArea] <- NA_integer_

  marked <- if (method == "threshold") {
    frac >= minFraction
  } else {
    m <- rep(NA, length(frac))
    m[!is.na(frac)] <- FALSE
    for (i in seq_along(units)) {
      f <- frac[which(unitOf == i)]
      n <- min(round(sum(f)), sum(f > 0))
      if (n > 0) {
        cutoff <- sort(f[f > 0], decreasing = TRUE)[n]
        m[which(unitOf == i & frac >= cutoff & frac > 0)] <- TRUE
      }
    }
    m
  }

  ## as timberSupply::thlbBC(): official where covered, else the yield-curve rule
  officialMarked <- terra::setValues(terra::rast(rasterToMatch, nlyrs = 1), as.numeric(marked))
  thlb <- terra::cover(officialMarked == 1, derived == 1)
  thlb <- terra::mask(thlb, rasterToMatch)
  thlb <- terra::classify(thlb, cbind(0, NA))
  names(thlb) <- "thlb"

  ## report
  pixelArea <- if (terra::is.lonlat(rasterToMatch)) {
    terra::values(terra::cellSize(rasterToMatch, unit = "ha"), mat = FALSE)
  } else {
    rep(prod(terra::res(rasterToMatch)) / 1e4, length(frac))
  }
  report <- data.table::rbindlist(lapply(seq_along(units), function(i) {
    idx <- which(unitOf == i)
    hit <- idx[marked[idx] %in% TRUE]
    oa <- officialAreaBC(units[i], rasterToMatch, destinationPath)
    data.table::data.table(
      unit = units[i], officialArea_ha = oa$area,
      rasterisedArea_ha = sum(frac[idx] * pixelArea[idx]),
      binaryArea_ha = sum(pixelArea[hit]),
      cutoff = if (length(hit)) min(frac[hit]) else NA_real_,
      note = oa$note)
  }))
  if (!nrow(report))
    report <- data.table::data.table(unit = character(), officialArea_ha = numeric(),
                                     rasterisedArea_ha = numeric(), binaryArea_ha = numeric(),
                                     cutoff = numeric(), note = character())
  list(thlb = thlb, report = report)
}

#' Official THLB area (ha) of one unit inside the study area
#'
#' Reads the unit's geodatabase downloaded by `timberSupply::thlbOfficialBC()`
#' (found the same way), keeps the polygons in the study area's bounding box
#' (EPSG:3005), cuts them to the study area and sums `thlb_area_ha` scaled by
#' each polygon's share of area inside.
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
    v <- terra::vect(gdb, filter = bb)
    if (!"thlb_area_ha" %in% names(v)) return(fail("no thlb_area_ha field"))
    if (nrow(v) == 0) return(list(area = 0, note = NA_character_))
    sa <- terra::as.polygons(terra::ifel(is.na(rasterToMatch), NA, 1))
    sa <- terra::project(sa, terra::crs(v))
    v$fullArea <- terra::expanse(v)
    v <- v[, c("thlb_area_ha", "fullArea")]
    inside <- terra::intersect(v, sa[, 0])
    area <- if (nrow(inside)) {
      sum(inside$thlb_area_ha * terra::expanse(inside) / inside$fullArea, na.rm = TRUE)
    } else 0
    list(area = area, note = NA_character_)
  }, error = function(e) fail(conditionMessage(e)))
}

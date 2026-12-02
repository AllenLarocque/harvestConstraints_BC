runThlb <- function(method, yield = yieldFixture(), ...) {
  rtm <- template()
  out <- thlbBCMatched(rtm, yield$yieldTablesCumulative, yield$yieldTablesId,
                       destinationPath = tempfile("thlb_"), method = method, ...)
  expect_silent(integrationSchemas::validateThlb(out$thlb, rtm))
  out
}

test_that("threshold marks the rows with fraction >= 0.5 (60 pixels)", {
  mockThlb(rowFractions())
  out <- suppressMessages(runThlb("threshold"))
  expect_identical(thlbCells(out$thlb), 1:60)
  expect_equal(out$report$cutoff, 0.5)
  expect_equal(out$report$binaryArea_ha, 60)
  expect_equal(out$report$rasterisedArea_ha, 55)
})

test_that("matchArea marks the 55 highest-fraction pixels, with ties at the cutoff (60)", {
  mockThlb(rowFractions())
  out <- suppressMessages(runThlb("matchArea"))
  expect_identical(thlbCells(out$thlb), 1:60)
  rp <- out$report
  expect_identical(names(rp)[1:5], c("unit", "officialArea_ha", "rasterisedArea_ha",
                                     "binaryArea_ha", "cutoff"))
  expect_identical(rp$unit, "tsa40")
  expect_equal(rp$cutoff, 0.5)
  expect_equal(rp$rasterisedArea_ha, 55)
  expect_equal(rp$binaryArea_ha, 60)  # 5 ha overshoot from the tie
  expect_identical(rp$targetCells, 55L)
  expect_identical(rp$markedCells, 60L)
  expect_identical(rp$tieOvershootCells, 5L)
  expect_true(is.na(rp$officialArea_ha))  # no gdb in destinationPath
  expect_match(rp$note, "not readable")
})

test_that("matchArea without ties marks exactly round(sum(fraction)) pixels; zeros never", {
  fr <- c(seq(1, 0.1, by = -0.05), rep(0, 81))  # 19 distinct values, sum 10.45
  mockThlb(fr)
  out <- suppressMessages(runThlb("matchArea"))
  expect_identical(thlbCells(out$thlb), 1:10)
  expect_equal(out$report$cutoff, 0.55)
  expect_equal(out$report$binaryArea_ha, 10)
  expect_identical(out$report$targetCells, 10L)
  expect_identical(out$report$markedCells, 10L)
  expect_identical(out$report$tieOvershootCells, 0L)
  thr <- suppressMessages(runThlb("threshold"))
  expect_false(any(thlbCells(thr$thlb) > 19))
})

test_that("a unit whose fractions round to zero marks nothing", {
  mockThlb(c(0.3, rep(0, 99)))
  out <- suppressMessages(runThlb("matchArea"))
  expect_length(thlbCells(out$thlb), 0L)
  expect_true(is.na(out$report$cutoff))
  expect_equal(out$report$binaryArea_ha, 0)
})

test_that("a pixel outside coverage with a productive yield curve is marked by both methods", {
  # TSA covers columns 1-9; column 10 falls back to the yield-curve rule.
  mockThlb(rowFractions(), tsa = rect(0, 900, 0, 1000, TSA_NUMBER = "40"))
  yield <- yieldFixture(dropPixels = 100)  # bottom-right pixel: no yield curve
  for (m in c("threshold", "matchArea")) {
    out <- suppressMessages(runThlb(m, yield))
    v <- terra::values(out$thlb, mat = FALSE)
    expect_equal(v[90], 1)          # fraction 0.2, outside coverage, productive curve
    expect_true(is.na(v[100]))      # outside coverage, no yield curve
    expect_true(is.na(v[89]))       # inside coverage, fraction 0.2
  }
})

test_that("an unproductive yield curve outside coverage is not marked", {
  mockThlb(rowFractions(), tsa = rect(0, 900, 0, 1000, TSA_NUMBER = "40"))
  out <- suppressMessages(runThlb("matchArea", minB = 20000))
  expect_true(is.na(terra::values(out$thlb, mat = FALSE)[10]))
})

test_that("threshold equals timberSupply::thlbBC, including TFL coverage", {
  tfl <- rbind(rect(900, 1000, 0, 1000, FOREST_FILE_ID = "TFL49"),
               rect(700, 800, 0, 1000, FOREST_FILE_ID = "TFL99"))
  mockThlb(rowFractions(), tsa = rect(0, 900, 0, 1000, TSA_NUMBER = "40"), tfl = tfl)
  yield <- yieldFixture(dropPixels = c(8, 18, 28))
  rtm <- template()
  dp <- tempfile("thlb_")
  ref <- timberSupply::thlbBC(rtm, yield$yieldTablesCumulative, yield$yieldTablesId,
                              destinationPath = dp)
  out <- suppressMessages(thlbBCMatched(rtm, yield$yieldTablesCumulative, yield$yieldTablesId,
                                        destinationPath = dp, method = "threshold"))
  expect_identical(terra::values(out$thlb, mat = FALSE), terra::values(ref, mat = FALSE))
  expect_identical(names(out$thlb), names(ref))
  expect_setequal(out$report$unit, c("tsa40", "TFL49"))
  # TFL99 (no published THLB) pixels use the yield-curve rule: column 8, rows 1-3 have no curve
  v <- terra::values(out$thlb, mat = FALSE)
  expect_true(all(is.na(v[c(8, 18, 28)])))
  expect_true(all(v[seq(38, 98, by = 10)] == 1))
  mt <- suppressMessages(thlbBCMatched(rtm, yield$yieldTablesCumulative, yield$yieldTablesId,
                                       destinationPath = dp, method = "matchArea"))
  expect_identical(terra::values(mt$thlb, mat = FALSE)[seq(8, 98, by = 10)],
                   v[seq(8, 98, by = 10)])
})

test_that("officialArea_ha sums thlb_area_ha of the unit's polygons inside the study area", {
  mockThlb(rowFractions())
  dp <- tempfile("thlb_")
  dir.create(file.path(dp, "tsa40"), recursive = TRUE)
  v <- rbind(rect(0, 500, 0, 1000, thlb_area_ha = 30),      # wholly inside
             rect(500, 1500, 0, 1000, thlb_area_ha = 40))   # half inside
  terra::writeVector(v, file.path(dp, "tsa40", "tsa40_thlb.gdb"), filetype = "OpenFileGDB",
                     layer = "tsa40_thlb")
  yield <- yieldFixture()
  out <- suppressMessages(thlbBCMatched(template(), yield$yieldTablesCumulative,
                                        yield$yieldTablesId, destinationPath = dp,
                                        method = "matchArea"))
  expect_equal(out$report$officialArea_ha, 30 + 20)
  expect_true(is.na(out$report$note) || !nzchar(out$report$note))
})

test_that("an unknown method stops", {
  mockThlb(rowFractions())
  expect_error(runThlb("nearest"), "arg")
})

test_that("matchArea ranks two side-by-side units within each unit's own fractions", {
  # tsa40 = columns 1-5, tsa41 = columns 6-10.
  left <- colCells(1:5); right <- colCells(6:10)
  fr <- list(tsa40 = cellFractions(left, rep(seq(1, 0.1, by = -0.1), each = 5)),  # sum 27.5 -> 28
             tsa41 = cellFractions(right, rep(c(0.2, 0.1), length.out = 50)))     # sum 7.5 -> 8
  tsa <- rbind(rect(0, 500, 0, 1000, TSA_NUMBER = "40"),
               rect(500, 1000, 0, 1000, TSA_NUMBER = "41"))
  mockThlb(fr, tsa = tsa)
  out <- suppressMessages(runThlb("matchArea"))
  rp <- out$report[order(unit)]
  expect_identical(rp$unit, c("tsa40", "tsa41"))
  expect_equal(rp$rasterisedArea_ha, c(27.5, 7.5))
  # tsa40: 28 highest are rows 1.0-0.5 (30 pixels, tie at 0.5)
  expect_equal(rp$cutoff, c(0.5, 0.2))
  expect_equal(rp$binaryArea_ha, c(30, 25))  # tsa41: all 25 pixels tied at 0.2
  v <- terra::values(out$thlb, mat = FALSE)
  expect_equal(sum(v[left] %in% 1), 30)
  expect_equal(sum(v[right] %in% 1), 25)
})

test_that("a published-THLB TFL inside a TSA polygon gets its own matched report row", {
  tfl <- rect(800, 1000, 0, 1000, FOREST_FILE_ID = "TFL49")       # columns 9-10
  tflCells <- colCells(9:10)
  fr <- list(tsa40 = cellFractions(colCells(1:8), 0.5),           # sum 40
             TFL49 = cellFractions(tflCells, c(seq(1, 0.1, by = -0.05), 0)))  # sum 10.45 -> 10
  mockThlb(fr, tsa = rect(0, 1000, 0, 1000, TSA_NUMBER = "40"), tfl = tfl)
  out <- suppressMessages(runThlb("matchArea"))
  tr <- out$report[unit == "TFL49"]
  expect_equal(tr$rasterisedArea_ha, 10.45)
  expect_equal(tr$binaryArea_ha, 10)
  expect_equal(tr$cutoff, 0.55)
  expect_equal(out$report[unit == "tsa40"]$binaryArea_ha, 80)
  v <- terra::values(out$thlb, mat = FALSE)
  expect_equal(sum(v[tflCells] %in% 1), 10)
})

test_that("a failed official read for one unit gives NA with a note; its pixels use yield curves", {
  tsa <- rbind(rect(0, 500, 0, 1000, TSA_NUMBER = "40"),
               rect(500, 1000, 0, 1000, TSA_NUMBER = "41"))
  fr <- list(tsa40 = cellFractions(colCells(1:5), 0.2), tsa41 = "error")
  mockThlb(fr, tsa = tsa)
  yield <- yieldFixture(dropPixels = 10)
  for (m in c("matchArea", "threshold")) {
    out <- suppressMessages(runThlb(m, yield, readFailure = "yieldCurves"))
    rp <- out$report[unit == "tsa41"]
    expect_true(is.na(rp$rasterisedArea_ha) && is.na(rp$binaryArea_ha) && is.na(rp$cutoff))
    expect_match(rp$note, "cannot download")
    v <- terra::values(out$thlb, mat = FALSE)
    right <- setdiff(colCells(6:10), 10)
    expect_true(all(v[right] == 1))   # productive curves
    expect_true(is.na(v[10]))         # no curve
    # tsa40: 50 pixels at 0.2 (sum 10): all tied, so all marked by matchArea; none by threshold
    expect_equal(sum(v[colCells(1:5)] %in% 1), if (m == "matchArea") 50 else 0)
  }
})

test_that("a lon/lat template is refused for the THLB", {
  mockThlb(rowFractions())
  rtm <- terra::rast(nrows = 10, ncols = 10, xmin = -120, xmax = -119, ymin = 50, ymax = 51,
                     crs = "EPSG:4326", vals = 1)
  yield <- yieldFixture()
  expect_error(thlbBCMatched(rtm, yield$yieldTablesCumulative, yield$yieldTablesId,
                             destinationPath = tempfile(), method = "matchArea"), "projected")
})

test_that("official polygons with NA thlb_area_ha are dropped and noted", {
  mockThlb(rowFractions())
  dp <- tempfile("thlb_")
  dir.create(file.path(dp, "tsa40"), recursive = TRUE)
  v <- rbind(rect(0, 500, 0, 1000, thlb_area_ha = 30), rect(500, 1000, 0, 1000, thlb_area_ha = NA))
  terra::writeVector(v, file.path(dp, "tsa40", "tsa40_thlb.gdb"), filetype = "OpenFileGDB",
                     layer = "tsa40_thlb")
  yield <- yieldFixture()
  out <- suppressMessages(thlbBCMatched(template(), yield$yieldTablesCumulative,
                                        yield$yieldTablesId, destinationPath = dp,
                                        method = "matchArea"))
  expect_equal(out$report$officialArea_ha, 30)
  expect_match(out$report$note, "1 polygon")
})

test_that("when a TSA read fails, pixels of a TFL inside it stay on the TFL's own marks", {
  tfl <- rect(800, 1000, 0, 1000, FOREST_FILE_ID = "TFL49")
  fr <- list(tsa40 = "error", TFL49 = cellFractions(colCells(9:10), rep(c(1, 0), 10)))
  mockThlb(fr, tsa = rect(0, 1000, 0, 1000, TSA_NUMBER = "40"), tfl = tfl)
  out <- suppressMessages(runThlb("matchArea", readFailure = "yieldCurves"))
  v <- terra::values(out$thlb, mat = FALSE)
  tflCells <- colCells(9:10)
  expect_equal(sum(v[tflCells] %in% 1), 10)        # TFL marks, zeros not on yield curves
  expect_true(all(v[colCells(1:8)] == 1))          # failed TSA: productive yield curves
})

runThlbAt <- function(method, dp, yield = yieldFixture(), ...) {
  rtm <- template()
  out <- thlbBCMatched(rtm, yield$yieldTablesCumulative, yield$yieldTablesId,
                       destinationPath = dp, method = method, ...)
  expect_silent(integrationSchemas::validateThlb(out$thlb, rtm))
  out
}

test_that("a unit with no official polygon in the bbox has fraction 0, not a failed read", {
  tsa <- rbind(rect(0, 500, 0, 1000, TSA_NUMBER = "40"),
               rect(500, 1000, 0, 1000, TSA_NUMBER = "41"))
  fr <- list(tsa40 = cellFractions(colCells(1:5), 0.8), tsa41 = "empty")
  mockThlb(fr, tsa = tsa)
  dp <- tempfile("thlb_")
  writeOfficialGdb(dp, "tsa41", rect(5000, 6000, 5000, 6000, thlb_area_ha = 9))  # off the bbox
  for (m in c("matchArea", "threshold")) {
    out <- suppressMessages(runThlbAt(m, dp))
    rp <- out$report[unit == "tsa41"]
    expect_equal(rp$rasterisedArea_ha, 0)
    expect_equal(rp$binaryArea_ha, 0)
    expect_true(is.na(rp$cutoff))
    expect_equal(rp$officialArea_ha, 0)
    expect_true(is.na(rp$note))
    v <- terra::values(out$thlb, mat = FALSE)
    expect_false(any(v[colCells(6:10)] %in% 1))   # fraction 0, not the yield-curve rule
    expect_true(all(v[colCells(1:5)] == 1))
  }
})

test_that("a failed read of a published-THLB TFL inside a read TSA falls back to yield curves", {
  tfl <- rect(800, 1000, 0, 1000, FOREST_FILE_ID = "TFL49")
  fr <- list(tsa40 = cellFractions(colCells(1:8), 0.1), TFL49 = "error")
  mockThlb(fr, tsa = rect(0, 1000, 0, 1000, TSA_NUMBER = "40"), tfl = tfl)
  out <- suppressMessages(runThlb("threshold", yieldFixture(dropPixels = 10),
                                  readFailure = "yieldCurves"))
  v <- terra::values(out$thlb, mat = FALSE)
  expect_true(all(v[setdiff(colCells(9:10), 10)] == 1))  # productive curves
  expect_true(is.na(v[10]))                               # no curve
  expect_false(any(v[colCells(1:8)] %in% 1))              # TSA fraction 0.1 < 0.5
})

test_that("minFraction = 0 marks only covered pixels, also after a failed read", {
  # TSA 40 = columns 1-5 (read), TSA 41 = columns 6-8 (fails); columns 9-10 uncovered
  tsa <- rbind(rect(0, 500, 0, 1000, TSA_NUMBER = "40"),
               rect(500, 800, 0, 1000, TSA_NUMBER = "41"))
  fr <- list(tsa40 = cellFractions(colCells(1:5), 0.3), tsa41 = "error")
  mockThlb(fr, tsa = tsa)
  yield <- yieldFixture(dropPixels = colCells(9:10))      # uncovered pixels: no curve
  out <- suppressMessages(runThlb("threshold", yield, minFraction = 0,
                                  readFailure = "yieldCurves"))
  v <- terra::values(out$thlb, mat = FALSE)
  expect_true(all(v[colCells(1:8)] == 1))   # tsa40 by fraction, tsa41 by yield curve
  expect_true(all(is.na(v[colCells(9:10)])))
  expect_equal(out$report[unit == "tsa40"]$binaryArea_ha, 50)
})

test_that("geocentric and foot-based CRSs are refused for the THLB", {
  mockThlb(rowFractions())
  yield <- yieldFixture()
  for (crs in c("EPSG:4978", "EPSG:2227")) {
    rtm <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
                       crs = crs, vals = 1)
    expect_error(thlbBCMatched(rtm, yield$yieldTablesCumulative, yield$yieldTablesId,
                               destinationPath = tempfile(), method = "matchArea"),
                 "projected", info = crs)
  }
})

test_that("a failed TFL inside a read TSA with positive fractions there follows yield curves", {
  tfl <- rect(800, 1000, 0, 1000, FOREST_FILE_ID = "TFL49")
  tflCells <- colCells(9:10)
  # the TSA's own fractions are high inside the TFL polygon too
  fr <- list(tsa40 = cellFractions(colCells(1:10), 0.9), TFL49 = "error")
  mockThlb(fr, tsa = rect(0, 1000, 0, 1000, TSA_NUMBER = "40"), tfl = tfl)
  yield <- yieldFixture(dropPixels = tflCells[1:4])   # four TFL pixels without a curve
  for (m in c("matchArea", "threshold")) {
    out <- suppressMessages(runThlb(m, yield, readFailure = "yieldCurves"))
    v <- terra::values(out$thlb, mat = FALSE)
    expect_true(all(is.na(v[tflCells[1:4]])), info = m)   # no curve: not THLB
    expect_true(all(v[tflCells[-(1:4)]] == 1), info = m)  # productive curve
    expect_true(all(v[colCells(1:8)] == 1), info = m)     # TSA marks outside the TFL
  }
  out <- suppressMessages(runThlb("threshold", yield, minFraction = 0,
                                  readFailure = "yieldCurves"))
  v <- terra::values(out$thlb, mat = FALSE)
  expect_true(all(is.na(v[tflCells[1:4]])))
  expect_true(all(v[colCells(1:8)] == 1))
})

test_that("a projected metre CRS wrapped as a compound CRS is accepted", {
  mockThlb(rowFractions())
  yield <- yieldFixture()
  rtm <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
                     crs = "EPSG:3005+5703", vals = 1)
  out <- suppressMessages(thlbBCMatched(rtm, yield$yieldTablesCumulative, yield$yieldTablesId,
                                        destinationPath = tempfile(), method = "matchArea"))
  expect_length(thlbCells(out$thlb), 60L)
})

test_that("a failed per-unit read reports the real error", {
  tsa <- rbind(rect(0, 500, 0, 1000, TSA_NUMBER = "40"),
               rect(500, 1000, 0, 1000, TSA_NUMBER = "41"))
  mockThlb(list(tsa40 = cellFractions(colCells(1:5), 0.5), tsa41 = "error"), tsa = tsa)
  out <- suppressMessages(runThlb("matchArea", readFailure = "yieldCurves"))
  expect_match(out$report[unit == "tsa41"]$note, "official THLB not read: cannot download tsa41",
               fixed = TRUE)
  expect_no_match(out$report[unit == "tsa41"]$note, "evaluating the argument", fixed = TRUE)
})

test_that("a failed read stops by default, naming the unit and the error", {
  tsa <- rbind(rect(0, 500, 0, 1000, TSA_NUMBER = "40"),
               rect(500, 1000, 0, 1000, TSA_NUMBER = "41"))
  mockThlb(list(tsa40 = cellFractions(colCells(1:5), 0.5), tsa41 = "error"), tsa = tsa)
  for (m in c("matchArea", "threshold")) {
    expect_error(suppressMessages(runThlb(m)), "tsa41.*cannot download tsa41", info = m)
    expect_error(suppressMessages(runThlb(m, readFailure = "stop")), "tsa41", info = m)
  }
  tfl <- rect(800, 1000, 0, 1000, FOREST_FILE_ID = "TFL49")
  mockThlb(list(tsa40 = cellFractions(colCells(1:8), 0.5), TFL49 = "error"),
           tsa = rect(0, 1000, 0, 1000, TSA_NUMBER = "40"), tfl = tfl)
  expect_error(suppressMessages(runThlb("matchArea")), "TFL49.*cannot download TFL49")
})

test_that("an empty-in-bbox unit is not a failure under readFailure = 'stop'", {
  tsa <- rbind(rect(0, 500, 0, 1000, TSA_NUMBER = "40"),
               rect(500, 1000, 0, 1000, TSA_NUMBER = "41"))
  mockThlb(list(tsa40 = cellFractions(colCells(1:5), 0.8), tsa41 = "empty"), tsa = tsa)
  dp <- tempfile("thlb_")
  writeOfficialGdb(dp, "tsa41", rect(5000, 6000, 5000, 6000, thlb_area_ha = 9))
  out <- suppressMessages(runThlbAt("matchArea", dp, readFailure = "stop"))
  expect_equal(out$report[unit == "tsa41"]$rasterisedArea_ha, 0)
})

test_that("an unknown readFailure stops", {
  mockThlb(rowFractions())
  expect_error(runThlb("matchArea", readFailure = "ignore"), "arg")
})

test_that("matchArea: a TSA ranks only its own cells, not those of a readable TFL inside it", {
  tfl <- rect(800, 1000, 0, 1000, FOREST_FILE_ID = "TFL49")       # columns 9-10
  tflCells <- colCells(9:10)
  fr <- list(tsa40 = cellFractions(colCells(1:10), 0.9),          # positive inside the TFL too
             TFL49 = cellFractions(tflCells, rep(c(1, 0), 10)))   # 10 cells at 1
  mockThlb(fr, tsa = rect(0, 1000, 0, 1000, TSA_NUMBER = "40"), tfl = tfl)
  out <- suppressMessages(runThlb("matchArea"))
  ts <- out$report[unit == "tsa40"]
  expect_equal(ts$rasterisedArea_ha, 80 * 0.9)   # owned cells only (columns 1-8)
  expect_identical(ts$targetCells, 72L)
  expect_identical(ts$markedCells, 80L)          # all 80 tied at 0.9
  expect_identical(ts$tieOvershootCells, 8L)
  expect_equal(ts$binaryArea_ha, 80)
  tr <- out$report[unit == "TFL49"]
  expect_equal(tr$rasterisedArea_ha, 10)
  expect_identical(tr$markedCells, 10L)
  v <- terra::values(out$thlb, mat = FALSE)
  expect_equal(sum(v[tflCells] %in% 1), 10)      # only the TFL's own marks
  expect_true(all(v[colCells(1:8)] == 1))
  # report marks are disjoint and sum to the official part of the raster
  expect_equal(sum(out$report$markedCells), sum(v %in% 1))
})

test_that("matchArea: TSA cells inside an unreadable TFL go to the TFL (fallback or stop)", {
  tfl <- rect(800, 1000, 0, 1000, FOREST_FILE_ID = "TFL49")
  tflCells <- colCells(9:10)
  fr <- list(tsa40 = cellFractions(colCells(1:10), 0.9), TFL49 = "error")
  mockThlb(fr, tsa = rect(0, 1000, 0, 1000, TSA_NUMBER = "40"), tfl = tfl)
  yield <- yieldFixture(dropPixels = tflCells[1:4])
  out <- suppressMessages(runThlb("matchArea", yield, readFailure = "yieldCurves"))
  ts <- out$report[unit == "tsa40"]
  expect_equal(ts$rasterisedArea_ha, 72)
  expect_identical(ts$markedCells, 80L)
  v <- terra::values(out$thlb, mat = FALSE)
  expect_true(all(is.na(v[tflCells[1:4]])))      # TFL cells on yield curves
  expect_true(all(v[tflCells[-(1:4)]] == 1))
  expect_error(suppressMessages(runThlb("matchArea", yield)), "TFL49")
})

test_that("matchArea: bordering units with fractions on both sides rank only their own cells", {
  left <- colCells(1:5); right <- colCells(6:10)
  # each unit's read has positive fractions across the border
  fr <- list(tsa40 = cellFractions(1:100, rep(c(0.5, 0.25), 50)),
             tsa41 = cellFractions(1:100, 0.3))
  tsa <- rbind(rect(0, 500, 0, 1000, TSA_NUMBER = "40"),
               rect(500, 1000, 0, 1000, TSA_NUMBER = "41"))
  mockThlb(fr, tsa = tsa)
  out <- suppressMessages(runThlb("matchArea"))
  rp <- out$report[order(unit)]
  expect_equal(rp$rasterisedArea_ha, c(20, 15))
  expect_identical(rp$targetCells, c(20L, 15L))
  # tsa40: the 30 cells at 0.5 (columns 1, 3, 5, tied); tsa41: all 50 tied at 0.3
  expect_identical(rp$markedCells, c(30L, 50L))
  v <- terra::values(out$thlb, mat = FALSE)
  expect_equal(sum(v[left] %in% 1), 30)
  expect_equal(sum(v[right] %in% 1), 50)
  expect_true(all(v[colCells(c(2, 4))] %in% NA))
})

test_that("report areas are true cell areas (terra::cellSize) on a non-equal-area grid", {
  lcc <- paste("+proj=lcc +lat_0=0 +lon_0=-95 +lat_1=49 +lat_2=77 +x_0=0 +y_0=0",
               "+datum=NAD83 +units=m +no_defs")
  x0 <- -1780000; y0 <- 7300000
  rtm <- terra::rast(nrows = 10, ncols = 10, xmin = x0, xmax = x0 + 1000, ymin = y0,
                     ymax = y0 + 1000, crs = lcc, vals = 1, names = "rasterToMatch")
  tsa <- terra::vect(terra::ext(rtm), crs = lcc); tsa$TSA_NUMBER <- "40"
  emptyV <- terra::vect(); terra::crs(emptyV) <- lcc
  fr <- rowFractions()
  testthat::local_mocked_bindings(
    bcAdminPolys = function(rasterToMatch, layer = c("TSA", "TFL"))
      if (match.arg(layer) == "TSA") tsa else emptyV,
    thlbOfficialBC = function(rasterToMatch, units, destinationPath, fineFactor = 10L) {
      r <- terra::rast(rtm); terra::values(r) <- fr; r
    },
    .package = "timberSupply")
  yield <- yieldFixture()
  cs <- terra::values(terra::cellSize(rtm, unit = "ha", transform = TRUE), mat = FALSE)
  expect_gt(abs(sum(cs) - 100), 0.5)            # not equal-area: nominal 1 ha cells differ
  for (m in c("matchArea", "threshold")) {
    out <- suppressMessages(thlbBCMatched(rtm, yield$yieldTablesCumulative, yield$yieldTablesId,
                                          destinationPath = tempfile("thlb_"), method = m))
    expect_equal(out$report$rasterisedArea_ha, sum(fr * cs), info = m)
    expect_equal(out$report$binaryArea_ha, sum(cs[1:60]), info = m)
    expect_identical(thlbCells(out$thlb), 1:60)
  }
})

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

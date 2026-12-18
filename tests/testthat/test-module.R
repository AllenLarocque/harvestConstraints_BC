suppressPackageStartupMessages(library(SpaDES.core))

makeSim <- function(params = list(), env = parent.frame(), outputPath = tempfile("hc_out_"),
                    cachePath = tempfile("hc_cache_"), yield = yieldFixture()) {
  # Offline tests: do not let simInit install or update reqdPkgs.
  withr::local_options(list(spades.useRequire = FALSE), .local_envir = env)
  SpaDES.core::simInit(
    times = list(start = 0, end = 1),
    modules = "harvestConstraints_BC",
    params = list(harvestConstraints_BC = params, .globals = list(verbose = FALSE)),
    paths = list(modulePath = dirname(moduleRoot()), outputPath = outputPath,
                 inputPath = tempfile("hc_in_"), cachePath = cachePath),
    objects = list(rasterToMatch = template(),
                   yieldTablesCumulative = yield$yieldTablesCumulative,
                   yieldTablesId = yield$yieldTablesId)
  )
}

test_that("init builds harvestConstraints and thlb and writes the outputs", {
  mockLayers(setNames(list(rect(0, 300, 0, 1000),
                           rect(0, 500, 0, 1000, REC_EVQO_CODE = "PR"),
                           rect(500, 700, 0, 1000, TIMBER_HARVEST_CODE = "CONDITIONAL HARVEST ZONE",
                                SPECIES_1 = "M-ODHE")),
                      layerNames[c("parks", "vli", "uwr")]))
  mockThlb(rowFractions())
  sim <- suppressMessages(spades(makeSim(), debug = FALSE))
  expect_silent(integrationSchemas::validateHarvestConstraints(sim$harvestConstraints,
                                                               sim$rasterToMatch))
  expect_silent(integrationSchemas::validateThlb(sim$thlb, sim$rasterToMatch))
  expect_setequal(names(sim$harvestConstraints$zones), c("protected", "visualQuality_PR",
                                                              "ungulateWinterRange_M-ODHE"))
  expect_identical(thlbCells(sim$thlb), 1:60)  # matchArea by default
  op <- outputPath(sim)
  z <- terra::rast(file.path(op, "harvestConstraintZones.tif"))
  expect_identical(names(z), names(sim$harvestConstraints$zones))
  rules <- data.table::fread(file.path(op, "harvestConstraintRules.csv"))
  expect_identical(rules$ruleID, sim$harvestConstraints$rules$ruleID)
  expect_identical(rules[zoneLayer == "ungulateWinterRange_M-ODHE"]$type, "rotation")
  expect_equal(rules[zoneLayer == "ungulateWinterRange_M-ODHE"]$rotationAge, 160)
  rp <- data.table::fread(file.path(op, "thlbReport.csv"))
  expect_identical(rp$unit, "tsa40")
})

test_that("thlbMethod = 'threshold' and .writeOutputs = FALSE; no zones writes no tif", {
  mockLayers(list())
  mockThlb(c(seq(1, 0.1, by = -0.05), rep(0, 81)))
  sim <- suppressMessages(spades(makeSim(list(thlbMethod = "threshold", .writeOutputs = FALSE)),
                                 debug = FALSE))
  expect_identical(thlbCells(sim$thlb), 1:11)  # fractions >= 0.5
  expect_null(sim$harvestConstraints$zones)
  expect_length(list.files(outputPath(sim)), 0L)
  sim2 <- suppressMessages(spades(makeSim(), debug = FALSE))
  op <- outputPath(sim2)
  expect_false(file.exists(file.path(op, "harvestConstraintZones.tif")))
  expect_true(file.exists(file.path(op, "harvestConstraintRules.csv")))
})

test_that("a run without zones removes a stale harvestConstraintZones.tif", {
  op <- tempfile("hc_out_")
  mockThlb(rowFractions())
  local({
    mockLayers(setNames(list(rect(0, 300, 0, 1000)), layerNames[["parks"]]))
    suppressMessages(spades(makeSim(outputPath = op), debug = FALSE))
  })
  expect_true(file.exists(file.path(op, "harvestConstraintZones.tif")))
  mockLayers(list())
  suppressMessages(spades(makeSim(outputPath = op), debug = FALSE))
  expect_false(file.exists(file.path(op, "harvestConstraintZones.tif")))
  expect_equal(nrow(data.table::fread(file.path(op, "harvestConstraintRules.csv"))), 0L)
})

test_that("the official THLB is downloaded under inputPath(sim)/THLB", {
  mockLayers(list())
  seen <- NULL
  testthat::local_mocked_bindings(
    bcAdminPolys = function(rasterToMatch, layer = c("TSA", "TFL")) {
      if (match.arg(layer) == "TSA") rect(0, 1000, 0, 1000, TSA_NUMBER = "40") else emptyVect()
    },
    thlbOfficialBC = function(rasterToMatch, units, destinationPath, fineFactor = 10L) {
      seen <<- destinationPath
      fractionRaster(rowFractions())
    },
    .package = "timberSupply")
  sim <- suppressMessages(spades(makeSim(), debug = FALSE))
  expect_identical(normalizePath(seen, mustWork = FALSE),
                   normalizePath(file.path(inputPath(sim), "THLB"), mustWork = FALSE))
})

test_that("a cached init still writes the outputs (written in their own event)", {
  mockLayers(setNames(list(rect(0, 300, 0, 1000)), layerNames[["parks"]]))
  calls <- 0L
  testthat::local_mocked_bindings(
    bcAdminPolys = function(rasterToMatch, layer = c("TSA", "TFL")) {
      calls <<- calls + 1L
      if (match.arg(layer) == "TSA") rect(0, 1000, 0, 1000, TSA_NUMBER = "40") else emptyVect()
    },
    thlbOfficialBC = function(rasterToMatch, units, destinationPath, fineFactor = 10L)
      fractionRaster(rowFractions()),
    .package = "timberSupply")
  cp <- tempfile("hc_cache_")
  par <- list(.useCache = c(".inputObjects", "init"))
  run <- function(op) suppressMessages(spades(makeSim(par, outputPath = op, cachePath = cp),
                                              debug = FALSE))
  op1 <- tempfile("hc_out_"); op2 <- tempfile("hc_out_")
  run(op1)
  callsFirst <- calls
  run(op2)
  expect_identical(calls, callsFirst)  # the second init came from the cache
  files <- c("harvestConstraintZones.tif", "harvestConstraintRules.csv", "thlbReport.csv")
  expect_true(all(file.exists(file.path(op2, files))))
  for (f in files[2:3])
    expect_identical(readLines(file.path(op2, f)), readLines(file.path(op1, f)))
  expect_equal(terra::values(terra::rast(file.path(op2, files[1]))),
               terra::values(terra::rast(file.path(op1, files[1]))))
})

test_that("thlbReadFailure: 'stop' (default) stops init naming the unit; 'yieldCurves' falls back", {
  mockLayers(list())
  tsa <- rbind(rect(0, 500, 0, 1000, TSA_NUMBER = "40"),
               rect(500, 1000, 0, 1000, TSA_NUMBER = "41"))
  mockThlb(list(tsa40 = cellFractions(colCells(1:5), 0.5), tsa41 = "error"), tsa = tsa)
  expect_error(suppressMessages(spades(makeSim(), debug = FALSE)),
               "tsa41.*cannot download tsa41")
  sim <- suppressMessages(spades(makeSim(list(thlbReadFailure = "yieldCurves")), debug = FALSE))
  rp <- sim$thlbReport[unit == "tsa41"]
  expect_true(is.na(rp$rasterisedArea_ha))
  expect_match(rp$note, "cannot download")
  expect_true(all(terra::values(sim$thlb, mat = FALSE)[colCells(6:10)] == 1))
})

test_that("init reads the yield tables only up to thlbAge: longer tables give the same green-up age", {
  mockLayers(setNames(list(rect(0, 500, 0, 1000, REC_EVQO_CODE = "PR")), layerNames["vli"]))
  mockThlb(rowFractions())
  # Biomass keeps rising to age 300, so a green-up age read from the full tables
  # (share of the maximum) differs from the one read from tables cut at 160.
  rising <- function(id, start, maxAge) {
    ages <- 0:maxAge
    data.table::data.table(yieldTableIndex = id, age = ages, speciesCode = "Pinu_con",
                           biomass = ifelse(ages < start, 0, 20000 * pmin(1, ages / 300)))
  }
  mk <- function(maxAge) {
    y <- yieldFixture()
    y$yieldTablesCumulative <- rbind(rising(1L, 15, maxAge), rising(2L, 25, maxAge))
    y
  }
  belowAge <- function(maxAge)
    suppressMessages(spades(makeSim(yield = mk(maxAge)), debug = FALSE))$harvestConstraints$rules$belowAge
  cut <- belowAge(160L)
  expect_false(anyNA(cut))
  expect_identical(belowAge(300L), cut)
  # The two table lengths really differ when read in full.
  full <- function(maxAge) timberSupply::greenupAge(template(), mk(maxAge)$yieldTablesCumulative,
    mk(maxAge)$yieldTablesId,
    timberSupply::greenupShareAt(5, c(`3` = 0.026, `5` = 0.063, `6` = 0.085, `8.5` = 0.140)), 6000)
  expect_false(isTRUE(all.equal(terra::values(full(160L)), terra::values(full(300L)))))
})

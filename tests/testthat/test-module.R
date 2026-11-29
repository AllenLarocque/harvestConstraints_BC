suppressPackageStartupMessages(library(SpaDES.core))

makeSim <- function(params = list(), env = parent.frame(), outputPath = tempfile("hc_out_")) {
  # Offline tests: do not let simInit install or update reqdPkgs.
  withr::local_options(list(spades.useRequire = FALSE), .local_envir = env)
  yield <- yieldFixture()
  SpaDES.core::simInit(
    times = list(start = 0, end = 1),
    modules = "harvestConstraints_BC",
    params = list(harvestConstraints_BC = params, .globals = list(verbose = FALSE)),
    paths = list(modulePath = dirname(moduleRoot()), outputPath = outputPath,
                 inputPath = tempfile("hc_in_")),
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

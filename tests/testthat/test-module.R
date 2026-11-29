suppressPackageStartupMessages(library(SpaDES.core))

makeSim <- function(params = list(), env = parent.frame()) {
  # Offline tests: do not let simInit install or update reqdPkgs.
  withr::local_options(list(spades.useRequire = FALSE), .local_envir = env)
  yield <- yieldFixture()
  SpaDES.core::simInit(
    times = list(start = 0, end = 1),
    modules = "harvestConstraints_BC",
    params = list(harvestConstraints_BC = params, .globals = list(verbose = FALSE)),
    paths = list(modulePath = dirname(moduleRoot()), outputPath = tempfile("hc_out_"),
                 inputPath = tempfile("hc_in_")),
    objects = list(rasterToMatch = template(),
                   yieldTablesCumulative = yield$yieldTablesCumulative,
                   yieldTablesId = yield$yieldTablesId)
  )
}

test_that("init builds harvestConstraints and thlb and writes the outputs", {
  mockLayers(setNames(list(rect(0, 300, 0, 1000),
                           rect(0, 500, 0, 1000, REC_EVQO_CODE = "PR")),
                      layerNames[c("parks", "vli")]))
  mockThlb(rowFractions())
  sim <- suppressMessages(spades(makeSim(), debug = FALSE))
  expect_silent(integrationSchemas::validateHarvestConstraints(sim$harvestConstraints,
                                                               sim$rasterToMatch))
  expect_silent(integrationSchemas::validateThlb(sim$thlb, sim$rasterToMatch))
  expect_setequal(names(sim$harvestConstraints$zones), c("protected", "visualQuality_PR"))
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

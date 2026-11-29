test_that("a park polygon gives zone protected with one noHarvest rule", {
  mockLayers(setNames(list(rect(0, 300, 0, 1000)), layerNames[["parks"]]))
  hc <- runRules()
  expect_identical(names(hc$zones), "protected")
  expect_equal(nrow(hc$rules), 1L)
  r <- hc$rules[1]
  expect_identical(r$ruleID, "protected:noHarvest")
  expect_identical(r$type, "noHarvest")
  expect_identical(r$category, "protected")
  expect_identical(r$source, layerNames[["parks"]])
  expect_true(is.na(r$minAge) && is.na(r$maxShare) && is.na(r$belowAge) &&
                is.na(r$rotationAge))
  expect_type(hc$rules$rotationAge, "double")
  expect_length(zoneCells(hc, "protected"), 30L)
})

test_that("legal and non-legal OGMAs combine into one oldGrowthMgmtArea zone", {
  mockLayers(setNames(list(rect(0, 100, 0, 1000, a = 1), rect(900, 1000, 0, 1000, b = "x")),
                      layerNames[c("ogmaLegal", "ogmaNonLegal")]))
  hc <- runRules()
  expect_identical(names(hc$zones), "oldGrowthMgmtArea")
  expect_identical(hc$rules$category, "oldGrowth")
  expect_identical(hc$rules$type, "noHarvest")
  expect_length(zoneCells(hc, "oldGrowthMgmtArea"), 20L)
  expect_match(hc$rules$source, layerNames[["ogmaLegal"]], fixed = TRUE)
  expect_match(hc$rules$source, layerNames[["ogmaNonLegal"]], fixed = TRUE)
})

test_that("only no-harvest WHA polygons make a zone", {
  wha <- rbind(rect(0, 200, 0, 1000, TIMBER_HARVEST_CODE = "NO HARVEST ZONE"),
               rect(500, 1000, 0, 1000, TIMBER_HARVEST_CODE = "CONDITIONAL HARVEST ZONE"))
  mockLayers(setNames(list(wha), layerNames[["wha"]]))
  hc <- runRules()
  expect_identical(names(hc$zones), "wildlifeHabitatNoHarvest")
  expect_identical(hc$rules$category, "wildlife")
  expect_length(zoneCells(hc, "wildlifeHabitatNoHarvest"), 20L)
})

test_that("UWR: no-harvest, one rotation zone per listed species, unlisted species dropped", {
  uwr <- rbind(rect(0, 200, 0, 1000, TIMBER_HARVEST_CODE = "NO HARVEST ZONE", SPECIES_1 = "M-ODHE"),
               rect(200, 400, 0, 1000, TIMBER_HARVEST_CODE = "CONDITIONAL HARVEST ZONE",
                    SPECIES_1 = "M-ODHE"),
               rect(400, 600, 0, 1000, TIMBER_HARVEST_CODE = "CONDITIONAL HARVEST ZONE",
                    SPECIES_1 = "M-URAR"))
  mockLayers(setNames(list(uwr), layerNames[["uwr"]]))
  hc <- runRules()
  expect_setequal(names(hc$zones), c("ungulateWinterRange_noHarvest", "ungulateWinterRange_M-ODHE"))
  r <- hc$rules[zoneLayer == "ungulateWinterRange_M-ODHE"]
  expect_identical(r$type, "rotation")
  expect_equal(r$rotationAge, 160)
  expect_true(is.na(r$minAge))
  expect_identical(r$ruleID, "ungulateWinterRange_M-ODHE:rotation")
  expect_false(any(hc$rules$type == "minAge"))
  expect_true(all(hc$rules$category == "wildlife"))
  expect_length(zoneCells(hc, "ungulateWinterRange_M-ODHE"), 20L)
})

test_that("a UWR polygon for a species missing from uwrConditionalRotation adds no zone", {
  mockLayers(setNames(list(rect(0, 500, 0, 1000, TIMBER_HARVEST_CODE = "CONDITIONAL HARVEST ZONE",
                                SPECIES_1 = "M-URAR")), layerNames[["uwr"]]))
  hc <- runRules()
  expect_null(hc$zones)
  expect_equal(nrow(hc$rules), 0L)
})

test_that("VQO PR over the left half: maxShareBelowAge 0.10 below the median green-up age 15", {
  mockLayers(setNames(list(rect(0, 500, 0, 1000, REC_EVQO_CODE = "PR")), layerNames[["vli"]]))
  hc <- runRules()
  expect_identical(names(hc$zones), "visualQuality_PR")
  r <- hc$rules[1]
  expect_identical(r$type, "maxShareBelowAge")
  expect_identical(r$category, "visual")
  expect_equal(r$maxShare, 0.10)
  expect_equal(r$belowAge, 15)
  expect_true(is.na(r$minAge) && is.na(r$rotationAge))
  expect_identical(r$source, layerNames[["vli"]])
})

test_that("VQO P is noHarvest and classes outside vqoMaxDisturbed are ignored", {
  vli <- rbind(rect(0, 100, 0, 1000, REC_EVQO_CODE = "P"),
               rect(100, 300, 0, 1000, REC_EVQO_CODE = "MM"),
               rect(500, 1000, 0, 1000, REC_EVQO_CODE = "M"))
  mockLayers(setNames(list(vli), layerNames[["vli"]]))
  hc <- runRules()
  expect_setequal(names(hc$zones), c("visualQuality_P", "visualQuality_M"))
  expect_identical(hc$rules[zoneLayer == "visualQuality_P"]$type, "noHarvest")
  expect_equal(hc$rules[zoneLayer == "visualQuality_M"]$belowAge, 25)
  expect_equal(hc$rules[zoneLayer == "visualQuality_M"]$maxShare, 0.20)
})

test_that("belowAge / maxShare equals timberSupply's VQO and watershed rotations", {
  layers <- setNames(list(rect(0, 700, 0, 1000, REC_EVQO_CODE = "PR"),
                          rect(300, 1000, 0, 500)),
                     layerNames[c("vli", "cws")])
  mockLayers(layers)
  hc <- runRules()
  args <- c(list(rasterToMatch = template()), yieldFixture(), ruleArgs())
  sc <- suppressMessages(do.call(timberSupply::harvestConstraintsBC, args))
  vq <- hc$rules[zoneLayer == "visualQuality_PR"]
  cw <- hc$rules[zoneLayer == "communityWatershed"]
  expect_equal(vq$belowAge / vq$maxShare, max(terra::values(sc$visualQuality), na.rm = TRUE))
  expect_equal(cw$belowAge / cw$maxShare, max(terra::values(sc$communityWatershed), na.rm = TRUE))
  expect_identical(zoneCells(hc, "visualQuality_PR"),
                   which(terra::values(sc$visualQuality, mat = FALSE) > 0))
  expect_identical(zoneCells(hc, "communityWatershed"),
                   which(terra::values(sc$communityWatershed, mat = FALSE) > 0))
})

test_that("a community watershed over pixels with no yield curve adds no zone and a message", {
  mockLayers(setNames(list(rect(0, 1000, 0, 100)), layerNames[["cws"]]))
  yield <- yieldFixture(dropPixels = 91:100)
  expect_message(hc <- runRules(yield), "communityWatershed")
  expect_null(hc$zones)
  expect_equal(nrow(hc$rules), 0L)
})

test_that("community watershed rule uses the median green-up age at cwHeight", {
  mockLayers(setNames(list(rect(0, 1000, 0, 1000)), layerNames[["cws"]]))
  hc <- runRules()
  r <- hc$rules[1]
  expect_identical(r$ruleID, "communityWatershed:maxShareBelowAge")
  expect_identical(r$category, "watershed")
  expect_equal(r$maxShare, 0.25)
  expect_equal(r$belowAge, 20)  # median of 50 x 15 and 50 x 25
})

test_that("when every layer is NULL there are no rules and zones is NULL", {
  mockLayers(list())
  hc <- runRules(includeDeferrals = TRUE)
  expect_equal(nrow(hc$rules), 0L)
  expect_null(hc$zones)
  expect_identical(names(hc$rules), names(integrationSchemas::harvestConstraintRuleColumns()))
})

test_that("a layer covering no pixel adds no zone", {
  mockLayers(setNames(list(rect(5000, 6000, 5000, 6000)), layerNames[["parks"]]))
  hc <- runRules()
  expect_null(hc$zones)
})

test_that("old-growth deferrals only with includeDeferrals", {
  mockLayers(setNames(list(rect(0, 1000, 900, 1000)), layerNames[["deferral"]]))
  expect_null(runRules()$zones)
  hc <- runRules(includeDeferrals = TRUE)
  expect_identical(names(hc$zones), "oldGrowthDeferral")
  expect_identical(hc$rules$category, "deferral")
  expect_identical(hc$rules$type, "noHarvest")
})

test_that("zones are masked to the study area", {
  mockLayers(setNames(list(rect(0, 1000, 0, 1000)), layerNames[["parks"]]))
  rtm <- template()
  rtm[1:10] <- NA
  yield <- yieldFixture()
  hc <- do.call(harvestConstraintsRulesBC,
                c(list(rasterToMatch = rtm, yieldTablesCumulative = yield$yieldTablesCumulative,
                       yieldTablesId = yield$yieldTablesId), ruleArgs()))
  expect_identical(zoneCells(hc, "protected"), 11:100)
})

test_that("a zero maxShare gives a noHarvest rule (VQO and community watershed)", {
  mockLayers(setNames(list(rect(0, 500, 0, 1000, REC_EVQO_CODE = "R"), rect(500, 1000, 0, 1000)),
                      layerNames[c("vli", "cws")]))
  yield <- yieldFixture()
  args <- ruleArgs()
  args$vqoMaxDisturbed[["R"]] <- 0
  args$cwMaxDisturbed <- 0
  rtm <- template()
  hc <- do.call(harvestConstraintsRulesBC,
                c(list(rasterToMatch = rtm, yieldTablesCumulative = yield$yieldTablesCumulative,
                       yieldTablesId = yield$yieldTablesId), args))
  expect_silent(integrationSchemas::validateHarvestConstraints(hc, rtm))
  expect_setequal(hc$rules$ruleID, c("visualQuality_R:noHarvest", "communityWatershed:noHarvest"))
  expect_identical(hc$rules[zoneLayer == "visualQuality_R"]$category, "visual")
  expect_identical(hc$rules[zoneLayer == "communityWatershed"]$category, "watershed")
  expect_true(all(is.na(hc$rules$maxShare) & is.na(hc$rules$belowAge)))
})

test_that("the dropped-rule message is shown even with verbose = 0", {
  mockLayers(setNames(list(rect(0, 1000, 0, 100)), layerNames[["cws"]]))
  expect_message(runRules(yieldFixture(dropPixels = 91:100), verbose = 0), "communityWatershed")
})

test_that("SPECIES_1 codes that sanitize to the same zone name stop", {
  uwr <- rbind(rect(0, 200, 0, 1000, TIMBER_HARVEST_CODE = "C", SPECIES_1 = "M ODHE"),
               rect(200, 400, 0, 1000, TIMBER_HARVEST_CODE = "C", SPECIES_1 = "M/ODHE"))
  mockLayers(setNames(list(uwr), layerNames[["uwr"]]))
  args <- ruleArgs()
  args$uwrConditionalRotation <- c(`M ODHE` = 100, `M/ODHE` = 120)
  yield <- yieldFixture()
  expect_error(do.call(harvestConstraintsRulesBC,
                       c(list(rasterToMatch = template(),
                              yieldTablesCumulative = yield$yieldTablesCumulative,
                              yieldTablesId = yield$yieldTablesId), args)),
               "same zone name")
})

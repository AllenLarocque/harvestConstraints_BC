test_that("tables longer than thlbAge give the same green-up ages as tables cut at thlbAge", {
  yt <- data.table::data.table(yieldTableIndex = 1L, speciesCode = "Pinu_con", age = 0:300,
                               biomass = c(seq(0, 16000, length.out = 201), rep(20000, 100)))
  short <- tablesToAge(yt[age <= 160], 160L); long <- tablesToAge(yt, 160L)
  expect_identical(short, long)
  expect_equal(max(long$age), 160L)
})

test_that("tablesToAge stops when the tables stop before thlbAge", {
  yt <- data.table::data.table(yieldTableIndex = 1L, speciesCode = "A", age = 0:100, biomass = 1)
  expect_error(tablesToAge(yt, 160L), "stop at age 100")
})

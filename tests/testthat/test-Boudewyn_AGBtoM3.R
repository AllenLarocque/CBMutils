
if (!testthat::is_testing()) source(testthat::test_path("setup.R"))

test_that("boudewynParamsM3 returns one row from each of Tables 3 to 7", {

  p <- boudewynParamsM3(canfi_species = 204, juris_id = "BC", ecozone = 9, bTables = bParams)

  expect_named(p, c("table3", "table4", "table5", "table6", "table7"))
  for (tbl in p) expect_equal(nrow(tbl), 1L)
  expect_equal(p$table3$canfi_species, 204)
  expect_equal(p$table5$genus, p$table3$genus)
})

test_that("boudewynParamsM3 substitutes the Table 5 jurisdiction as convertM3biom() does", {

  # Table 5 has no SK rows; SK uses AB
  p <- boudewynParamsM3(canfi_species = 101, juris_id = "SK", ecozone = 9, bTables = bParams)
  expect_equal(p$table3$juris_id, "SK")
  expect_equal(p$table5$juris_id, "AB")
  expect_equal(p$table5$genus, "PICE")
})

test_that("boudewynParamsM3 names the missing table", {

  expect_error(
    boudewynParamsM3(canfi_species = 999999, juris_id = "BC", ecozone = 9, bTables = bParams),
    "Table 3")
})

test_that("m3ToAGB matches the 2026-12-06 round-trip check value", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)  # lodgepole pine
  expect_equal(m3ToAGB(100, p), 105.5, tolerance = 0.1 / 105.5)
})

test_that("m3ToAGB equals the composition of the Boudewyn primitives", {

  p   <- boudewynParamsM3(204, "BC", 9, bParams)
  vol <- c(1, 10, 50, 200, 600)

  suppressMessages({
    eq1   <- b_m(vol, bTable3 = p$table3)
    eq2   <- nmfac(eq1, vol, bTable4 = p$table4)
    eq3   <- sapfac(eq2, vol, bTable5 = p$table5)
    pstem <- biomProp(vol, type = "volume", bTable6 = p$table6, bTable7 = p$table7)[, "pstem"]
  })
  expected <- (eq1 + eq2[, "b_n"] + eq3) / pstem

  expect_equal(m3ToAGB(vol, p), unname(expected), tolerance = 1e-10)
})

test_that("m3ToAGB is 0 at zero volume", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  expect_equal(m3ToAGB(0, p), 0)
  expect_equal(m3ToAGB(c(0, 100), p)[1], 0)
})

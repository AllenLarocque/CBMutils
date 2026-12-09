
# literal fixtures (white spruce, BC ecozone 9): no downloads
t3 <- data.frame(a = 0.6755712, b = 0.9145318, volm = NA_real_)
fixParams <- list(
  table3 = t3,
  table4 = data.frame(a = 57.3862, b = -1.371878, k = 1.078907, cap = 4.931428, volm = NA_real_),
  table5 = data.frame(a = 2.19977, b = -1.13986, k = 0.994399, cap = 1.022902, volm = NA_real_))

# total stemwood of eq. 1 to 3, as m3ToAGB() builds it before the Table 6 and 7 proportions
fixStem <- function(bm, ll = 1) {
  suppressMessages({
    eq2 <- nmfac(bm, 1, fixParams$table4, lowerLimit = ll)
    unname(bm + eq2[, "b_n"] + sapfac(eq2, 1, fixParams$table5, lowerLimit = ll))
  })
}

test_that("b_mToM3 inverts b_m", {

  v <- c(1, 13.2, 100, 500)
  expect_equal(b_mToM3(suppressMessages(b_m(v, t3)), t3), v, tolerance = 1e-10)
})

test_that("b_mToM3 handles zero, negative and NA", {

  expect_equal(b_mToM3(c(-1, 0, NA, 10), t3), c(0, 0, NA, (10 / t3$a)^(1 / t3$b)))
})

test_that("b_mToM3 accepts equal (a, b) rows and stops, naming the varieties, when they differ", {

  # PINU_CON, BC ecozone 9, Table 3: varieties "" and "LAT" with equal (a, b)
  pinu <- data.frame(variety = c("", "LAT"), a = 0.8734178488, b = 0.8858435276,
                     volm = 602.98422591999997)
  expect_equal(b_mToM3(50, pinu), (50 / 0.8734178488)^(1 / 0.8858435276))

  pinu$a[2] <- 0.9
  expect_error(b_mToM3(50, pinu), "'LAT'")
  expect_error(b_mToM3(50, pinu), "''")
  pinu$variety <- NULL
  expect_error(b_mToM3(50, pinu), "row 1, row 2")
  expect_error(b_mToM3(50, data.frame(a = 1)), "columns")
})

test_that("b_mFromStem round-trips where total stemwood rises", {

  bm <- c(5, 30)
  r <- b_mFromStem(fixStem(bm), fixParams)
  expect_s3_class(r, "data.table")
  expect_named(r, c("stem", "b_m", "b_mMax", "ambiguous"))
  expect_equal(r$b_m, bm, tolerance = 1e-6)
  expect_equal(r$b_mMax, bm, tolerance = 1e-6)
  expect_false(any(r$ambiguous))
})

test_that("b_mFromStem flags ambiguous stems", {

  r <- b_mFromStem(36.0, fixParams)
  expect_true(r$ambiguous)
  expect_gte(r$b_mMax, r$b_m)
  expect_gt(r$b_mMax, r$b_m + 0.5)
  # both roots reproduce the stem
  expect_equal(fixStem(c(r$b_m, r$b_mMax)), c(36, 36), tolerance = 1e-6)
})

test_that("b_mFromStem pins both roots of stem 36", {

  r <- b_mFromStem(36.0, fixParams)
  expect_equal(r$b_m, 7.13667, tolerance = 1e-4)
  expect_equal(r$b_mMax, 10.16830, tolerance = 1e-4)
})

test_that("b_mFromStem finds the first root at the equation 2 cap release", {

  bc <- ((fixParams$table4$cap - fixParams$table4$k) / fixParams$table4$a)^(1 / fixParams$table4$b)
  expect_equal(bc, 7.162717494, tolerance = 1e-9)
  st <- fixStem(bc)
  expect_equal(st, 36.131379797, tolerance = 1e-9)
  r <- b_mFromStem(st, fixParams)
  expect_equal(r$b_m, bc, tolerance = 1e-8)
  expect_gt(r$b_mMax, 10)
  expect_true(r$ambiguous)
  # reachable within a small search range
  expect_equal(b_mFromStem(st, fixParams, maxB_m = 10)$b_m, bc, tolerance = 1e-8)
})

test_that("b_mFromStem treats a tangent local minimum as the largest root", {

  bmin <- 8.807520356
  st <- 35.858052540
  expect_equal(fixStem(bmin), st, tolerance = 1e-8)
  r <- b_mFromStem(st, fixParams)
  expect_equal(r$b_mMax, bmin, tolerance = 1e-5)
  expect_equal(r$b_m, 7.108533, tolerance = 1e-4)
  expect_true(r$ambiguous)
})

test_that("b_mFromStem rows do not depend on each other", {

  # every root and stem scaled by 100: Table 4 and 5 'a' times 100^(-b)
  sc <- fixParams
  sc$table4$a <- sc$table4$a * 100^(-sc$table4$b)
  sc$table5$a <- sc$table5$a * 100^(-sc$table5$b)
  alone <- b_mFromStem(3600, sc, maxB_m = 3000)
  both  <- b_mFromStem(c(3600, 4000), sc, maxB_m = 3000)
  expect_equal(both[1, ], alone, ignore_attr = TRUE)
  expect_equal(alone$b_mMax, 1016.830304, tolerance = 1e-5)

  st <- c(36, 5, 35.9, 20, 36.131379797)
  v <- b_mFromStem(st, fixParams)
  for (i in seq_along(st)) {
    expect_equal(v[i, ], b_mFromStem(st[i], fixParams), ignore_attr = TRUE)
  }
})

test_that("b_mFromStem handles zero, negative and NA", {

  r <- b_mFromStem(c(-1, 0, NA, 10), fixParams)
  expect_equal(r$b_m[1:3], c(0, 0, NA))
  expect_equal(r$b_mMax[1:3], c(0, 0, NA))
  expect_equal(r$ambiguous, c(FALSE, FALSE, NA, FALSE))
  expect_equal(fixStem(r$b_m[4]), 10, tolerance = 1e-6)
  expect_equal(fixStem(r$b_mMax[4]), 10, tolerance = 1e-6)
  expect_equal(b_mFromStem(fixStem(20, NULL), fixParams, factorLowerLimit = NULL)$b_m, 20,
               tolerance = 1e-6)
  expect_error(b_mFromStem(10, fixParams, factorLowerLimit = "a"), "factorLowerLimit")
})

test_that("b_mFromStem keeps input order in a mixed vector", {

  st <- c(36, NA, -3, 1e9, fixStem(5), 0)
  expect_warning(r <- b_mFromStem(st, fixParams, maxB_m = 2000), "exceed")
  expect_equal(r$stem, st)
  expect_equal(r$b_m[c(1, 5)], c(7.13667, 5), tolerance = 1e-4)
  expect_equal(r$b_mMax[1], 10.16830, tolerance = 1e-4)
  expect_equal(r$b_m[c(2, 4)], c(NA_real_, NA_real_))
  expect_equal(r$b_m[c(3, 6)], c(0, 0))
  expect_equal(r$ambiguous, c(TRUE, NA, FALSE, NA, FALSE, FALSE))
})

test_that("b_mFromStem gives NA with a warning for unreachable stems", {

  expect_warning(r <- b_mFromStem(1e9, fixParams, maxB_m = 2000), "exceed")
  expect_true(is.na(r$b_m) && is.na(r$b_mMax) && is.na(r$ambiguous))
})

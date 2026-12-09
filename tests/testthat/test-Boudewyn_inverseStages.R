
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
    bm + eq2[, "b_n"] + sapfac(eq2, 1, fixParams$table5, lowerLimit = ll)
  })
}

test_that("b_mToM3 inverts b_m", {

  v <- c(1, 13.2, 100, 500)
  expect_equal(b_mToM3(suppressMessages(b_m(v, t3)), t3), v, tolerance = 1e-10)
})

test_that("b_mToM3 handles zero, negative and NA", {

  expect_equal(b_mToM3(c(-1, 0, NA, 10), t3), c(0, 0, NA, (10 / t3$a)^(1 / t3$b)))
})

test_that("b_mToM3 accepts several rows with equal (a, b) and stops when they differ", {

  same <- data.frame(variety = c("", "LAT"), a = 0.5, b = 0.95, volm = c(NA, 900))
  expect_equal(b_mToM3(10, same), (10 / 0.5)^(1 / 0.95))

  differ <- data.frame(variety = c("", "LAT"), a = c(0.5, 0.6), b = 0.95, volm = NA_real_)
  expect_error(b_mToM3(10, differ), "variety")
  differ$variety <- NULL
  expect_error(b_mToM3(10, differ), "row")
  expect_error(b_mToM3(10, data.frame(a = 1)), "columns")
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

test_that("b_mFromStem handles zero, negative, NA and no limit", {

  r <- b_mFromStem(c(-1, 0, NA, 10), fixParams)
  expect_equal(r$b_m, c(0, 0, NA, r$b_m[4]))
  expect_equal(r$b_mMax, c(0, 0, NA, r$b_mMax[4]))
  expect_equal(r$ambiguous, c(FALSE, FALSE, NA, FALSE))
  expect_equal(b_mFromStem(fixStem(20, NULL), fixParams, factorLowerLimit = NULL)$b_m, 20,
               tolerance = 1e-6)
  expect_error(b_mFromStem(10, fixParams, factorLowerLimit = "a"), "factorLowerLimit")
})

test_that("b_mFromStem gives NA with a warning for unreachable stems", {

  expect_warning(r <- b_mFromStem(1e9, fixParams, maxB_m = 2000), "exceed")
  expect_true(is.na(r$b_m) && is.na(r$b_mMax))
})

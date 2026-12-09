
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

# fixture with every b_m and stem scaled by `s`: Table 4 and 5 'a' times s^(-b)
scaleFix <- function(s) {
  sc <- fixParams
  sc$table4$a <- sc$table4$a * s^(-sc$table4$b)
  sc$table5$a <- sc$table5$a * s^(-sc$table5$b)
  sc
}

test_that("b_mFromStem finds the cap release and the tangent in the first grid cell", {

  sc <- scaleFix(0.01)
  r <- b_mFromStem(0.36131379797388, sc)
  expect_lt(abs(r$b_m - 0.07162717494), 1e-8)
  r <- b_mFromStem(0.358580525398668, sc)
  expect_equal(r$b_mMax, 0.088075204, tolerance = 1e-6)
  expect_equal(r$b_m, 0.07108533, tolerance = 1e-5)
})

test_that("b_mFromStem rows are exactly independent (ambiguous flag included)", {

  sc <- scaleFix(0.2)
  alone <- b_mFromStem(7.182164770048618, sc, maxB_m = 3)
  both  <- b_mFromStem(c(7.182164770048618, 0.1), sc, maxB_m = 3)
  expect_identical(both[1, ], alone)
  st <- c(36, 5, 35.9, 20, 36.131379797, 36, 30)
  v <- b_mFromStem(st, fixParams)
  for (i in seq_along(st)) expect_identical(v[i, ], b_mFromStem(st[i], fixParams))
})

test_that("b_mFromStem resolves a dip after a cap release above 1000 t/ha", {

  g0 <- 1000 * 1.001^406; step <- 0.001 * g0
  bc <- g0 + 0.2 * step; xm <- g0 + 0.35 * step
  k <- 4 / (1 + (xm / bc)^2)
  p <- list(table4 = data.frame(a = k * xm^2, b = -2, k = k, cap = 4, volm = NA_real_),
            table5 = data.frame(a = 1, b = 0, k = 0, cap = 1, volm = NA_real_))
  fw <- function(bm) bm * pmin(k + p$table4$a * bm^-2, 4)
  st <- mean(fw(c(bc, xm)))
  expect_equal(st, 6003.192858254177, tolerance = 1e-9)
  r <- b_mFromStem(st, p, maxB_m = 3000)
  expect_equal(r$b_mMax, 1501.1824707, tolerance = 1e-7)
  expect_equal(fw(r$b_mMax), st, tolerance = 1e-9)
})

test_that("b_mFromStem keeps a genuine crossing just above the minimum", {

  r <- b_mFromStem(35.858052549866755, fixParams)
  expect_equal(r$b_mMax, 8.8078614564, tolerance = 1e-6)
})

test_that("b_mFromStem solves 50,000 stems quickly", {

  skip_on_cran()
  st <- seq(1, 400, length.out = 50000)
  elapsed <- system.time(r <- b_mFromStem(st, fixParams))[["elapsed"]]
  expect_lt(elapsed, 2)
  expect_false(anyNA(r$b_m))
})

test_that("b_mFromStem handles ACER PEN, NB ecozone 7, where a narrow dip follows the cap release", {

  p <- list(table4 = data.frame(a = 100, b = -2.478838, k = 1.022718, cap = 1.717188, volm = NA_real_),
            table5 = data.frame(a = 100, b = -1.87745, k = 0.985611, cap = 1.315141, volm = NA_real_))
  fw <- function(bm) {
    suppressMessages({
      eq2 <- nmfac(bm, bm, p$table4, lowerLimit = 1)
      unname(bm + eq2[, "b_n"] + sapfac(eq2, bm, p$table5, lowerLimit = 1))
    })
  }
  st <- 16.76868
  r <- b_mFromStem(st, p)
  expect_equal(fw(r$b_m), st, tolerance = 1e-8)
  expect_equal(fw(r$b_mMax), st, tolerance = 1e-8)
  expect_equal(r$b_mMax, 7.4483528, tolerance = 1e-6)
  expect_lte(r$b_m, 7.4253)
})

test_that("b_mFromStem gives NA with a warning for non-finite and repeated unreachable stems", {

  expect_warning(r <- b_mFromStem(c(Inf, 36), fixParams), "1 stem")
  expect_true(is.na(r$b_m[1]) && is.na(r$b_mMax[1]) && is.na(r$ambiguous[1]))
  expect_equal(r$b_m[2], 7.13667, tolerance = 1e-4)
  expect_warning(b_mFromStem(c(1e9, 1e9), fixParams), "^2 stem")
})

test_that("b_mFromStem does not bisect an exact boundary root again", {

  p1 <- list(table4 = data.frame(a = 10, b = -1, k = 2, cap = 3, volm = NA_real_),
             table5 = data.frame(a = 0, b = 0, k = 1, cap = 1, volm = NA_real_))
  r <- b_mFromStem(30, p1, maxB_m = 20, tol = 0.2)
  expect_equal(c(r$b_m, r$b_mMax), c(10, 10))
  expect_false(r$ambiguous)

  p2 <- list(table4 = data.frame(a = 3, b = -2, k = 2, cap = 5, volm = NA_real_),
             table5 = data.frame(a = 0, b = 0, k = 1, cap = 1, volm = NA_real_))
  r <- b_mFromStem(5, p2)
  expect_equal(c(r$b_m, r$b_mMax), c(1, 1.5), tolerance = 1e-7)
  # the cusp at 1 is hit exactly and emitted as it is (the gap to 1.5 is exactly 0.5, so the
  # ambiguous flag would rest on where the bisection of 1.5 ends: not asserted)
  expect_identical(r$b_m, 1)
})

test_that("b_mFromStem finds an equation 3 cap release in the first cell", {

  p <- list(table4 = data.frame(a = 0, b = 0, k = 1, cap = 1, volm = NA_real_),
            table5 = data.frame(a = 3 * (2e-7)^2, b = -2, k = 1, cap = 4, volm = NA_real_))
  r <- b_mFromStem(7.5e-7, p, maxB_m = 1, tol = 1e-12)
  expect_lt(abs(r$b_m - 1.875e-7), 1e-11)
  expect_lt(abs(r$b_mMax - 5.1861406616e-7), 1e-11)
  # the roots differ by 3e-7 T/ha, far below the 0.5 T/ha ambiguity threshold
  expect_false(r$ambiguous)
})

test_that("b_mFromStem keeps an equation 3 transition where the level is met exactly at a piece end", {

  # Table 4 stationary point 2 lies in the capped branch, where the equation 3 argument is 3 * b_m,
  # so it equals the Table 5 cap level 6 exactly at that partition point
  cap5 <- 2 + 2^-14
  p <- list(table4 = data.frame(a = 8, b = -2, k = 2, cap = 3, volm = NA_real_),
            table5 = data.frame(a = 36 * (cap5 - 1), b = -2, k = 1, cap = cap5, volm = NA_real_))
  st <- mean(c(6 * cap5, 2 * sqrt(p$table5$a)))
  r <- b_mFromStem(st, p, maxB_m = 10, tol = 1e-11)
  expect_equal(r$b_m, 1.99999999953, tolerance = 1e-10)
  expect_equal(r$b_mMax, 2.00010419306, tolerance = 1e-10)
})

test_that("b_mFromStem keeps both crossings next to a smooth minimum just below the stem", {

  s <- (0.5 - 1e-7) / (sqrt(1.5) - 2 * sqrt(6) / 5)
  p <- list(table4 = data.frame(a = 3 * s^2, b = -2, k = 2, cap = 5, volm = NA_real_),
            table5 = data.frame(a = 0, b = 0, k = 1, cap = 1, volm = NA_real_))
  r <- b_mFromStem(s * (2 * sqrt(6) + 2e-13), p, maxB_m = 10, tol = 1e-11)
  expect_equal(r$b_m, 1.9999996000, tolerance = 1e-9)
  expect_equal(r$b_mMax, 2.5000002116, tolerance = 1e-9)
  expect_true(r$ambiguous)

  # spruce fixture: stems a few 1e-12 above the minimum still give the two roots beside it
  st <- 35.858052539866755 + c(1e-12, 3e-12)   # minimum of the curve plus a few 1e-12
  r <- b_mFromStem(st, fixParams)
  expect_true(all(r$b_mMax > 8.8075204 + 1e-6))
  expect_equal(fixStem(r$b_mMax), st, tolerance = 1e-12)
})

test_that("b_mFromStem does not overflow the grid length near the largest doubles", {

  p <- list(table4 = data.frame(a = 0, b = 0, k = 1, cap = 1, volm = NA_real_),
            table5 = data.frame(a = 0, b = 0, k = 1, cap = 1, volm = NA_real_))
  r <- b_mFromStem(1e297, p, maxB_m = 1e298)
  expect_equal(r$b_m, 1e297, tolerance = 1e-8)
  expect_equal(r$b_mMax, 1e297, tolerance = 1e-8)
})

test_that("b_mFromStem treats -Inf as 0 or less and NaN as NA, without a warning", {

  expect_no_warning(r <- b_mFromStem(c(-Inf, NA, NaN), fixParams))
  expect_equal(r$b_m, c(0, NA, NA))
  expect_equal(r$b_mMax, c(0, NA, NA))
  expect_equal(r$ambiguous, c(FALSE, NA, NA))
})

test_that("b_mFromStem finds uniroot and optimize without stats on the search path", {

  # earlier re-review repros are tests above; this one (stats detached) is checked through the
  # namespace imports, as stats cannot be detached inside the test run
  imp <- getNamespaceImports("CBMutils")$stats
  expect_true(all(c("optimize", "uniroot") %in% imp))
})

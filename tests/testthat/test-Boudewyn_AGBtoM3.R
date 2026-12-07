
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

test_that("m3ToAGB matches a pinned forward value", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)  # lodgepole pine
  expect_equal(m3ToAGB(100, p), 105.5, tolerance = 0.1 / 105.5)
})

test_that("m3ToAGB equals the composition of the Boudewyn primitives", {

  vol <- c(1, 10, 50, 200, 600)
  for (sp in c(204, 304)) {  # 304 (subalpine fir): eq. 2 factor falls below 1 above ~131 m3/ha
    p <- boudewynParamsM3(sp, "BC", 9, bParams)
    for (ll in list(NULL, 1)) {
      suppressMessages({
        eq1   <- b_m(vol, bTable3 = p$table3)
        eq2   <- nmfac(eq1, vol, bTable4 = p$table4, lowerLimit = ll)
        eq3   <- sapfac(eq2, vol, bTable5 = p$table5, lowerLimit = ll)
        pstem <- biomProp(vol, type = "volume", bTable6 = p$table6, bTable7 = p$table7)[, "pstem"]
      })
      expected <- (eq1 + eq2[, "b_n"] + eq3) / pstem
      expect_equal(m3ToAGB(vol, p, factorLowerLimit = ll), unname(expected), tolerance = 1e-10,
                   info = paste(sp, if (is.null(ll)) "no limit" else "limit 1"))
    }
  }
})

test_that("nmfac and sapfac keep their behaviour unless lowerLimit is given", {

  p   <- boudewynParamsM3(304, "BC", 9, bParams)
  vol <- c(10, 200, 400)
  suppressMessages({
    eq1 <- b_m(vol, bTable3 = p$table3)
    f0  <- nmfac(eq1, vol, bTable4 = p$table4)
    f1  <- nmfac(eq1, vol, bTable4 = p$table4, lowerLimit = 1)
  })
  expect_true(any(f0[, "b_n"] < 0))          # factor below 1: negative non-merchantable stemwood
  expect_true(all(f1[, "b_n"] >= 0))
  expect_equal(f0[1, ], f1[1, ])            # unchanged where the factor is above 1
})

test_that("with the default lower limit, forward biomass keeps rising at high volume", {

  p <- boudewynParamsM3(304, "BC", 9, bParams)   # subalpine fir
  v <- seq(140, 600, by = 1)
  expect_true(all(diff(m3ToAGB(v, p)) > 0))
  expect_true(any(diff(m3ToAGB(v, p, factorLowerLimit = NULL)) < 0))
})

test_that("AGBtoM3 reaches mature paper birch biomass with the default lower limit", {

  p <- boudewynParamsM3(1303, "BC", 9, bParams)  # forward biomass peaks at ~123 t/ha without the limit
  res <- AGBtoM3(127.9, p)
  expect_false(is.na(res$vol))
  expect_equal(m3ToAGB(res$vol, p), 127.9, tolerance = 1e-6)
  expect_warning(AGBtoM3(127.9, p, factorLowerLimit = NULL, maxVol = 2000), "maxVol")
})

test_that("m3ToAGB is 0 at zero volume", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  expect_equal(m3ToAGB(0, p), 0)
  expect_equal(m3ToAGB(c(0, 100), p)[1], 0)
})

test_that("AGBtoM3 returns the starting volume (round trip through m3ToAGB)", {

  vol <- c(0.5, 5, 10, 15, 17, 20, 50, 100, 200, 400, 800)
  for (sp in c(204, 1201)) {  # lodgepole pine, trembling aspen: forward curve monotone
    p <- boudewynParamsM3(sp, "BC", 9, bParams)
    res <- AGBtoM3(m3ToAGB(vol, p), p)
    expect_s3_class(res, "data.table")
    expect_named(res, c("AGB", "vol", "volMax", "ambiguous", "lowConfidence"))
    expect_equal(res$vol, vol, tolerance = 1e-6, info = paste("canfi_species", sp))
    expect_equal(res$volMax, vol, tolerance = 1e-6, info = paste("canfi_species", sp))
  }
  # white spruce: round trip exact outside the range where forward biomass falls with volume
  p <- boudewynParamsM3(105, "BC", 9, bParams)
  v105 <- c(0.5, 5, 10, 50, 100, 200, 400, 800)
  expect_equal(AGBtoM3(m3ToAGB(v105, p), p)$vol, v105, tolerance = 1e-6)
})

test_that("AGBtoM3 reports both ends where one biomass matches several volumes", {

  # white spruce BC ecozone 9: forward biomass falls between about 13 and 21 m3/ha
  p <- boudewynParamsM3(105, "BC", 9, bParams)
  res <- AGBtoM3(m3ToAGB(17, p), p)
  expect_lt(res$vol, 17)
  expect_gt(res$volMax, 17)
  expect_true(res$lowConfidence)
  expect_equal(m3ToAGB(c(res$vol, res$volMax), p), rep(res$AGB, 2), tolerance = 1e-6)
})

test_that("AGBtoM3 returns the smallest volume where the forward curve is not monotone", {

  # white spruce BC ecozone 9: forward AGB dips slightly between 13 and 21 m3/ha
  p <- boudewynParamsM3(105, "BC", 9, bParams)
  g <- seq(10, 25, by = 0.01)
  a <- m3ToAGB(g, p)
  iDrop <- which(diff(a) < 0)
  skip_if(length(iDrop) == 0, "forward curve is monotone with these parameters")

  # a biomass value reached on the rise, again after the dip
  target <- (a[iDrop[1]] + min(a[iDrop[1]:length(a)])) / 2
  firstVol <- g[which(a >= target)[1]]

  res <- AGBtoM3(target, p)
  expect_lte(res$vol, firstVol + 1e-6)  # smallest root (extrema are refined on the grid)
  expect_equal(m3ToAGB(res$vol, p), target, tolerance = 1e-6)
})

test_that("AGBtoM3 gives 0 at zero biomass and keeps input order", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  expect_equal(AGBtoM3(0, p)$vol, 0)
  res <- AGBtoM3(c(50, 0, 10), p)
  expect_equal(nrow(res), 3L)
  expect_equal(res$AGB, c(50, 0, 10))
  expect_equal(res$vol[2], 0)
  expect_gt(res$vol[1], res$vol[3])
})

test_that("AGBtoM3 gives NA with a warning above the maximum volume", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  expect_warning(res <- AGBtoM3(c(100, 1e9), p, maxVol = 2000), "maxVol")
  expect_true(is.na(res$vol[2]))
  expect_false(is.na(res$vol[1]))
})

test_that("AGBtoM3 extends its search above 1000 m3/ha", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  expect_equal(AGBtoM3(m3ToAGB(1500, p), p)$vol, 1500, tolerance = 1e-6)
})

test_that("AGBtoM3 flags volumes below the Table 7 minimum as low confidence", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  res <- AGBtoM3(m3ToAGB(c(p$table7$vol_min / 2, 400), p), p)
  expect_equal(res$lowConfidence, c(TRUE, FALSE))
})

test_that("AGBtoM3 prints no messages", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  expect_no_message(AGBtoM3(c(5, 500), p))
})

# independent reference: all roots of m3ToAGB(v) = target on a fine grid, refined with uniroot()
allRoots <- function(target, p, upper = 1000, step = 0.001, factorLowerLimit = 1) {
  g <- seq(0, upper, by = step)
  s <- m3ToAGB(g, p, factorLowerLimit) - target
  j <- which(s[-length(s)] * s[-1] <= 0)
  vapply(j, function(k) if (s[k] == 0) g[k] else if (s[k + 1] == 0) g[k + 1] else
    uniroot(function(v) m3ToAGB(v, p, factorLowerLimit) - target, g[c(k, k + 1)], tol = 1e-10)$root, numeric(1))
}

test_that("AGBtoM3 matches the smallest and largest independent roots where biomass falls with volume", {

  p <- boudewynParamsM3(105, "BC", 9, bParams)   # white spruce
  for (v0 in c(12.9, 13.2, 13.3, 16, 20.5, 21, 25, 31)) {
    target <- m3ToAGB(v0, p)
    r <- allRoots(target, p)
    res <- AGBtoM3(target, p)
    expect_equal(res$vol,    min(r), tolerance = 1e-4, info = paste("v0 =", v0))
    expect_equal(res$volMax, max(r), tolerance = 1e-4, info = paste("v0 =", v0))
    expect_equal(res$ambiguous, max(r) - min(r) > 0.5, info = paste("v0 =", v0))
    expect_equal(res$lowConfidence, max(r) - min(r) > 0.5 || min(r) < p$table7$vol_min,
                 info = paste("v0 =", v0))
  }
})

test_that("AGBtoM3 handles a forward curve that falls at high volume", {

  # without the lower limit, forward biomass falls at high volume, so the last crossing is downward
  p <- boudewynParamsM3(301, "BC", 9, bParams)
  target <- m3ToAGB(40, p, factorLowerLimit = NULL)
  expect_no_error(res <- AGBtoM3(target, p, factorLowerLimit = NULL, maxVol = 1000))
  r <- allRoots(target, p, factorLowerLimit = NULL)
  expect_equal(res$vol,    min(r), tolerance = 1e-4)
  expect_equal(res$volMax, max(r), tolerance = 1e-4)
  expect_gt(res$volMax, 41)    # the downward crossing, beyond the peak
  expect_lt(m3ToAGB(res$volMax + 1, p, factorLowerLimit = NULL), target)
  expect_equal(m3ToAGB(res$volMax, p, factorLowerLimit = NULL), target, tolerance = 1e-6)
})

test_that("AGBtoM3 searches up to maxVol exactly", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  expect_no_warning(res <- AGBtoM3(m3ToAGB(10.25, p), p, maxVol = 10.25))
  expect_equal(res$vol, 10.25, tolerance = 1e-6)
})

test_that("boudewynParamsM3 is not fooled by columns named like its local variables", {

  bT <- lapply(bParams, function(t) {
    t <- data.table::copy(t)
    t[, c("sp", "ju", "ez", "mask", "rows") := list(100, "AB", 4L, TRUE, 1L)]
    t
  })
  p <- boudewynParamsM3(204, "BC", 9, bT)
  expect_equal(c(p$table3$canfi_species, p$table3$juris_id, p$table3$ecozone), c("204", "BC", "9"))
  expect_equal(p$table5$juris_id, "BC")
})

test_that("boudewynParamsM3 substitutes Table 5 for Yukon (YT)", {

  p <- boudewynParamsM3(105, "YT", 4, bParams)
  expect_equal(p$table5$juris_id, "NT")
})

test_that("m3ToAGB keeps NA volumes as NA", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  res <- m3ToAGB(c(NA, 100), p)
  expect_true(is.na(res[1]))
  expect_equal(res[2], m3ToAGB(100, p))
})

test_that("nmfac and sapfac defaults are unchanged: upper cap only", {

  p   <- boudewynParamsM3(304, "BC", 9, bParams)
  vol <- c(1, 10, 50, 200, 400)
  suppressMessages({
    eq1 <- b_m(vol, bTable3 = p$table3)
    eq2 <- nmfac(eq1, vol, bTable4 = p$table4)
    eq3 <- sapfac(eq2, vol, bTable5 = p$table5)
  })
  f2 <- pmin(p$table4$k + p$table4$a * eq1^p$table4$b, p$table4$cap)
  expect_equal(unname(eq2[, "b_nm"]), f2 * eq1)
  f3 <- pmin(p$table5$k + p$table5$a * eq2[, "b_nm"]^p$table5$b, p$table5$cap)
  expect_equal(unname(eq3), unname(f3 * eq2[, "b_nm"] - eq2[, "b_nm"]))
})

test_that("sapfac lowerLimit holds the sapling factor at 1", {

  t5 <- data.table::data.table(a = 1, b = 1, k = 0.5, cap = 2, volm = NA)  # factor 0.5 + b_nm
  eq2 <- cbind(b_n = c(0, 0), b_nm = c(0.1, 0.4))                          # factors 0.6, 0.9
  expect_true(all(sapfac(eq2, c(1, 2), bTable5 = t5) < 0))
  expect_equal(sapfac(eq2, c(1, 2), bTable5 = t5, lowerLimit = 1), c(0, 0))
})

test_that("m3ToAGB without the lower limit equals convertM3biom() total biomass", {

  vol <- c(5, 20, 80, 200, 400)
  for (k in list(c(204, "BC", 9), c(304, "BC", 9), c(101, "SK", 9))) {
    sp <- as.integer(k[1]); ju <- k[2]; ez <- as.integer(k[3])
    p <- boudewynParamsM3(sp, ju, ez, bParams)
    gen <- p$table3$genus
    meta <- data.table::data.table(gcids = 1L, species = "x", spatial_unit_id = 1L)
    gC   <- data.table::data.table(gcids = 1L, Age = seq_along(vol), MerchVolume = vol)
    spsM <- data.table::data.table(species = "x", canfi_species = sp, genus = gen)
    ecoz <- data.table::data.table(SpatialUnitID = 1L, EcoBoundaryID = ez, abreviation = ju)
    # suppressWarnings: convertM3biom() reads table6[, c1] (all rows) for the foliage proportion;
    # 204/BC/9 has two identical Table 6 rows, which only triggers a recycling warning
    pools <- suppressWarnings(suppressMessages(convertM3biom(meta, gC, spsM, ecoz, bParams$table3,
                                            bParams$table4, bParams$table5, bParams$table6, bParams$table7)))
    expect_equal(m3ToAGB(vol, p, factorLowerLimit = NULL), unname(rowSums(pools)), tolerance = 1e-8,
                 info = paste(k, collapse = "/"))
  }
})

test_that("boudewynParamsM3 errors on NA keys", {

  expect_error(boudewynParamsM3(NA_integer_, "BC", 9, bParams))
  expect_error(boudewynParamsM3(204, NA_character_, 9, bParams))
})

test_that("AGBtoM3 flags extrapolation above the Table 3 data range", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  res <- AGBtoM3(m3ToAGB(c(200, p$table3$volm * 1.2), p), p)
  expect_equal(res$lowConfidence, c(FALSE, TRUE))
})

test_that("AGBtoM3 keeps NA and non-positive biomass apart", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  res <- AGBtoM3(c(NA, -1, 0, 50), p)
  expect_true(is.na(res$vol[1]))
  expect_equal(res$vol[2:3], c(0, 0))
  expect_gt(res$vol[4], 0)
})

test_that("AGBtoM3 validates factorLowerLimit", {

  p <- boudewynParamsM3(204, "BC", 9, bParams)
  expect_error(AGBtoM3(50, p, factorLowerLimit = NA))
  expect_error(AGBtoM3(50, p, factorLowerLimit = c(1, 2)))
})

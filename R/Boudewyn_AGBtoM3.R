#' Select the Boudewyn et al. (2007) parameter rows for one species and location
#'
#' Picks the single row of each of Tables 3 to 7 of Boudewyn et al. (2007) that the
#' volume-to-biomass chain (equations 1 to 7) uses for one CanFI species, jurisdiction and
#' ecozone. Table 5 (sapling factors) is keyed by genus: its row is matched on the genus of the
#' Table 3 row and, where the jurisdiction has no Table 5 rows, on a substitute jurisdiction, as in
#' [convertM3biom()] (PE, QC, ON, MB, SK, YK, NU and NS use NB, NL, NL, AB, AB, NT, NT and NB;
#' the NFI tables code Yukon as YT, which also uses NT).
#'
#' @references
#' Boudewyn, P., Song, X., Magnussen, S., & Gillis, M. D. (2007). Model-based, volume-to-biomass
#' conversion for forested and vegetated land in Canada (BC-X-411). Natural Resource Canada,
#' Pacific Forestry Centre. <https://cfs.nrcan.gc.ca/pubwarehouse/pdfs/27434.pdf>
#'
#' @param canfi_species `integer` CanFI species code.
#' @param juris_id `character` jurisdiction (province or territory) abbreviation, e.g. `"BC"`.
#' @param ecozone `integer` ecozone identifier.
#' @param bTables named `list` of `data.frame`s `table3`, `table4`, `table5`, `table6` and
#'   `table7`: the volume-keyed parameter tables, available from
#'   <https://nfi.nfis.org/resources/biomass_models/appendix2_table3.csv> (and `table4` to `table7`).
#'
#' @return named `list` of one-row `data.table`s: `table3`, `table4`, `table5`, `table6`, `table7`.
#'
#' @export
#' @importFrom data.table as.data.table
boudewynParamsM3 <- function(canfi_species, juris_id, ecozone, bTables) {

  stopifnot(length(canfi_species) == 1, length(juris_id) == 1, length(ecozone) == 1)
  tblNames <- c("table3", "table4", "table5", "table6", "table7")
  if (!all(tblNames %in% names(bTables))) stop(
    "bTables must have elements: ", paste(shQuote(tblNames), collapse = ", "))

  # rows chosen by logical masks on plain data.frames: inside data.table's [ ], names such as the
  # arguments or local variables would be read as columns when a table has a column of that name
  key <- paste0("canfi_species ", canfi_species, ", juris_id ", juris_id, ", ecozone ", ecozone)
  pick <- function(tbl, name) {
    df <- as.data.frame(tbl)
    row <- df[df$canfi_species == canfi_species & df$juris_id == juris_id & df$ecozone == ecozone, , drop = FALSE]
    if (nrow(row) == 0) stop("No Boudewyn ", sub("table", "Table ", name), " parameters for ", key)
    as.data.table(row[1, , drop = FALSE])
  }
  out <- list(table3 = pick(bTables$table3, "table3"),
              table4 = pick(bTables$table4, "table4"))

  t5 <- as.data.frame(bTables$table5)
  substitute5 <- c(PE = "NB", QC = "NL", ON = "NL", MB = "AB", SK = "AB",
                   YK = "NT", YT = "NT", NU = "NT", NS = "NB")
  juris5 <- if (!juris_id %in% t5$juris_id && juris_id %in% names(substitute5)) substitute5[[juris_id]] else juris_id
  genus5 <- out$table3$genus
  row5 <- t5[t5$genus == genus5 & t5$juris_id == juris5 & t5$ecozone == ecozone, , drop = FALSE]
  if (nrow(row5) == 0) stop("No Boudewyn Table 5 parameters for genus ", genus5,
                            ", juris_id ", juris5, ", ecozone ", ecozone)
  out$table5 <- as.data.table(row5[1, , drop = FALSE])

  out$table6 <- pick(bTables$table6, "table6")
  out$table7 <- pick(bTables$table7, "table7")
  out
}

#' Total above ground biomass from gross merchantable volume
#'
#' Applies the volume-to-biomass chain of Boudewyn et al. (2007) (figure 3): equation 1 (Table 3)
#' gives stemwood of merchantable-sized trees, equation 2 (Table 4, capped) adds stemwood of
#' non-merchantable trees, equation 3 (Table 5, capped) adds stemwood of saplings, and dividing
#' total stemwood by the stemwood proportion of equations 4 to 7 (Table 6, with the Table 7 caps)
#' gives total above ground tree biomass. Uses [b_m()], [nmfac()], [sapfac()] and [biomProp()],
#' whose range messages are suppressed.
#'
#' @inherit boudewynParamsM3 references
#'
#' @param vol `numeric` gross merchantable volume per hectare (\eqn{m^3/ha}; net in BC).
#' @param params `list` of parameter rows from [boudewynParamsM3()].
#' @param factorLowerLimit `numeric` or `NULL`. Lower limit on the expansion factors of equations 2
#'   and 3 (default 1: non-merchantable and sapling stemwood are never negative). Boudewyn et al.
#'   (2007) added limits on the factors "to protect against gross inflations and erroneous
#'   shrinking of biomass"; the NFI tables give only the upper caps, and [convertM3biom()] applies
#'   only those. `NULL` reproduces [convertM3biom()] exactly. The two differ only where the fitted
#'   factor falls below 1, i.e. at high volume for some species (e.g. subalpine fir and paper
#'   birch in BC ecozone 9, above about 130 m^3/ha), where without the limit biomass falls as
#'   volume rises.
#'
#' @return `numeric` total above ground biomass (\eqn{T/ha}), one per `vol`; 0 where `vol` is 0,
#'   `NA` where `vol` is `NA`.
#'
#' @export
m3ToAGB <- function(vol, params, factorLowerLimit = 1) {

  out <- numeric(length(vol))
  out[is.na(vol)] <- NA_real_
  pos <- !is.na(vol) & vol > 0
  if (any(pos)) {
    v <- vol[pos]
    suppressMessages({
      eq1   <- b_m(v, bTable3 = params$table3)
      eq2   <- nmfac(eq1, v, bTable4 = params$table4, lowerLimit = factorLowerLimit)
      eq3   <- sapfac(eq2, v, bTable5 = params$table5, lowerLimit = factorLowerLimit)
      pstem <- biomProp(v, type = "volume", bTable6 = params$table6, bTable7 = params$table7)[, "pstem"]
    })
    out[pos] <- unname((eq1 + eq2[, "b_n"] + eq3) / pstem)
  }
  out
}

#' Gross merchantable volume from total above ground biomass
#'
#' Exact numerical inverse of [m3ToAGB()]: for each total above ground biomass value, finds the
#' gross merchantable volume (net in BC) whose biomass predicted by the volume-to-biomass chain of
#' Boudewyn et al. (2007) equals it.
#'
#' @details
#' Boudewyn et al. (2007) give models in one direction only, from merchantable volume to biomass.
#' This function inverts the *same* chain (equations 1 to 3 with Tables 3 to 5, and the
#' volume-keyed proportions of equations 4 to 7 with Tables 6 and 7), as implemented in
#' [m3ToAGB()] (identical to [convertM3biom()] with `factorLowerLimit = NULL`), so the result is
#' consistent with the forward conversion used for CBM-CFS3. Wherever the forward curve is monotone, converting a volume to biomass and back
#' returns the starting volume. It does not use the biomass-keyed tables 6_tb and 7_tb, which
#' split a known biomass into components but do not separate merchantable from non-merchantable
#' stemwood.
#'
#' The forward curve is not monotone everywhere: where the caps of equations 2 and 3 start to bind,
#' or where the fitted non-merchantable factor falls below 1 at high volume, biomass can fall while
#' volume rises, so one biomass value matches several volumes. `vol` is then the smallest and
#' `volMax` the largest of them, and `lowConfidence` is set. The smallest is the conservative
#' choice: it never overstates merchantable volume.
#'
#' Statistical note: the forward models were fitted with biomass as the response, and inverting a
#' fitted regression does not in general give the expected volume for a given biomass (the
#' calibration problem). For these near-linear power models the bias is small for mean volumes
#' of many stands in simulations with the current NFI parameters, but individual stands are not
#' covered by that result: their volumes carry the forward models' residual uncertainty, which is
#' largest at low volume. When the biomass is itself simulated (e.g. by LandR) rather than
#' measured, the exact inverse is the conversion that stays consistent with the forward chain.
#'
#' Method: the forward curve is evaluated on a grid (0 to 1000 \eqn{m^3/ha} by 0.1, the Table 7
#' breakpoints, the exact upper end, and each local extremum refined with [stats::optimize()]);
#' the running maximum gives the first crossing and the running maximum and minimum from the right
#' the last crossing; bisection on [m3ToAGB()] then locates each crossing to relative tolerance
#' `tol` (absolute below 1 \eqn{m^3/ha}). The grid is extended by doubling above 1000
#' \eqn{m^3/ha} only when a biomass value is not reached below it, up to `maxVol`; `volMax` is the
#' largest volume within the searched range.
#'
#' Volumes below the Table 7 minimum volume (`vol_min`), where the proportions are held constant,
#' are extrapolations and are also flagged in `lowConfidence`.
#'
#' @inherit boudewynParamsM3 references
#'
#' @param AGB `numeric` total above ground biomass (\eqn{T/ha}); LandR biomass in
#'   \eqn{g/m^2} divided by 100.
#' @inheritParams m3ToAGB
#' @param tol `numeric` relative tolerance on volume for the bisection.
#' @param maxVol `numeric` largest volume searched (\eqn{m^3/ha}); biomass above the largest
#'   forward biomass for volumes up to `maxVol` gives `NA` with a warning.
#'
#' @return `data.table` with columns `AGB` (the input), `vol` (smallest gross merchantable volume
#'   whose forward biomass equals `AGB`, \eqn{m^3/ha}; 0 where `AGB` is 0 or less), `volMax` (the
#'   largest such volume; equal to `vol` wherever the forward curve is monotone) and
#'   `lowConfidence` (`vol` below the Table 7 `vol_min`, or `volMax` more than 0.5 \eqn{m^3/ha}
#'   above `vol`), one row per `AGB`, in input order.
#'
#' @export
#' @importFrom data.table data.table
#' @importFrom stats optimize
AGBtoM3 <- function(AGB, params, tol = 1e-8, maxVol = 1e5, factorLowerLimit = 1) {

  stopifnot(is.numeric(tol), length(tol) == 1, tol > 0,
            is.numeric(maxVol), length(maxVol) == 1, is.finite(maxVol), maxVol > 0)

  vol <- volMax <- numeric(length(AGB))
  vol[is.na(AGB)] <- volMax[is.na(AGB)] <- NA_real_
  todo <- which(!is.na(AGB) & AGB > 0)

  if (length(todo) > 0) {
    target <- AGB[todo]
    upper <- min(1000, maxVol)
    repeat {
      gv <- .AGBtoM3grid(params, upper, factorLowerLimit)
      if (max(target) <= max(gv$f) || upper >= maxVol) break
      upper <- min(upper * 2, maxVol)
    }
    g <- gv$g; f <- gv$f; n <- length(g)

    tooBig <- target > max(f)
    if (any(tooBig)) warning(sum(tooBig), " biomass value(s) exceed the largest biomass reached ",
                             "for volumes up to maxVol (", maxVol, " m3/ha); volume set to NA")

    ok <- which(!tooBig)
    if (length(ok) > 0) {
      t <- target[ok]

      # bisection between g[lo] and g[hi] for the crossing of target t. Ascending: m3ToAGB(lo) < t
      # <= m3ToAGB(hi), returns the smallest volume reaching t; descending: m3ToAGB(lo) >= t >
      # m3ToAGB(hi), returns the largest volume still reaching t.
      bisect <- function(lo, hi, tt, ascending) {
        for (iter in seq_len(200)) {
          if (all(hi - lo <= tol * pmax(1, hi))) break
          mid <- (lo + hi) / 2
          reach <- m3ToAGB(mid, params, factorLowerLimit) >= tt
          if (ascending) { hi[reach] <- mid[reach]; lo[!reach] <- mid[!reach] }
          else           { lo[reach] <- mid[reach]; hi[!reach] <- mid[!reach] }
        }
        if (ascending) hi else lo
      }

      # smallest volume: first grid point where the running maximum reaches t; f[1] = 0 < t
      i <- findInterval(t, cummax(f), left.open = TRUE) + 1L
      vol[todo[ok]] <- bisect(g[i - 1L], g[i], t, ascending = TRUE)

      # largest volume: last grid point J with f >= t (suffix maximum). If J < n the curve crosses t
      # downwards in [g[J], g[J + 1]]; if J == n, the last upward crossing is after the last grid
      # point K with f < t (suffix minimum)
      J <- findInterval(-t, -rev(cummax(rev(f))))       # suffix max is non-increasing
      vm <- numeric(length(t))
      dn <- J < n
      if (any(dn)) vm[dn] <- bisect(g[J[dn]], g[J[dn] + 1L], t[dn], ascending = FALSE)
      if (any(!dn)) {
        K <- findInterval(t[!dn], rev(cummin(rev(f))), left.open = TRUE)  # suffix min non-decreasing
        vm[!dn] <- ifelse(f[n] == t[!dn] & K == n, g[n],
                          bisect(g[pmax(K, 1L)], g[pmin(K + 1L, n)], t[!dn], ascending = TRUE))
      }
      volMax[todo[ok]] <- vm
    }
    vol[todo[tooBig]] <- volMax[todo[tooBig]] <- NA_real_
  }

  data.table(AGB = AGB, vol = vol, volMax = volMax,
             lowConfidence = vol < params$table7$vol_min | volMax - vol > 0.5)
}

# Volume grid for AGBtoM3(): 0 to `upper` by 0.1 m3/ha, the exact upper end, the Table 7
# vol_min / vol_max breakpoints, and every local extremum of the forward curve refined with
# optimize(), so that between neighbouring grid points the forward curve is (to the refinement
# tolerance) monotone and no crossing is missed.
.AGBtoM3grid <- function(params, upper, factorLowerLimit) {
  g <- sort(unique(c(seq(0, upper, by = 0.1), upper,
                     params$table7$vol_min, params$table7$vol_max)))
  g <- g[g >= 0 & g <= upper]
  f <- m3ToAGB(g, params, factorLowerLimit)
  d <- sign(diff(f))
  ext <- which(d[-1] != d[-length(d)] & d[-1] != 0 & d[-length(d)] != 0) + 1L   # interior extrema
  if (length(ext) > 0) {
    xs <- vapply(ext, function(k) {
      optimize(function(v) m3ToAGB(v, params, factorLowerLimit), interval = g[c(k - 1L, k + 1L)],
               maximum = d[k - 1L] > 0, tol = 1e-9)[[1]]
    }, numeric(1))
    g <- sort(unique(c(g, xs)))
    f <- m3ToAGB(g, params, factorLowerLimit)
  }
  list(g = g, f = f)
}

#' Select the Boudewyn et al. (2007) parameter rows for one species and location
#'
#' Picks the single row of each of Tables 3 to 7 of Boudewyn et al. (2007) that the
#' volume-to-biomass chain (equations 1 to 7) uses for one CanFI species, jurisdiction and
#' ecozone. Table 5 (sapling factors) is keyed by genus: its row is matched on the genus of the
#' Table 3 row and, where the jurisdiction has no Table 5 rows, on a substitute jurisdiction, as in
#' [convertM3biom()] (PE, QC, ON, MB, SK, YK, NU and NS use NB, NL, NL, AB, AB, NT, NT and NB).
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

  # local copies: inside data.table's [ ], the argument names would be read as column names
  sp <- canfi_species; ju <- juris_id; ez <- ecozone
  key <- paste0("canfi_species ", sp, ", juris_id ", ju, ", ecozone ", ez)
  pick <- function(tbl, name) {
    tbl <- as.data.table(tbl)
    row <- tbl[tbl$canfi_species == sp & tbl$juris_id == ju & tbl$ecozone == ez]
    if (nrow(row) == 0) stop("No Boudewyn ", sub("table", "Table ", name), " parameters for ", key)
    row[1]
  }
  out <- list(table3 = pick(bTables$table3, "table3"),
              table4 = pick(bTables$table4, "table4"))

  t5 <- as.data.table(bTables$table5)
  substitute5 <- c(PE = "NB", QC = "NL", ON = "NL", MB = "AB", SK = "AB", YK = "NT", NU = "NT", NS = "NB")
  ju5 <- if (!ju %in% t5$juris_id && ju %in% names(substitute5)) substitute5[[ju]] else ju
  gen <- out$table3$genus
  row5 <- t5[t5$genus == gen & t5$juris_id == ju5 & t5$ecozone == ez]
  if (nrow(row5) == 0) stop("No Boudewyn Table 5 parameters for genus ", gen,
                            ", juris_id ", ju5, ", ecozone ", ez)
  out$table5 <- row5[1]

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
#'
#' @return `numeric` total above ground biomass (\eqn{T/ha}), one per `vol`; 0 where `vol` is 0.
#'
#' @export
m3ToAGB <- function(vol, params) {

  out <- numeric(length(vol))
  pos <- vol > 0
  if (any(pos)) {
    v <- vol[pos]
    suppressMessages({
      eq1   <- b_m(v, bTable3 = params$table3)
      eq2   <- nmfac(eq1, v, bTable4 = params$table4)
      eq3   <- sapfac(eq2, v, bTable5 = params$table5)
      pstem <- biomProp(v, type = "volume", bTable6 = params$table6, bTable7 = params$table7)[, "pstem"]
    })
    out[pos] <- unname((eq1 + eq2[, "b_n"] + eq3) / pstem)
  }
  out
}

#' Gross merchantable volume from total above ground biomass
#'
#' Exact numerical inverse of [m3ToAGB()]: for each total above ground biomass value, finds the
#' gross merchantable volume whose biomass predicted by the volume-to-biomass chain of Boudewyn et
#' al. (2007) equals it.
#'
#' @details
#' Boudewyn et al. (2007) give models in one direction only, from merchantable volume to biomass.
#' This function inverts the *same* chain (equations 1 to 3 with Tables 3 to 5, and the
#' volume-keyed proportions of equations 4 to 7 with Tables 6 and 7), so that converting a volume
#' to biomass and back returns the starting volume, and the result is consistent with the forward
#' conversion used by CBM-CFS3 and [convertM3biom()]. It does not use the biomass-keyed tables
#' 6_tb and 7_tb, which split a known biomass into components but do not separate merchantable
#' from non-merchantable stemwood.
#'
#' Statistical note: the forward models were fitted with biomass as the response, and inverting a
#' fitted regression does not in general give the expected volume for a given biomass (the
#' calibration problem). For these near-linear power models the bias in mean volumes is small
#' (under 1% in a simulation with the current NFI parameters), and when the biomass is itself
#' simulated (e.g. by LandR) rather than measured, the exact inverse is the conversion that stays
#' consistent with the forward chain. Individual-stand volumes carry the forward models' residual
#' uncertainty, which is largest at low volume.
#'
#' Method: the forward curve is evaluated on a 0.5 m^3/ha grid; its running maximum gives, for each
#' target, the first grid interval where the target is reached, and bisection on [m3ToAGB()] in that
#' interval gives the volume. Where the forward curve is not monotone (the caps of equations 2 and 3
#' can make biomass fall over a range of volumes, so that one biomass value matches several
#' volumes), `vol` is the smallest such volume and `volMax` the largest, to the grid resolution.
#' The smallest is the conservative choice: it never overstates merchantable volume.
#' The grid is extended by doubling above 1000 m^3/ha as needed, up to `maxVol`.
#'
#' Volumes below the Table 7 minimum volume (`vol_min`), where the proportions are held constant,
#' are extrapolations and are flagged in `lowConfidence`.
#'
#' @inherit boudewynParamsM3 references
#'
#' @param AGB `numeric` total above ground biomass (\eqn{T/ha}); LandR biomass in
#'   \eqn{g/m^2} divided by 100.
#' @inheritParams m3ToAGB
#' @param tol `numeric` relative tolerance on volume for the bisection.
#' @param maxVol `numeric` largest volume searched (\eqn{m^3/ha}); biomass beyond the forward
#'   biomass at `maxVol` gives `NA` with a warning.
#'
#' @return `data.table` with columns `AGB` (the input), `vol` (smallest gross merchantable volume
#'   whose forward biomass equals `AGB`, \eqn{m^3/ha}; 0 where `AGB` is 0 or less), `volMax` (the
#'   largest such volume; equal to `vol` wherever the forward curve is monotone) and
#'   `lowConfidence` (`vol` below the Table 7 `vol_min`, or `volMax` more than 0.5 \eqn{m^3/ha}
#'   above `vol`), one row per `AGB`, in input order.
#'
#' @export
#' @importFrom data.table data.table
AGBtoM3 <- function(AGB, params, tol = 1e-8, maxVol = 1e5) {

  vol <- volMax <- numeric(length(AGB))
  vol[is.na(AGB)] <- volMax[is.na(AGB)] <- NA_real_
  todo <- which(!is.na(AGB) & AGB > 0)

  if (length(todo) > 0) {
    target <- AGB[todo]
    upper <- min(1000, maxVol)
    repeat {
      g    <- seq(0, upper, by = 0.5)
      fraw <- m3ToAGB(g, params)
      if (max(target) <= max(fraw) || upper >= maxVol) break
      upper <- min(upper * 2, maxVol)
    }

    tooBig <- target > max(fraw)
    if (any(tooBig)) warning(sum(tooBig), " biomass value(s) exceed the biomass at maxVol (",
                             maxVol, " m3/ha); volume set to NA")

    ok <- which(!tooBig)
    if (length(ok) > 0) {
      t <- target[ok]
      # bisection on m3ToAGB in the grid interval [g[j], g[j + 1]], where m3ToAGB(g[j]) < t <= m3ToAGB(g[j + 1])
      bisect <- function(j) {
        lo <- g[j]; hi <- g[j + 1L]
        for (iter in seq_len(200)) {
          mid <- (lo + hi) / 2
          below <- m3ToAGB(mid, params) < t
          lo[below]  <- mid[below]
          hi[!below] <- mid[!below]
          if (all(hi - lo <= tol * pmax(1, hi))) break
        }
        hi
      }
      # smallest volume: first interval where the running maximum reaches t
      vol[todo[ok]]    <- bisect(findInterval(t, cummax(fraw), left.open = TRUE))
      # largest volume: last interval below t of the running minimum from the right
      volMax[todo[ok]] <- bisect(findInterval(t, rev(cummin(rev(fraw))), left.open = TRUE))
    }
    vol[todo[tooBig]] <- volMax[todo[tooBig]] <- NA_real_
  }

  data.table(AGB = AGB, vol = vol, volMax = volMax,
             lowConfidence = vol < params$table7$vol_min | volMax - vol > 0.5)
}

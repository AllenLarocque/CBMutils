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

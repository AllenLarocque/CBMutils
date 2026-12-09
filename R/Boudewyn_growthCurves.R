utils::globalVariables(c(
  "a1", "a2", "a3", "b1", "b2", "b3", "c1", "c2", "c3",
  "Age", "eco", "gcids",
  "spatialUnitID", "SpatialUnitID", "species", "speciesName",
  "p_sw_low", "p_sw_high", "p_sb_low", "p_sb_high",
  "p_br_low", "p_br_high", "p_fl_low", "p_fl_high"
))

#' Calculate stemwood biomass (per ha) of live merchantable trees
#'
#' Implements equation 1 of Boudewyn et al. (2007) to determines the total stemwood biomass of
#' merchantable trees (in metric tonnes per hectare; \eqn{T/ha}),
#' using parameters \eqn{a} and \eqn{b} from Table 3.
#'
#' @references
#' Boudewyn, P., Song, X., Magnussen, S., & Gillis, M. D. (2007). Model-based, volume-to-biomass
#' conversion for forested and vegetated land in Canada (BC-X-411). Natural Resource Canada,
#' Pacific Forestry Centre. <https://cfs.nrcan.gc.ca/pubwarehouse/pdfs/27434.pdf>
#'
#' @param vol gross merchantable volume per hectare (\eqn{m^3/ha})
#' @template bTable3
#'
#' @return stemwood biomass of merchantable trees (\eqn{b_m} in units \eqn{T/ha})
#'
#' @importFrom data.table as.data.table
#' @export
b_m <- function(vol, bTable3){

  # Read Boudewyn parameters
  colExpect <- c("a", "b", "volm")
  if (!all(colExpect %in% names(bTable3))) stop(
    "bTable3 must have columns: ", paste(shQuote(colExpect), collapse = ", "))
  bTable3 <- unique(as.data.table(bTable3)[, .SD, .SDcols = colExpect])
  if (!isTRUE(nrow(bTable3) == 1)) stop("bTable3 must contain a single unique set of parameters")

  # flag if vol in growth curve is above the max vol the model was developed on
  if (!is.na(unique(bTable3$volm))) {
    if (max(vol) > unique(bTable3$volm)) {
      message("The volumes in the growth information provided are greater than the maximum volume ",
              "the stem wood model was developed with.")
    }
  }
  b_m <- unique(bTable3$a) * vol ^ unique(bTable3$b)
  return(b_m)
}

#' Expansion factor for non-merchantable live tree biomass
#'
#' Implements equation 2 of Boudewyn et al. (2007), used to determine the total stem wood biomass
#' (in metric tonnes per hectare; \eqn{T/ha}) of non-merchantable trees (\eqn{B_n}), together
#' with the stemwood biomass of live merchantable and non-merchantable trees (\eqn{B_{nm}}),
#' using parameters \eqn{a}, \eqn{b}, and \eqn{k} from Table 4.
#'
#' @references
#' Boudewyn, P., Song, X., Magnussen, S., & Gillis, M. D. (2007). Model-based, volume-to-biomass
#' conversion for forested and vegetated land in Canada (BC-X-411). Natural Resource Canada,
#' Pacific Forestry Centre. <https://cfs.nrcan.gc.ca/pubwarehouse/pdfs/27434.pdf>
#'
#' @param eq1 stemwood biomass of merchantable trees (\eqn{T/ha}) from equation 1 of
#' Boudewyn et al. (2007) (i.e., the result of \code{\link{b_m}}).
#' @param vol gross merchantable volume per hectare (\eqn{m^3/ha})
#' @template bTable4
#'
#' @param lowerLimit `numeric` or `NULL` (default). Lower limit on the expansion factor; `NULL`
#'   applies only the upper cap, as before. A limit of 1 keeps the non-merchantable (or sapling)
#'   stemwood from becoming negative where the fitted factor falls below 1 at high volume.
#'
#' @return two-column matrix with columns corresponding to \eqn{b_n} and \eqn{b_{nm}}
#'
#' @importFrom data.table as.data.table
#' @export
nmfac <- function(eq1, vol, bTable4, lowerLimit = NULL) {

  # Read Boudewyn parameters
  colExpect <- c("a", "b", "k", "cap", "volm")
  if (!all(colExpect %in% names(bTable4))) stop(
    "bTable4 must have columns: ", paste(shQuote(colExpect), collapse = ", "))
  bTable4 <- unique(as.data.table(bTable4)[, .SD, .SDcols = colExpect])
  if (!isTRUE(nrow(bTable4) == 1)) stop("bTable4 must contain a single unique set of parameters")

  # flag if vol in growth curve is above the max vol the model was developed on
  if (!is.na(unique(bTable4$volm))) {
    if (max(vol) > unique(bTable4$volm)) {
      message("The volumes in the growth information provided are greater than the maximum volume ",
              "the non-merch sized tree model was developed with.")
    }
  }
  nmFac <- unique(bTable4$k) + (unique(bTable4$a) * eq1 ^ unique(bTable4$b))
  # caps on non-merch trees provided in table 4
  nmFac[which(nmFac > bTable4$cap)] <- unique(bTable4$cap)
  if (!is.null(lowerLimit)) nmFac[which(nmFac < lowerLimit)] <- lowerLimit
  b_nm <- nmFac * eq1
  b_n <- b_nm - eq1
  return(cbind(b_n = b_n, b_nm = b_nm))
}

#' Expansion factor for sapling-sized trees
#'
#' Implements equation 3 of Boudewyn et al. (2007), used to determine the total stem wood biomass
#' (in metric tonnes per hectare; \eqn{T/ha}) of sapling-sized trees (\eqn{B_s}),
#' using parameters \eqn{a}, \eqn{b}, and \eqn{k} from Table 5.
#'
#' @references
#' Boudewyn, P., Song, X., Magnussen, S., & Gillis, M. D. (2007). Model-based, volume-to-biomass
#' conversion for forested and vegetated land in Canada (BC-X-411). Natural Resource Canada,
#' Pacific Forestry Centre. <https://cfs.nrcan.gc.ca/pubwarehouse/pdfs/27434.pdf>
#'
#' @param eq2 two-column matrix giving stemwood biomass of non-merchantable trees
#' (i.e., \eqn{b_n} given in units \eqn{T/ha}), and merchantable + non-merchantable trees
#' (i.e., \eqn{b_{nm}} given in units \eqn{T/ha}), from equation 2 of Boudewyn et al. (2007)
#' (i.e., the result of \code{\link{nmfac}}).
#' @param vol gross merchantable volume per hectare (\eqn{m^3/ha})
#' @template bTable5
#'
#' @param lowerLimit `numeric` or `NULL` (default). Lower limit on the expansion factor; `NULL`
#'   applies only the upper cap, as before. A limit of 1 keeps the non-merchantable (or sapling)
#'   stemwood from becoming negative where the fitted factor falls below 1 at high volume.
#'
#' @return stemwood biomass of sapling-sized trees (\eqn{b_s} in units \eqn{T/ha})
#'
#' @importFrom data.table as.data.table
#' @export
sapfac <- function(eq2, vol, bTable5, lowerLimit = NULL){

  # Read Boudewyn parameters
  colExpect <- c("a", "b", "k", "cap", "volm")
  if (!all(colExpect %in% names(bTable5))) stop(
    "bTable5 must have columns: ", paste(shQuote(colExpect), collapse = ", "))
  bTable5 <- unique(as.data.table(bTable5)[, .SD, .SDcols = colExpect])
  if (!isTRUE(nrow(bTable5) == 1)) stop("bTable5 must contain a single unique set of parameters")

  # flag if vol in growth curve is above the max vol the model was developed on
  if (!is.na(unique(bTable5$volm))) {
    if (max(vol) > unique(bTable5$volm)) {
      message("The volumes in the growth information provided are greater than the maximum volume ",
              "the sappling model was developed with.")
    }
  }
  # caps on sapling fraction provided in bTable5
  sapFac <- unique(bTable5$k) + (unique(bTable5$a) * eq2[, 2] ^ unique(bTable5$b))
  sapFac[which(sapFac > bTable5$cap)] <- unique(bTable5$cap)
  if (!is.null(lowerLimit)) sapFac[which(sapFac < lowerLimit)] <- lowerLimit
  b_snm <- sapFac * eq2[, 2]
  b_s <- b_snm - eq2[, 2]
  return(b_s)
}

#' Proportions of total tree biomass in stemwood, bark, branches, and foliage
#'
#' Implements equations 4-7 of Boudewyn et al. (2007), used to determine the proportions
#' of total tree biomass in stemwood, bark, branches, and foliage
#' (\eqn{p_{stemwood}}, \eqn{p_{bark}}, \eqn{p_{branches}}, \eqn{p_{foliage}}, respectively),
#' using parameters \eqn{a}, \eqn{b} from Table 6 and volume-proportion caps
#' from Table 7.
#'
#' TODO: will eventually add species, ecozone
#'
#' @references
#' Boudewyn, P., Song, X., Magnussen, S., & Gillis, M. D. (2007). Model-based, volume-to-biomass
#' conversion for forested and vegetated land in Canada (BC-X-411). Natural Resource Canada,
#' Pacific Forestry Centre. <https://cfs.nrcan.gc.ca/pubwarehouse/pdfs/27434.pdf>
#'
#' @param x `vector` gross merchantable volume per hectare (\eqn{m^3/ha}) or
#' total biomass (\eqn{tonnes/ha})
#' @param type `character` specifies if the `x` represents gross merchantable
#' volume per hectare ("volume") or total biomass ("biomass").
#' @template bTable6
#' @template bTable7
#' @template bTable6tb
#' @template bTable7tb
#'
#' @return four-column matrix will columns corresponding to \eqn{p_{stemwood}}, \eqn{p_{bark}},
#' \eqn{p_{branches}}, and \eqn{p_{foliage}}
#'
#' @importFrom data.table as.data.table fread is.data.table
#' @export
biomProp <- function(x, type = "volume", bTable6 = NULL, bTable7 = NULL, bTable6tb = NULL, bTable7tb = NULL){

  # Read Boudewyn parameters
  if (!type %in% c("volume", "biomass")) stop("The argument type in biomProp() needs to be `volume` or `biomass`")
  if (type == "biomass"){
    bTable6 <- bTable6tb
    bTable7 <- bTable7tb
  }

  if (type == "volume"){
    if(any(!(c("vol_min", "vol_max") %in% colnames(bTable7)))) {
      stop("The parameter tables do not have the correct columns for ", type, " inputs.")
    }
    caps <- as.numeric(bTable7[1 ,c("vol_min", "vol_max")])
  }
  if (type == "biomass") {
    if(any(!(c("biom_min", "biom_max") %in% colnames(bTable7)))) {
      stop("The parameter tables do not have the correct columns for ", type, " inputs.")
    }
    caps <- as.numeric(bTable7[1 ,c("biom_min", "biom_max")])
  }

  # flag if vol in below vol_min or above vol_max (when not NA)
  # the model was developed on
  # DC 2025-03-07: ONLY FOR VOLUME. MUTED FOR BIOMASS BECAUSE IT HAPPENS ALL THE
  # TIME WHEN CREATING YIELD TABLES FROM LANDR
  if (length(is.na(unique(caps[1]))) > 0 & type == "volume") {
    testVec <- min(x) < unique(caps[1])
    if (any(testVec)) {
      message("Some volumes in the growth information provided are smaller than ",
              "the minimum volume the proportions model was developed with.")
    }
  }

  if (length(is.na(unique(caps[2]))) > 0 & type == "volume") {
    testVec <- max(x) > unique(caps[2])
    if (any(testVec)) {
      message("Some volumes in the growth information provided are larger than ",
              "the maximum volume the proportions model was developed with.")
    }
  }


  lvol <- log(x + 5)

 ## denominator is the same for all 4 equations
  denom <- (1 + exp(bTable6[1, a1] + bTable6[1, a2] * x + bTable6[1, a3] * lvol) +
              exp(bTable6[1, b1] + bTable6[1, b2] * x + bTable6[1, b3] * lvol) +
              exp(bTable6[1, c1] + bTable6[1, c2] * x + bTable6[1, c3] * lvol))
  ## for each proportion, enforce caps per table 7
  pstem <- 1 / denom
  pstem[which(x < caps[1])] <- bTable7[1, p_sw_low]
  pstem[which(x > caps[2])] <- bTable7[1, p_sw_high]

  pbark <- exp(bTable6[1, a1] + bTable6[1, a2] * x + bTable6[1, a3] * lvol) / denom
  pbark[which(x < caps[1])] <- bTable7[1, p_sb_low]
  pbark[which(x > caps[2])] <- bTable7[1, p_sb_high]

  pbranches <- exp(bTable6[1, b1] + bTable6[1, b2] * x + bTable6[1, b3] * lvol) / denom
  pbranches[which(x < caps[1])] <- bTable7[1, p_br_low]
  pbranches[which(x > caps[2])] <- bTable7[1, p_br_high]

  pfol <- exp(bTable6[, c1] + bTable6[1, c2] * x + bTable6[1, c3] * lvol) / denom
  pfol[which(x < caps[1])] <- bTable7[1, p_fl_low]
  pfol[which(x > caps[2])] <- bTable7[1, p_fl_high]

  propVect <- cbind(pstem = pstem, pbark = pbark, pbranches = pbranches, pfol = pfol)

  if(any(abs(rowSums(propVect) - 1) > 0.001)) {
    stop("The sums of biomass proportions do not sum to 1...")
  }

  return(propVect)
}

#' Calculate biomass from gross merchantable volume
#'
#' Implements the flowchart from figure 3 of Boudewyn et al. (2007) to determined the
#' total above ground biomass (\eqn{T/ha}) from gross merchantable volume (\eqn{m^3/ha}).
#'
#' @references
#' Boudewyn, P., Song, X., Magnussen, S., & Gillis, M. D. (2007). Model-based, volume-to-biomass
#' conversion for forested and vegetated land in Canada (BC-X-411). Natural Resource Canada,
#' Pacific Forestry Centre. <https://cfs.nrcan.gc.ca/pubwarehouse/pdfs/27434.pdf>
#'
#' @param meta Growth curve metadata
#' @param gCvalues Growth curve volume values for each age
#' @param spsMatch Species associated with growth curve
#' @param ecozones Ecozone associated with the growth curve
#' @template bTable3
#' @template bTable4
#' @template bTable5
#' @template bTable6
#' @template bTable7
#'
#' @return three-column matrix with columns corresponding to biomass (\eqn{T/ha}) for
#' total merchantable, foliage, and other.
#'
#' @importFrom data.table as.data.table fread is.data.table
#' @export
convertM3biom <- function(meta, gCvalues, spsMatch, ecozones,
                          bTable3 = "https://nfi.nfis.org/resources/biomass_models/appendix2_table3.csv",
                          bTable4 = "https://nfi.nfis.org/resources/biomass_models/appendix2_table4.csv",
                          bTable5 = "https://nfi.nfis.org/resources/biomass_models/appendix2_table5.csv",
                          bTable6 = "https://nfi.nfis.org/resources/biomass_models/appendix2_table6.csv",
                          bTable7 = "https://nfi.nfis.org/resources/biomass_models/appendix2_table7.csv") {

  # Read Boudewyn parameters
  if (!is.data.table(bTable3)) bTable3 <- if (is.data.frame(bTable3)) as.data.table(bTable3) else fread(bTable3)
  if (!is.data.table(bTable4)) bTable4 <- if (is.data.frame(bTable4)) as.data.table(bTable4) else fread(bTable4)
  if (!is.data.table(bTable5)) bTable5 <- if (is.data.frame(bTable5)) as.data.table(bTable5) else fread(bTable5)
  if (!is.data.table(bTable6)) bTable6 <- if (is.data.frame(bTable6)) as.data.table(bTable6) else fread(bTable6)
  if (!is.data.table(bTable7)) bTable7 <- if (is.data.frame(bTable7)) as.data.table(bTable7) else fread(bTable7)

  oneCurve <- gCvalues[gcids == meta$gcids, ]
  # the Boudewyn models do not deal with 0s
  oneCurve <- oneCurve[Age != 0,]
  spec <- unique(spsMatch[species == meta$species, ]$canfi_species)
  ## might have to put in a loop here for each ecozone?
  ez <- ecozones[SpatialUnitID == meta$spatial_unit_id, ]$EcoBoundaryID
  jurisID <- ecozones[SpatialUnitID == meta$spatial_unit_id, ]$abreviation
  gen <- unique(spsMatch[species == meta$species, ]$genus)

  bTable3 <- bTable3[canfi_species == spec & ecozone == ez & juris_id == jurisID,]
  bTable4 <- bTable4[canfi_species == spec & ecozone == ez & juris_id == jurisID,]
  bTable6 <- bTable6[canfi_species == spec & ecozone == ez & juris_id == jurisID,]
  bTable7 <- bTable7[canfi_species == spec & ecozone == ez & juris_id == jurisID,]
  # table 5 is different than the others
  if (any(!jurisID %in% bTable5$juris_id)){
    abreviation <- c("PE", "QC", "ON", "MB", "SK", "YK", "NU", "NS")
    tabreviation <- c("NB", "NL", "NL", "AB", "AB", "NT", "NT", "NB")
    abreviationReplace <- data.table(abreviation, tabreviation)
    thisAdminT <- merge(abreviationReplace, ecozones)
    thisAdminT[, c("abreviation", "tabreviation") := list(tabreviation, NULL)]
    jurisID <- thisAdminT[SpatialUnitID == meta$spatial_unit_id, ]$abreviation
  }
  bTable5 <- bTable5[genus == gen & ecozone == ez & juris_id == jurisID,]

  # Equations are numbered following the flowchart of the biomass model application in
  # Boudewyn et al. 2007 p7 (Fig3)
  # eq1 returns the total stem wood biomass in metric tonnes/ha, when you give it
  # the gross merchantable volume/ha. Parameters a and b are in bTable3
  eq1 <- b_m(oneCurve$MerchVolume, bTable3 = bTable3)
  # eq2 returns a two column matrix giving the biomass of the non-merch sized
  # trees (b_n) and b_nm which is the sum of the total stem wood biomass of merch size
  # live plus, the stem wood live of non merch-sized trees, given the total
  # stem wood biomass per ha of live merch size trees (in tonnes/ha)
  eq2 <- nmfac(eq1 = eq1, vol = oneCurve$MerchVolume, bTable4 = bTable4)
  # eq3 is for biomass of the saplings, the smallest of the non-merch trees. The
  # non-merch biomass from eq2, is needed. eq3 returns b_s, stem wood biomass of
  # live sapling-sized trees in tonnes/ha
  eq3 <- sapfac(eq2 = eq2, vol = oneCurve$MerchVolume, bTable5 = bTable5)
  #eq3[which(is.na(eq3))] <- 0
  # middle box flowchart3: total stem wood biomass (tonnes) /ha for all live trees

  totalStemWood <- eq1 + eq2[,1] + eq3
  totalStemWood[which(is.nan(totalStemWood))] <- NA
  # calculate the 4 proportions that should be returned: proportion for
  # stemwood, prop for bark, prop for branches, and prop for foliage.
  pVect <- biomProp(bTable6 = bTable6, bTable7 = bTable7, x = oneCurve$MerchVolume)
  # translating this into biomass values for the carbon pools
  totMerch <- eq1
  totTree <- totalStemWood / pVect[, 1]
  bark <- totTree * pVect[, 2]
  branch <- totTree * pVect[, 3]
  fol <- totTree * pVect[, 4]
  other <- branch + bark + eq2[, 1] + eq3
  biomCumulative <- as.matrix(cbind(totMerch = totMerch, fol = fol, other = other))
  return(biomCumulative)
}

#' Gross merchantable volume from stemwood biomass of merchantable trees
#'
#' Exact inverse of equation 1 of Boudewyn et al. (2007), [b_m()]: \eqn{vol = (b_m / a)^{1/b}},
#' using parameters \eqn{a} and \eqn{b} from Table 3.
#'
#' @inherit b_m references
#'
#' @param b_m `numeric` stemwood biomass of merchantable trees (\eqn{T/ha}).
#' @template bTable3
#'
#' @return `numeric` gross merchantable volume per hectare (\eqn{m^3/ha}), one per `b_m`; 0 where
#'   `b_m` is 0 or less, `NA` where `b_m` is `NA`. `bTable3` may have several rows (e.g. one per
#'   variety) only if they share one (`a`, `b`); otherwise an error names the rows.
#'
#' @export
b_mToM3 <- function(b_m, bTable3) {

  colExpect <- c("a", "b")
  if (!all(colExpect %in% names(bTable3))) stop(
    "bTable3 must have columns: ", paste(shQuote(colExpect), collapse = ", "))
  tb <- as.data.frame(bTable3)
  ab <- unique(tb[, colExpect, drop = FALSE])
  if (nrow(ab) != 1) {
    rowLabel <- if ("variety" %in% names(tb)) paste0("variety ", shQuote(tb$variety)) else
      paste0("row ", seq_len(nrow(tb)))
    stop("bTable3 must contain a single unique set of parameters (a, b); found ", nrow(ab),
         " in ", paste(rowLabel, collapse = ", "))
  }

  out <- numeric(length(b_m))
  out[is.na(b_m)] <- NA_real_
  pos <- !is.na(b_m) & b_m > 0
  out[pos] <- (b_m[pos] / ab$a) ^ (1 / ab$b)
  out
}

#' Merchantable stemwood biomass from total stemwood biomass
#'
#' Numerical inverse of equations 2 and 3 of Boudewyn et al. (2007) given total stemwood: for each
#' total stemwood biomass (merchantable, non-merchantable and sapling-sized trees,
#' \eqn{b_m + b_n + b_s}, the stemwood [m3ToAGB()] builds from equations 1 to 3 before applying the
#' stemwood proportions of equations 4 to 7), finds the stemwood biomass of merchantable trees
#' \eqn{b_m} (equation 1) that yields it. Use [b_mToM3()] to turn \eqn{b_m} into volume.
#'
#' @details
#' Total stemwood is not monotone in \eqn{b_m} everywhere: just above the value where the equation
#' 2 cap stops binding it can fall as \eqn{b_m} rises, and without the lower limit on the factors
#' it can do so at high \eqn{b_m}. One stem value then matches several \eqn{b_m}: `b_m` is the
#' smallest, `b_mMax` the largest, and `ambiguous` is set.
#'
#' Method: the forward curve (equations 1 to 3 with `params`) is evaluated on one grid, the same
#' for every value of `stem`, so each row's result does not depend on the other rows. The grid runs
#' from 0 to `maxB_m` (by 0.1 \eqn{T/ha} up to 1000, then in steps of 0.1% of \eqn{b_m}), and also
#' holds the \eqn{b_m} at which the cap or the lower limit of equation 2 or 3 starts or stops
#' binding (located by [stats::uniroot()]; the curve has a cusp there) and every local extremum
#' refined with [stats::optimize()]. Between neighbouring grid points the curve is monotone, so
#' every crossing of `stem` is bracketed; the smallest and the largest are located by bisection to
#' relative tolerance `tol` (absolute below 1 \eqn{T/ha}). A grid point where the curve equals
#' `stem` to within 1e-9 (relative), such as a cusp or a tangent local extremum, counts as a root.
#' Stem values above the largest total stemwood reached for \eqn{b_m} up to `maxB_m` give `NA`
#' with a warning, as in [AGBtoM3()]. With `factorLowerLimit = NULL` the curve can fall again at
#' high \eqn{b_m}, so `b_mMax` and `ambiguous` refer to the searched range, up to `maxB_m`.
#'
#' @inherit boudewynParamsM3 references
#'
#' @param stem `numeric` total stemwood biomass (\eqn{T/ha}).
#' @param params `list` of parameter rows from [boudewynParamsM3()]; only `table4` and `table5`
#'   are used.
#' @inheritParams m3ToAGB
#' @param tol `numeric` relative tolerance on \eqn{b_m} for the bisection.
#' @param maxB_m `numeric` largest \eqn{b_m} searched (\eqn{T/ha}).
#'
#' @return `data.table`, one row per `stem`, in input order, with columns `stem` (the input);
#'   `b_m` (smallest merchantable stemwood biomass, \eqn{T/ha}, whose total stemwood equals `stem`;
#'   0 where `stem` is 0 or less; `NA` where `stem` is `NA` or not reached); `b_mMax` (the largest
#'   such value; the two coincide only where the solution is unique, which is not every rising
#'   stretch, as another part of the curve can reach the same stem); `ambiguous` (`b_mMax` more than
#'   0.5 \eqn{T/ha} above `b_m`; `FALSE` where `stem` is 0 or less, `NA` where `stem` is `NA` or not reached).
#'
#' @export
#' @importFrom data.table data.table
#' @importFrom stats optimize
b_mFromStem <- function(stem, params, factorLowerLimit = 1, tol = 1e-8, maxB_m = 1e5) {

  stopifnot(is.numeric(tol), length(tol) == 1, tol > 0,
            is.numeric(maxB_m), length(maxB_m) == 1, is.finite(maxB_m), maxB_m > 0)
  .checkFactorLowerLimit(factorLowerLimit)
  fwd <- function(bm) .stemFromB_m(bm, params, factorLowerLimit)

  b_mMin <- b_mMax <- numeric(length(stem))
  b_mMin[is.na(stem)] <- b_mMax[is.na(stem)] <- NA_real_
  todo <- which(!is.na(stem) & stem > 0)

  if (length(todo) > 0) {
    gv <- .b_mFromStemGrid(fwd, params, factorLowerLimit, maxB_m)
    g <- gv$g; f <- gv$f; n <- length(g)

    target <- stem[todo]
    tooBig <- target > max(f) * (1 + 1e-9)
    if (any(tooBig)) warning(sum(tooBig), " stem value(s) exceed the largest total stemwood reached ",
                             "for b_m up to maxB_m (", maxB_m, " T/ha); b_m set to NA")

    # per target: grid points that equal it (within 1e-9) and grid intervals that cross it; the
    # smallest and largest root are then a grid point or the first/last crossing interval
    ok <- which(!tooBig)
    lo1 <- hi1 <- lo2 <- hi2 <- tt <- rep(NA_real_, length(ok))
    ex1 <- ex2 <- rep(NA_real_, length(ok))      # exact roots (grid points)
    for (j in seq_along(ok)) {
      t <- target[ok[j]]
      s <- f - t
      s[abs(s) <= 1e-9 * max(1, t)] <- 0
      z <- which(s == 0)
      cr <- which(s[-n] * s[-1] < 0)
      zFirst <- if (length(z)) z[1] else Inf
      zLast  <- if (length(z)) z[length(z)] else -Inf
      cFirst <- if (length(cr)) cr[1] else Inf
      cLast  <- if (length(cr)) cr[length(cr)] else -Inf
      tt[j] <- t
      if (zFirst <= cFirst) ex1[j] <- g[zFirst] else { lo1[j] <- g[cFirst]; hi1[j] <- g[cFirst + 1L] }
      if (zLast >= cLast + 1L) ex2[j] <- g[zLast] else { lo2[j] <- g[cLast]; hi2[j] <- g[cLast + 1L] }
    }

    # bisection on the sign of fwd(x) - t, which differs at the two ends of a crossing interval
    bisect <- function(lo, hi, t) {
      if (length(lo) == 0) return(numeric(0))
      sgnLo <- sign(fwd(lo) - t)
      for (iter in seq_len(200)) {
        if (all(hi - lo <= tol * pmax(1, hi))) break
        mid <- (lo + hi) / 2
        same <- sign(fwd(mid) - t) == sgnLo
        lo[same] <- mid[same]; hi[!same] <- mid[!same]
      }
      (lo + hi) / 2
    }
    r1 <- ex1; i1 <- is.na(ex1); r1[i1] <- bisect(lo1[i1], hi1[i1], tt[i1])
    r2 <- ex2; i2 <- is.na(ex2); r2[i2] <- bisect(lo2[i2], hi2[i2], tt[i2])
    b_mMin[todo[ok]] <- r1
    b_mMax[todo[ok]] <- pmax(r1, r2)
    b_mMin[todo[tooBig]] <- b_mMax[todo[tooBig]] <- NA_real_
  }

  data.table(stem = stem, b_m = b_mMin, b_mMax = b_mMax, ambiguous = b_mMax - b_mMin > 0.5)
}

# Total stemwood of equations 1 to 3 (b_m + b_n + b_s) for given b_m; the vol argument of
# nmfac() and sapfac() only feeds a range message, so b_m is passed (and messages suppressed).
.stemFromB_m <- function(bm, params, factorLowerLimit) {
  suppressMessages({
    eq2 <- nmfac(bm, bm, bTable4 = params$table4, lowerLimit = factorLowerLimit)
    eq3 <- sapfac(eq2, bm, bTable5 = params$table5, lowerLimit = factorLowerLimit)
  })
  unname(bm + eq2[, "b_n"] + eq3)
}

# b_m grid for b_mFromStem(): 0 to maxB_m (by 0.1 up to 1000, then by 0.1%), the b_m where a cap or
# lower limit of equation 2 or 3 starts or stops binding, and every other local extremum refined with
# optimize(), so that between neighbouring grid points the forward curve is monotone.
.b_mFromStemGrid <- function(fwd, params, factorLowerLimit, maxB_m) {
  g <- seq(0, min(1000, maxB_m), by = 0.1)
  if (maxB_m > 1000) g <- c(g, 1000 * 1.001^seq_len(ceiling(log(maxB_m / 1000) / log(1.001))))
  g <- sort(unique(c(pmin(g, maxB_m), maxB_m)))

  # factors before capping, as in nmfac() and sapfac()
  t4 <- params$table4; t5 <- params$table5
  raw2 <- function(bm) t4$k[1] + t4$a[1] * bm ^ t4$b[1]
  nm <- function(bm) {
    fac <- raw2(bm); fac[which(fac > t4$cap[1])] <- t4$cap[1]
    if (!is.null(factorLowerLimit)) fac[which(fac < factorLowerLimit)] <- factorLowerLimit
    fac * bm
  }
  raw3 <- function(bm) t5$k[1] + t5$a[1] * nm(bm) ^ t5$b[1]
  ind <- list(function(bm) raw2(bm) - t4$cap[1], function(bm) raw3(bm) - t5$cap[1])
  if (!is.null(factorLowerLimit)) ind <- c(ind, list(function(bm) raw2(bm) - factorLowerLimit,
                                                      function(bm) raw3(bm) - factorLowerLimit))
  brk <- numeric(0)
  for (h in ind) {
    hv <- h(g)
    k <- which(is.finite(hv[-length(hv)]) & is.finite(hv[-1]) & hv[-length(hv)] * hv[-1] < 0)
    for (i in k) brk <- c(brk, uniroot(h, g[c(i, i + 1L)], tol = 1e-13)$root)
  }
  g <- sort(unique(c(g, brk)))
  f <- fwd(g)

  d <- sign(diff(f))
  ext <- which(d[-1] != d[-length(d)] & d[-1] != 0 & d[-length(d)] != 0) + 1L
  ext <- ext[!g[ext] %in% brk]             # a breakpoint is itself the extremum (a cusp)
  if (length(ext) > 0) {
    xs <- vapply(ext, function(k) {
      optimize(fwd, interval = g[c(k - 1L, k + 1L)], maximum = d[k - 1L] > 0, tol = 1e-9)[[1]]
    }, numeric(1))
    g <- sort(unique(c(g, xs)))
    f <- fwd(g)
  }
  list(g = g, f = f)
}

# CBMutils 2.5.7.9002 (development)

* New `b_mToM3()`: exact inverse of equation 1 of Boudewyn et al. (2007) (`b_m()`), from stemwood
  biomass of merchantable trees to gross merchantable volume.
* New `b_mFromStem()`: inverse of equations 2 and 3 given total stemwood (`b_m + b_n + b_s`),
  by analysing the curve once (cap breakpoints, extrema) and bisecting each monotone piece;
  returns the smallest and largest merchantable stemwood biomass and flags ambiguous values.

#' Calculate Dormancy Matrix Based on the Thermal Time Model.
#'
#' @param Temp A 366 × n matrix of daily mean temperatures in degree C.
#' @param dd_a Asymptote for calculation of heat sum on the day of cambial release.
#' @param dd_b Chilling-deficit forcing increment.
#' @param dd_k Chill-day sum from DOY 305.
#' @param tfc Freezing point for degree-day and chill-day calculation.
#' @param eday The first day of dormancy (default: \code{231}).
#'
#' @return A numeric matrix (366 x number of years) of dormancy status.
#' @details
#' Dormancy is assumed to resume at DOY 231 and follows the empirical function:
#' \deqn{dd_{req} = dd_a + dd_b * exp(dd_k * cd)}
#' @keywords internal

rings3_calc_dormancy <- function(Temp, tfc, dd_a, dd_b, dd_k, eday = 231, syear) {
  n_years <- ncol(Temp)
  dorm_m <- matrix(TRUE, 366, n_years)
  
  for (cyear in 1:n_years) {
    cd = dd <- 0
    ndays <- if (lubridate::leap_year(cyear + syear - 1)) {366} else {365}
    temp_year <- Temp[1:ndays, cyear]
    for (kday in 1:ndays) {
      tC <- temp_year[kday]
      
      # Calculate chill-day sum (from DOY 306 and on, wrapping around to early year)
      if ((kday >= 306 || kday < 182) && tC <= tfc) {
        cd <- cd + 1
      }
      
      # Calculate degree-day sum (from DOY 32 to 182)
      if (kday > 32 && kday < 182) {
        dd <- dd + max(0, tC - tfc)
      }
      
      # Calculate dd required (Eq. 18)
      dd_req <- dd_a + dd_b * exp(dd_k * cd)
      
      # Determine dormancy status
      if (dd >= dd_req) {
        dorm_m[kday, cyear] <- FALSE  # released
      }
      
      if (kday >= eday) {
        dorm_m[kday, cyear] <- TRUE  # force dormancy
      }
    }
  }
  return(dorm_m)
}

#' Build Climate Input for VSM and RIGNS3 Model Calibration
#'
#' Prepares and validates daily climate input for model calibration and 
#' sensitivity testing, including leap-year checks.
#'
#' This function checks for \code{NA} values in \code{Temp} and \code{Prec} matrices.
#' It does not check other missing value flags (e.g., -999.99) that may exist in raw climate data.
#' Users are strongly encouraged to preprocess missing values before using this function.
#'
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. 
#'  The 366th row should be \code{NA} for non-leap years.
#'
#' @param Prec A numeric matrix (366 x number of years) of daily precipitation (mm). Optional.
#'  Required for VSM or RINGS3 coupled with VSM.
#'  Data for day 366 must be provided for leap years.
#'  The 366th row should be \code{NA} for non-leap years.
#'
#' @param phi Numeric. Latitude of the site (decimal degrees).
#' @param syear Numeric. Start year of simulation.
#' @param eyear Numeric. End year of simulation.
#' @param filter_Temp Logical. Whether additional filtering is applied to Temp (optional).
#' @param filter_type Character. Type of temperature filter as in \code{\link{temp_filter}}. 
#'  Must be one of \code{"V"} (lower low-pass half filter), 
#'  \code{"L"} (low-pass halffilter), 
#'  or \code{"A"} (seven-day moving average).
#'
#' @return A list of validated climate inputs.
#'
#' @examples
#' # Load the White Mountains daily climate data
#' data(wmclim)
#' 
#' # Without temperature filtering
#' wm_clim_input <- build_climate_input(Temp = wmclim$Temp, 
#'                                      Prec = wmclim$Prec, 
#'                                      phi = wmclim$phi, 
#'                                      syear = 1956, 
#'                                      eyear = 1977)
#' 
#' # With "V" filter
#' wm_filtered_clim_input <- build_climate_input(Temp = wmclim$Temp, 
#'                                               Prec = wmclim$Prec,
#'                                               phi = wmclim$phi, 
#'                                               syear = 1956, 
#'                                               eyear = 1977,
#'                                               filter_Temp = TRUE,
#'                                               filter_type = "V")
#'
#' @export

build_climate_input <- function(Temp, Prec = NULL, phi, syear, eyear, filter_Temp = FALSE, filter_type = NULL) {
  
  # Error checks
  if (ncol(Temp) != (eyear-syear+1)) {stop("Simulation period must match with climate length.")}
  if (!is.numeric(phi)) {stop("Latitude (phi) must be numeric.")}
  if (syear > eyear) {stop("The start year must not be later than the end year.")}

  # Checking missing values in climate data
  is_leap <- lubridate::leap_year(syear:eyear)
  
  # Replace any values on day 366 of normal years with NA
  Temp[366, !is_leap] <- NA
  
  check_leap_Temp <- sum(!is.na(Temp[366, !is_leap]))
  check_normal_Temp <- sum(is.na(Temp[-366,]))
  
  if (check_leap_Temp > 0 || check_normal_Temp > 0) {stop("Missing data in Temp must be filled.")}
  
  if(!is.null(Prec)){
    if (nrow(Temp) != 366 || nrow(Prec) != 366) {stop("Temp and Prec must have 366 rows (days).")}
    if (ncol(Temp) != ncol(Prec)) {stop("Temp and Prec must have same length.")}
    
    # Replace any values on day 366 of normal years with NA
    Prec[366, !is_leap] <- NA
    
    check_leap_Prec <- sum(!is.na(Prec[366, !is_leap]))
    check_normal_Prec <- sum(is.na(Prec[-366,]))
    if (check_leap_Prec > 0 || check_normal_Prec > 0) {stop("Missing data in Prec must be filled.")}
  }
  
  # Filter temperature
  if(filter_Temp) {
    if(is.null(filter_type)){
      stop("Filter type must be defined, use one of 'V', 'L' and 'A'.")
    }else{
      Temp <- temp_filter(Temp, type = filter_type)
    }
  }
  
  if (!is.null(Prec)) {
    out <- list(
      Temp = Temp,
      Prec = Prec,
      phi = phi,
      syear = syear,
      eyear = eyear
    )
  } else {
    out <- list(
      Temp = Temp,
      phi = phi,
      syear = syear,
      eyear = eyear
    )
  }
  class(out) <- "clim_input"
  return(out)
}

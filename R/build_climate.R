#' Build Climate Input for VSM Calibration
#'
#' Prepare and validate daily climate input for the VSM model, including leap year checks.
#' 
#' This function only checks for \code{NA} in \code{Temp} and \code{Prec} matrices.
#'  It does not check other missing value flags, such as (-999.99) that may exist in daily climate data. 
#'  Users are strongly encouraged to screen and preprocess such missing value flags before using this function.
#'   
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. The 366th row should be \code{NA} for non-leap years.
#' @param Prec A numeric matrix (366 x number of years) of daily precipitation (mm). Optional.
#'  Prec matrix is only needed for VSM simulation.
#'  Data for day 366 must be provided for leap years. The 366th row should be \code{NA} for non-leap years.
#' @param phi Numeric. Latitude of the tree location (decimal degrees).
#' @param syear Numeric. Start year of simulation.
#' @param eyear Numeric. End year of simulation.
#' @param filter_Temp Logical. Whether or not additional filtering is applied to Temp (Optional).
#' @param filter_type Character. The type of filter. Choose one of \code{"V"}, \code{"L"}, or \code{"A"}.
#'
#' @return A list of validated climate inputs.
#' @examples
#' # Without temperature filtering
#' # input_climate <- build_climate_input(Temp = Temp, Prec = Prec, phi = phi, 
#'     syear = syear, eyear = eyear, filter_Temp = FALSE)
#' 
#' # With "V" filter for VSM
#' # input_climate <- build_climate_input(Temp = Temp, Prec = Prec, phi = phi, 
#'     syear = syear, eyear = eyear, filter_Temp = TRUE, filter_type = "V)
#'
#' # Without temperature filtering for RINGS3
#' #input_climate <- build_climate_input(Temp = Temp, phi = phi, 
#'     syear = syear, eyear = eyear, filter_Temp = FALSE)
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

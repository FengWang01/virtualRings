#' Fill Missing Values in Daily Climate Data
#'
#' Identifies missing and outlier values in daily climate data and fills
#' resulting gaps using the specified interpolation method. 
#' Translated from the MATLAB code by Anchukaitis et al. (2020).
#'
#' @param clim A numeric matrix (366 x number of years) of daily climate 
#'  (temperature or precipitation).
#'  Data for day 366 must be provided for leap years. 
#'  The 366th row should be \code{NA} for non-leap years.
#'
#' @param outlier_bnd Numeric vector of length two specifying the lower and
#'  upper bounds for identifying outliers.
#' @param missing_flag Value used to represent missing data.
#' Can be numeric or character (default: \code{-999.99}).
#'
#' @param syear Integer. Start year of climate data.
#' @param eyear Integer. End year of climate data.
#'
#' @param method Character. Gap-filling method.
#' Choose one of \code{"approx"} (linear interpolation),
#' \code{"spline"} (spline interpolation), or
#' \code{"zero"} (replace missing values with zero).
#'
#' @return A numeric matrix (366 x number of years) of gap-filled daily climate.
#'
#' @examples
#' # Load the White Mountains daily climate data
#' data(wmclim)
#' 
#' # Manually create missing data gaps in the first year
#' set.seed(123)
#' temp <- wmclim$Temp
#' temp[sample(seq_len(nrow(temp)), 20), 1] <- NA
#' 
#' # Fill gaps using linear interpolation
#' filled_temp <- clim_fillmiss(clim = temp,
#'                              outlier_bnd = c(-40, 60),
#'                              missing_flag = NA,
#'                              syear = 1956,
#'                              eyear = 1977,
#'                              method = "approx")
#'                                 
#' plot(1:366, filled_temp[, 1], type = "l", col = "red", xlab = "Day of Year",
#'      ylab = "Temperature (ºC)")
#' lines(1:366, temp[, 1])
#' legend("topright", legend = c("Filled", "Original"), col = c("red", "black"), lty = 1,
#'        lwd = c(2, 1), bty = "n")
#'
#' @references 
#' \insertRef{anchukaitis2020}{virtualRings}    
#' 
#' @export

clim_fillmiss <- function(clim, outlier_bnd, missing_flag=-999.90, syear, eyear, method = "approx") {
  
  # Error checks
  if (nrow(clim) != 366) {stop("Climate matrix must be 366 rows x number of years.")}
  if (is.null(outlier_bnd)) {stop("Outliers boundary of climate must be defined.")}  
  if (is.null(syear) |is.null(eyear)) {stop("Start and end years of climate data must be defined.")}  
  if (ncol(clim) != (eyear-syear+1)) {stop("Simulation period must match with climate length.")}
  
  # Search for missing or clearly bizarrely incorrect numbers
  clim[clim == missing_flag | clim < outlier_bnd[1] | clim > outlier_bnd[2]] <- NA
  
  # Percent of missing (permit one NA value for each normal year) 
  missnormal <- sum(!leap_year(syear:eyear))
  misspct = round((sum(is.na(clim))-missnormal)/(length(clim)-missnormal), digits = 2)
  if (misspct > 0) {
    print(paste0('Caution: more than ', misspct, '% climate data is missing.'))
  }

  # Now, deal with missing values, looping over each year (in each column)
  for (iyear in syear:eyear) {
    jyear <- iyear - syear + 1
    if (lubridate::leap_year(iyear)) {
      ndays = 366
    } else {
      ndays = 365}
    
    t = c(1:ndays)
    
    # Guarantee there is data on January 1st and December 31st
    if (is.na(clim[1,jyear])) {
      if (!is.na(clim[2,jyear])) {
        clim[1,jyear] <- clim[2,jyear]
      } else if (is.na(clim[1,jyear]) && !is.na(clim[ndays,jyear-1])) {
        clim[1,jyear] <- clim[ndays,jyear-1] # Or try to use December 31st from previous year
      } else { # Or if all else fails, use the long-term daily mean for that day
        clim[1,jyear] <- mean(clim[1,], na.rm = T)
      }
    }
    
    if (is.na(clim[ndays,jyear])) {
      if (!is.na(clim[ndays-1,jyear])) {
        clim[ndays,jyear] <- clim[ndays-1,jyear]
      } else if (jyear != length(syear:eyear) && is.na(clim[ndays,jyear]) && !is.na(clim[1,jyear+1])) {
        clim[ndays,jyear] <- clim[1,jyear+1] # Or use January 1 from next year for endpoint
      } else { # Or if all else fails, use long-term daily mean for that day
        clim[1,jyear] <- mean(clim[365,], na.rm = T)
      }
    }
    
    # Interpolate missing values now, no extrapolation (because we have endpoints)
    if (method == 'approx') { # This is equivalent to Anchukaitis et al., 2020
      clim[1:ndays, jyear] <- zoo::na.approx(clim[1:ndays, jyear], x = t)
    }
    if(method == 'spline'){
      clim[1:ndays, jyear] <- zoo::na.spline(clim[1:ndays, jyear], x = t)
    }
    if(method == 'zero'){# fill NA with zero
      clim[1:ndays, jyear][is.na(clim[1:ndays, jyear])] <- 0
    } 
  }
  return(clim)
}

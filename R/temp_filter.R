#' Pre-filter Daily Temperature
#' 
#' Pre-filters daily temperature as implemented in the FORTRAN version of the
#' Vaganov-Shashkin Model. Translated from the MATLAB code by Anchukaitis et al. (2020).
#' 
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. 
#'  The 366th row should be \code{NA} for non-leap years.
#' @param type Character. Type of temperature filter. Must be one of
#'   \code{"V"} (lower low-pass half filter), \code{"L"} (low-pass half
#'   filter), or \code{"A"} (seven-day moving average).
#'
#' @return A numeric matrix (366 x number of years) of pre-filtered daily temperature (°C).
#' 
#' @examples
#' # Load the White Mountains daily climate data
#' data(wmclim)
#' 
#' # Apply the "V" temperature filter
#' filtered_temp <- temp_filter(wmclim$Temp, type = "V")
#' plot(1:366, filtered_temp[, 1], type = "l", col = "red", ylim = c(-20,15),
#'      xlab = "Day of Year", ylab = "Temperature (ºC)")
#' lines(1:366, wmclim$Temp[, 1])
#' legend("topright", legend = c("Filtered", "Original"), col = c("red", "black"), lty = 1,
#'        lwd = c(2, 1), bty = "n")
#'        
#' @references 
#' \insertRef{anchukaitis2020}{virtualRings}    
#'   
#' @export

temp_filter <- function(Temp, type) {
  # Error catching
  if(!type %in% c("V", "L", "A")){
    stop("Type must be 'V', 'L' or 'A'.")
  }
  
  filb <- switch(type,
                "V" = c(0.1538, 0.1502, 0.1429, 0.1319, 0.1172, 0.0989, 0.0769, 0.0549, 0.0363, 0.0220, 0.0110, 0.0037), # 'V' filter
                "L" = c(0.3680, 0.3153, 0.1971, 0.0876, 0.0263, 0.0049, 0.0005),                                       # 'L' filter
                "A" = rep(0.1429, 7),                                                                                  # 'A' filter (7-day moving average)
                stop("Unknown filter type") # Error handling if 'type' is invalid
  )
  
  filter_length <- length(filb)
  filbar <- colMeans(Temp[1:(filter_length + 1), ], na.rm = TRUE) # Handle missing values (if any)
  
  T0 <- rbind(matrix(rep(filbar, each = filter_length), nrow = filter_length), Temp)
  
  # Apply the filter
  fila <- 1
  Tfil <- stats::filter(x = T0, filt = filb, method = "convolution", sides = fila)

  # Remove the padding
  Tfil <- Tfil[(filter_length + 1):nrow(T0), ]
  
  return(Tfil)
}

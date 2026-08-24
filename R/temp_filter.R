#' Pre-filter Daily Temperature.
#' 
#' Pre-filter daily temperature as is in the FORTRAN version of the Vaganov-Shashkin Model.
#' Translated from the Matlab code of Anchukaitis et al., 2020. https://doi.org/10.1016/j.dendro.2020.125677.
#' 
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. The 366th row should be \code{NA} for non-leap years.
#' @param type Character. Type of filters to be passed (default: \code{"V"}). 
#'  Choose one of \code{"V"}, \code{"L"}, or \code{"A"}.
#'
#' @return A numeric matrix (366 x number of years) of pre-filtered daily temperature (°C).
#' @examples
#' # filtered_Temp <- vsm_temp_filter(wmclim$Temp, type = "V")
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

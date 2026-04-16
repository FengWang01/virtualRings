#' Calculate Dormancy Matrix
#' 
#' Calculate dormancy matrix from the output of the VSM model.
#' 
#' @param x A list of the output for a single VSM run.
#' @param use Character indicating whether \code{"sday"} (default) or \code{"fday"} is used as the start of cambial activity.
#'  \code{"sday"} for the VSM simulated start day of cambial growth and \code{"fday"} for thermal controlled start day.
#' 
#' @return A logical matrix (366 x number of years) of cambial dormancy.
#' 
#' @examples
#' 
#' # vsm_out <- vsmR(Temp, Prec, phi, syear, eyear, parameters)
#' # dormancy <- vsm_calc_dormancy(vsm_out)

vsm_calc_dormancy <- function(x, use = "sday"){
  # Error checks
  if (inherits(x) != "vsm_out") {
    stop("Input x must be a 'vsm_out' object.")
  }
  
  if (!use %in% c("sday", "fday")) {
    stop("'use' must be either 'sday' or 'fday'.")
  }
  # Initialize a cambial dormancy matrix
  dormancy_matrix <- matrix(TRUE, ncol = (x$endYear-x$startYear + 1), nrow = 366)
  
  for (i in 1:ncol(dormancy_matrix)) {
    if (use == "sday") {
      sday <- floor(x$startDay[i])
    } else {
      sday <- floor(x$fday[i])
    }
    
    eday <- floor(x$endDay[i])
    
    dormancy_matrix[sday:eday, i] <- FALSE
  }
  
  return(dormancy_matrix)
}

#' Calculate dormancy matrix from VSM output.
#' 
#' Calculates a logical dormancy matrix from the output of a single VSM run.
#' 
#' @param x A list containing the output of a single VSM run.
#' @param use Character. Start-day definition for cambial activity. Must be
#'   either \code{"sday"} (default), the VSM-simulated start day of cambial
#'   growth, or \code{"fday"}, the temperature-controlled start day.
#'   
#' @return A logical matrix (366 x number of years) indicating cambial dormancy.
#' 
#' @examples
#' # Load calibrated VSM output for the Tornestrask site
#' data(tornvsm)
#' 
#' # Calculate cambial dormancy using the temperature-controlled start day
#' vsm_dormancy <- vsm_calc_dormancy(tornvsm, use = "fday")
#' 
#' matplot(vsm_dormancy, type = "l", col = "gray", lty = "solid", 
#'         xlab = "Day of Year", ylab = "Cambial dormancy")
#' 
#' @export

vsm_calc_dormancy <- function(x, use = "sday"){
  # Error checks
  if (!inherits(x, "vsm_out")) {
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

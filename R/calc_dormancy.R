#' Calculate Dormancy Matrix
#' 
#' Calculate dormancy matrix from the output of the VSM model.
#' 
#' @param x A list of the output for a single VSM run.
#' 
#' @return A logical matrix (366 x number of years) of cambial dormancy.
#' 
#' @examples
#' 
#' # vsm_out <- vsmR(Temp, Prec, phi, syear, eyear, parameters)
#' # dormancy <- vsm_calc_dormancy(vsm_out)

vsm_calc_dormancy <- function(x){
  # Error checks
  if(class(x) != "vsm_out"){
    stop("Input x must be a 'vsm_out' object.")
  }
  
  # Initialize a cambial dormancy matrix
  dormancy_matrix <- matrix(TRUE, ncol = (x$endYear-x$startYear + 1), nrow = 366)
  
  for (i in 1:ncol(dormancy_matrix)) {
    sday <- floor(x$startDay[i])
    eday <- floor(x$endDay[i])
    
    dormancy_matrix[sday:eday, i] <- FALSE
  }
  
  return(dormancy_matrix)
}

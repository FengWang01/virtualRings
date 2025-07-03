#' Calculate Growth Rates Based on the Piece-wise Linear Function (Internal)
#' 
#' Internal helper function to calculate GrT(t) and GrW(t) for use in the VSM and RINGS3 models.
#' See inset of Figure 1 in Anchukaitis et al., 2020 for details.
#' 
#' @param x Numeric. A single value of daily temperature or soil moisture.
#' @param para Numeric vector. A vector consisting four threshold values.
#'  
#' @return A single numeric value of growth rate (between 0 and 1).
#' @keywords internal

piece_wise_growth_rate <- function(x, para) {
  if(is.na(x)){
    gr <- NA
  }else{
    if(x < para[1]){
      # If temp/soil moisture  is smaller than Tmin, relative growth rate is zero
      gr <- 0
    }else if((x >= para[1]) && (x <= para[2])){
      # If temp/soil moisture is between min and optimal lower, relative growth rate is the ratio
      gr <- (x - para[1])/(para[2] - para[1])
    }else if((x >= para[2]) && (x <= para[3])){
      # If temp/soil moisture is between optimal lower and optimal upper, relative growth rate is 1
      gr <- 1
    }else if((x >= para[3]) && (x <= para[4])){
      gr <- (para[4] - x)/(para[4] - para[3])
    }else{
      gr <- 0
    }
  }
}

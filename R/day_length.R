#' Calculate Day Length (Internal)
#' 
#' Internal helper function to calculate day length for use in the VSM and RINGS3 models.
#' 
#' @param phi Numeric. Latitude of the tree location (decimal degrees).
#' @param method Character. Either \code{"vsm"} or \code{"rings3"} (default: \code{"vsm"}).
#'  \code{"vsm"} for normalized day length and \code{"rings3"} for day length in hours.
#'  
#' @return A 2-column matrix containing day length for normal and leap years.
#' 
#' @keywords internal

day_length <- function(phi, method = 'rings3'){ 
  
  # Erorr catching
  if(!method %in% c("vsm", "rings3")) {
    stop("method must be either 'vsm or 'rings3'. ")
  }
  
  # Convert latitude to radians
  latr <- (pi / 180) * phi  
  
  # Initialize matrices (dataframe) for normalized day length and other variables
  ndl = dtsi = hdl = y = sd = ha <- matrix(NA, nrow = 366, ncol = 2)
  wcolumn <- 0
  
  for (t in 365:366) {  # Iterate for normal (365) and leap years (366)
    #t=365
    wcolumn <- wcolumn + 1
    #lt[wcolumn] <- length(1:t) # This is not needed in R
    
    ### NOTE: There is a small difference in calculation 
    if(method == "vsm"){
      # Solar declination
      sd[1:t, wcolumn] <- asin(sin(pi * 23.5 / 180) * sin(pi * (((1:t) - 80) / 180)))
      # Calculate y based on latitude and declination
      y[1:t, wcolumn] <- -tan(rep(latr, t)) * tan(sd[1:t, wcolumn])
    }else if(method == "rings3"){
      # Equations based on Friend et al., 2022 https://doi.org/10.1038/s41467-022-35451-7
      # Solar declination
      sd[1:t, wcolumn] <- (pi / 180) * 23.45 * sin(((pi / 180) * 360 / 365.25) * ((1:t) - 80))
      
      # Calculate y based on latitude and declination
      # This is from http://www.jgiesen.de/astro/suncalc/calculations.htm
      y[1:t, wcolumn] <- cos((pi / 180) * 90.833) / (cos(latr) * cos(sd[1:t, wcolumn])) -
        tan(latr) * tan(sd[1:t, wcolumn])
    }
   
    y[y[!is.na(y[, wcolumn]), wcolumn] >= 1, wcolumn] <- 1 # NA in Row 366 may lead to errors
    y[y[!is.na(y[, wcolumn]), wcolumn] <= -1, wcolumn] <- -1 # NA in Row 366 may lead to errors
    
    # ha is named hdl in the original version of Anchukaitis et al., 2020
    ha[1:t, wcolumn] <- acos(y[1:t, wcolumn])
    
    if(method == "vsm"){
      # dtsi: Daily total solar insolation = ha*sin(latr)*sin(sd) + cos(latr)*cos(sd)*sin(ha)
      # Note: Solar constant of 1361 W/m2 is not used here, because we calcualte normalized day length
      dtsi[1:t, wcolumn] <- (ha[1:t, wcolumn] * sin(latr) * sin(sd[1:t, wcolumn])) +
        (cos(latr) * cos(sd[1:t, wcolumn]) * sin(ha[1:t, wcolumn]))
      
      # ndl: Normalized day length
      # Note that this way to calculate normalized day length also accounts for insolation!
      # Normalization based on day length in hours is not the same!
      ndl[1:t, wcolumn] <- dtsi[1:t, wcolumn] / max(dtsi[1:t, wcolumn], na.rm = TRUE)
    }else if (method == "rings3"){
      # hdl: day length in hours
      hdl[1:t, wcolumn] <- 2 * (ha[1:t, wcolumn] / (pi / 180)) / 15
    }
  }
  # Return result
  if(method == "vsm") {
    return(ndl)
  } else if(method == "rings3"){
    return(hdl)
  }
}
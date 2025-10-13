#' Reorder Parameters for VSM Model (Internal).
#' 
#' Reorder Tf1-Tf4, and Wf1-Wf4 parameters to ensure that Tf(Wf)1 represents the smallest and Tf(Wf)4 the largest value.
#' 
#' @param parameter_list A list of parameters to be used for the VSM.
#' 
#' @return A list of re-ordered parameters.
#' @keywords internal

reorder_para_vsm <- function(parameter_list){
  Tfs <- unlist(parameter_list[c("Tf1", "Tf2", "Tf3", "Tf4")])
  Wfs <- unlist(parameter_list[c("Wf1", "Wf2", "Wf3", "Wf4")])
  
  Tfs_order <- Tfs[order(Tfs, decreasing = F)]
  Wfs_order <- Wfs[order(Wfs, decreasing = F)]
  
  parameter_list["Tf1"] <- as.numeric(Tfs_order[1])
  parameter_list["Tf2"] <- as.numeric(Tfs_order[2])
  parameter_list["Tf3"] <- as.numeric(Tfs_order[3])
  parameter_list["Tf4"] <- as.numeric(Tfs_order[4])
  
  parameter_list["Wf1"] <- as.numeric(Wfs_order[1])
  parameter_list["Wf2"] <- as.numeric(Wfs_order[2])
  parameter_list["Wf3"] <- as.numeric(Wfs_order[3])
  parameter_list["Wf4"] <- as.numeric(Wfs_order[4])
  
  return(parameter_list)
}

#' Linear Scaling of Parameters for CMA-ES Calibration.
#' 
#' @param x Numeric vector. A vector of parameters to be scaled.
#' @param min Numeric vector. A vector of lower bounds on the parameters to be scaled.
#' @param max Numeric vector. A vector of upper bounds on the parameters to be scaled.
#' @param scale_factor Numeric. Scale factor (default: \code{10}).
#' 
#' @return A vector of scaled parameters.
#'  
#' @keywords internal

linearscaling <- function(x, min, max, scale_factor = 10){
  (x - min) / (max - min) * scale_factor
}

#' Inverse Scaling of Parameters for CMA-ES Calibration.
#' 
#' @param x Numeric vector. A vector of scaled parameters.
#' @param min Numeric vector. A vector of lower bounds on the parameters to be scaled.
#' @param max Numeric vector. A vector of upper bounds on the parameters to be scaled.
#' @param scale_factor Numeric. Scale factor (default: \code{10}).
#' 
#' @return A vector of inverse-scaled parameters.
#' @keywords internal

inv_linearscaling <- function(x, min, max, scale_factor = 10){
  x * (max - min) / scale_factor + min
}

#' Reinsert Parameters to be Calibrated into the List.
#' @param cali_par Numeric. A vector of parameters to be calibrated.
#' @param cali_names Character. A vector of parameter names to be calibrated.
#' @param full_par_list A list of parameters (equivalent to one member of the list returned from \code{build_parameter()}).
#' 
#' @return A list of parameters with new calibration parameters inserted.
#' @keywords internal

insert_cali_par <- function(cali_par,
                            cali_names,
                            full_par_list
){
  full_par_list[cali_names] <- as.list(cali_par)
  return(full_par_list)
}

#' Calculate kge metrics (a simple version) using the method adapted from the HydroGOF R package
#' @param sim Numeric vector. A vector of simulated time series.
#' @param obs Numeric vector. A vector of observed time series.
simple_KGE <- function(sim, obs, s=c(1,1,1), na.rm=TRUE) { 
  
  # If the user provided a value for 's'
  if (!identical(s, c(1,1,1)) )  {
    if ( length(s) != 3 ) stop("Invalid argument: lenght(s) must be equal to 3 !")
    if ( sum(s) != 1 )    stop("Invalid argument: sum(s) must be equal to 1.0 !")
  } # IF end
  
  if ( is.na(match(class(sim), c("integer", "numeric", "ts", "zoo"))) |
       is.na(match(class(obs), c("integer", "numeric", "ts", "zoo")))
  ) stop("Invalid argument type: 'sim' & 'obs' have to be of class: c('integer', 'numeric', 'ts', 'zoo')")      
  
  valindex <- function(sim, obs, ...) {  
    
    if ( length(obs) != length(sim) ) {
      stop( "Invalid argument: 'length(sim) != length(obs)' !! (", length(sim), "!=", length(obs), ") !!" )
    } else { 
      index <- which(!is.na(sim) & !is.na(obs))
      if (length(index)==0) warning("'sim' and 'obs' are empty or they do not have any common pair of elements with data !!")
      return( index  )
    } # ELSE end
  }
  
  vi <- valindex(sim, obs)
  
  if (length(vi) > 0) {
    
    obs <- as.numeric(obs[vi])
    sim <- as.numeric(sim[vi])
    
    # Mean values
    mean.sim <- mean(sim, na.rm=na.rm)
    mean.obs <- mean(obs, na.rm=na.rm)
    
    # Standard deviations
    sigma.sim <- sd(sim, na.rm=na.rm)
    sigma.obs <- sd(obs, na.rm=na.rm)
    
    # Pearson product-moment correlation coefficient
    r <- cor(sim, obs, method="pearson", use="pairwise.complete.obs")
    
    # Alpha is a measure of relative variability between simulated and observed values (See Ref1)
    Alpha <- sigma.sim / sigma.obs
    
    # Beta is the ratio between the mean of the simulated values to the mean of observations
    # Beta <- mean.sim / mean.obs
    
    # Beta.2021 is the bias term proposed by Tang et al. (2021) to avoid the 
    # anomalously negative KE or KGE' values when the mean value is close to zero 
    Beta.2021 <- (mean.sim - mean.obs) / sigma.obs
    
    # CV.sim is the coefficient of variation of the simulated values [dimensionless]
    # CV.obs is the coefficient of variation of the observations [dimensionless]
    CV.sim <- sigma.sim / mean.sim
    CV.obs <- sigma.obs / mean.obs
    
    # Gamma is the variability ratio, which is used instead of Alpha (See Ref2)
    Gamma <- CV.sim / CV.obs
    
    # Variability ratio depending on Tang 2021 method
    br     <- Beta.2021
    br.stg <- "Beta.2021"
    vr     <- Alpha
    vr.stg <- "Alpha"
    
    # KGE Computation
    KGE <- 1 - sqrt( (s[1]*(r-1))^2 + (s[2]*(vr-1))^2 + (s[3]*(Beta.2021))^2 )
    
  } else {
    r    <- NA
    Beta <- NA
    vr   <- NA
    br   <- NA
    br.stg <- "Beta.2021"
    vr.stg <- "Alpha" 
    KGE <- NA
    warning("There are no pairs of 'sim' and 'obs' without missing values !")
  } # ELSE end

  return(KGE)
  
} # 'KGE.default' end


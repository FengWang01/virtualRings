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

#' Kling-Gupta Efficiency (simple implementation)
#'
#' Computes a simplified KGE between simulated and observed time series.
#'
#' @param sim Numeric vector of simulated values.
#' @param obs Numeric vector of observed values.
#' @param w Numeric vector of length 3. Weights for
#' correlation, variability, and bias terms (default = c(1,1,1)).
#' @param na.rm Logical. Remove NA pairs before calculation.
#'
#' @return Numeric value of KGE.
simple_KGE <- function(sim, obs, w = c(1, 1, 1), na.rm = TRUE) {
  
  ## -------------------------
  ## INPUT CHECKS
  ## -------------------------
  if (!is.numeric(sim) || !is.numeric(obs)) {
    stop("'sim' and 'obs' must be numeric vectors.")
  }
  
  if (length(sim) != length(obs)) {
    stop("'sim' and 'obs' must have the same length.")
  }
  
  #if (!is.numeric(w) || length(w) != 3) {
  #  stop("'w' must be a numeric vector of length 3.")
  #}
  
  #if (sum(w) != 1) { 
  #  stop("Weights 'w' must sum to 1.")
  #}
  
  # If the user provided a value for 's'
  if (!identical(w, c(1,1,1)) )  {
    if (!is.numeric(w) ||  length(w) != 3 ) stop("Invalid argument: length(w) must be equal to 3 !")
    if ( sum(w) != 1 )    stop("Invalid argument: sum(w) must be equal to 1.0 !")
  } # IF end
  
  ## -------------------------
  ## REMOVE NA PAIRS
  ## -------------------------
  ok <- which(!is.na(sim) & !is.na(obs))
  
  if (length(ok) == 0) {
    warning("No valid (non-NA) pairs available.")
    kge <- NA_real_
  } else {
    sim <- sim[ok]
    obs <- obs[ok]
    
    ## -------------------------
    ## BASIC STATISTICS
    ## -------------------------
    mean_sim <- mean(sim)
    mean_obs <- mean(obs)
    
    sd_sim <- stats::sd(sim)
    sd_obs <- stats::sd(obs)
    
    ## edge case protection
    if (sd_sim == 0) {
      warning("Zero variance detected; KGE not defined.")
      return(NA_real_)
    }
    
    ## correlation
    r <- stats::cor(sim, obs, use = "complete.obs")
    
    ## variability ratio
    alpha <- sd_sim / sd_obs
    
    ## bias term (Tang-style scaled bias)
    beta <- (mean_sim - mean_obs) / sd_obs
    
    ## -------------------------
    ## KGE
    ## -------------------------
    kge <- 1 - sqrt(
      (w[1] * (r - 1))^2 +
        (w[2] * (alpha - 1))^2 +
        (w[3] * beta)^2
    )
  }
  
  return(kge)
}

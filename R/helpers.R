#' Reorder Parameters for VSM Model (Internal)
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

#' Convert a Sampled Fraction to Initial Soil Moisture for VSM (Internal)
#'
#' When \code{Wo} is calibrated or tested, it is sampled as a fraction (0-1) of
#' the range between the wilting point (\code{Wmin}) and field capacity
#' (\code{Wmax}), so that the initial soil moisture always lies within this range.
#' This function converts that fraction to the initial soil moisture (v/v).
#'
#' @param parameter_list A list of parameters to be used for the VSM, in which
#'  \code{Wo} is a fraction (0-1).
#'
#' @return The list with \code{Wo} as initial soil moisture (v/v).
#' @keywords internal

wo_from_fraction <- function(parameter_list){
  parameter_list[["Wo"]] <- parameter_list[["Wmin"]] +
    parameter_list[["Wo"]] * (parameter_list[["Wmax"]] - parameter_list[["Wmin"]])
  return(parameter_list)
}

#' Linear Scaling of Parameters for CMA-ES Calibration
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

#' Inverse Scaling of Parameters for CMA-ES Calibration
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

#' Reinsert Parameters to be Calibrated into the List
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

#' Elementary Effects of Morris Screening
#'
#' Computes elementary effects from consecutive parameter sets within each
#' Morris trajectory. Steps involving a failed simulation, or in which more or
#' fewer than one parameter changes, are skipped.
#'
#' @param parameters A \code{"morris_par_input"} object returned by
#'   \code{\link{build_parameter}}.
#' @param stat_df A data frame with a \code{traj} column and one column per
#'   output statistic, with one row per simulation in the order of
#'   \code{parameters}.
#' @return A data frame of elementary effects with columns \code{traj},
#'   \code{param}, and one column per output statistic, or \code{NULL} if no
#'   effect can be computed.
#' @keywords internal
#' @noRd
morris_ee <- function(parameters, stat_df) {
  lower_bnd <- attr(parameters, "lower_bnd")
  upper_bnd <- attr(parameters, "upper_bnd")
  free <- names(lower_bnd)
  stats <- setdiff(names(stat_df), "traj")
  # For VSM, a sampled Wo is a fraction of the range Wmin-Wmax; use that fraction
  # rather than the converted initial soil moisture, which also changes with Wmin and Wmax
  wo_frac <- attr(parameters, "wo_frac")
  n_prev <- c(0, cumsum(lengths(parameters)))
  par_value <- function(t, i) {
    x <- unlist(parameters[[t]][[i]][free])
    if (!is.null(wo_frac)) x["Wo"] <- wo_frac[n_prev[t] + i]
    x
  }

  do.call(rbind, lapply(seq_along(parameters), function(t) {
    sets <- parameters[[t]]
    y <- stat_df[stat_df$traj == t, stats, drop = FALSE]
    do.call(rbind, lapply(seq_len(length(sets) - 1), function(i) {
      # Change of each parameter as a fraction of its range
      d <- linearscaling(par_value(t, i + 1), lower_bnd, upper_bnd, scale_factor = 1) -
        linearscaling(par_value(t, i), lower_bnd, upper_bnd, scale_factor = 1)
      j <- which(d != 0)
      if (length(j) != 1) return(NULL)
      ee <- (unlist(y[i + 1, , drop = FALSE]) - unlist(y[i, , drop = FALSE])) / d[j]
      data.frame(traj = t, param = free[j], as.list(ee))
    }))
  }))
}

#' Summary Statistics of Morris Screening
#'
#' @param ee A data frame returned by \code{morris_ee}.
#' @param free Character vector of parameter names, in the order to report.
#' @param n_boot Integer. Number of bootstrap resamples for the confidence
#'   interval of \code{mu_star} (default: 1000).
#' @return A data frame with the number of valid elementary effects
#'   (\code{n_ee}), their mean (\code{mu}), mean absolute value
#'   (\code{mu_star}) with its bootstrap interval (20th to 80th percentiles;
#'   \code{mu_star_lo}, \code{mu_star_hi}), and standard deviation
#'   (\code{sigma}) for each parameter and output statistic.
#' @keywords internal
#' @noRd
morris_summary <- function(ee, free, n_boot = 1000) {
  stats <- setdiff(names(ee), c("traj", "param"))
  do.call(rbind, lapply(stats, function(s) {
    do.call(rbind, lapply(free, function(p) {
      e <- ee[[s]][ee$param == p]
      e <- e[!is.na(e)]
      # Bootstrap interval (20th to 80th percentiles) of mu_star
      if (length(e) > 1) {
        ci <- stats::quantile(replicate(n_boot, mean(abs(sample(e, replace = TRUE)))),
                              c(0.2, 0.8), names = FALSE)
      } else {
        ci <- c(NA, NA)
      }
      data.frame(param = p, stat = s, n_ee = length(e),
                 mu = if (length(e) > 0) mean(e) else NA,
                 mu_star = if (length(e) > 0) mean(abs(e)) else NA,
                 mu_star_lo = ci[1], mu_star_hi = ci[2],
                 sigma = if (length(e) > 1) stats::sd(e) else NA)
    }))
  }))
}
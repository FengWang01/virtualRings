#' Compare Simulated and Observed Tree-Ring Data
#'
#' Computes statistical metrics (Pearson's r, RMSE, and KGE)
#' between simulated and observed tree-ring chronologies.
#'
#' @description
#' This function evaluates agreement between simulated and observed
#' tree-ring data using standard performance metrics.
#'
#' If multiple tree-ring parameters are specified in \code{tr_ind},
#' the function returns the average metric value across parameters.
#'
#' Returns a penalty value (\code{1e7}) if the simulation failed, if more than
#' 20% of the simulated values in any tree-ring index are NA or zero
#' (missing rings), or if any metric is NA.
#'
#' @details
#' Available statistical metrics:
#' \itemize{
#'   \item \code{"r"}: Pearson correlation coefficient.
#'   \item \code{"rmse"}: Root mean square error.
#'   \item \code{"kge"}: Kling-Gupta Efficiency combining correlation,
#'   bias, and variability by Gupta et al. (2009). Values range from
#'   -Inf to 1, where higher is better.
#'
#'   A modified formulation by Tang et al. (2021) is used to avoid
#'   extreme negative values when the mean is near zero.
#' }
#'
#' If the observed input has a single column (vector, matrix, or data frame) and
#' multiple tree-ring indices are specified, the observation will be
#' duplicated across all targets.
#' 
#' Note: when \code{normalize = TRUE}, both series have mean 0 and SD 1,
#' so the bias and variability terms of KGE are trivial and KGE is
#' largely driven by r.
#'
#' @param sim A 'vsm_out' or 'rings3_out' object.
#' @param tr_obs Numeric vector, matrix, or data frame containing one or more
#' observed tree-ring chronologies. With more than one column, column names
#' must match \code{tr_ind}. NA values are allowed (e.g., years withheld for
#' validation); metrics are computed only over years where both simulated and
#' observed values are available. 
#' @param tr_ind Character scalar or vector specifying tree-ring indices.
#' @param normalize Logical. If TRUE, uses z-scored series.
#' @param stat Character. One of \code{"r"}, \code{"rmse"}, \code{"kge"}, or \code{"all"}.
#' @param invert Logical. If TRUE (default), returns 1 - metric for \code{"r"}
#' and \code{"kge"} so it can be minimized in calibration. Not applied when
#' \code{stat} is \code{"rmse"} or \code{"all"}. Penalty values (\code{1e7})
#' assume minimization, so \code{invert = FALSE} should not be used for optimization.
#' @param message Logical. If TRUE, print full, verbose comments
#' @return A named numeric vector. With \code{invert = TRUE} and a single
#' \code{stat}, \code{1 - r} or \code{1 - kge} (\code{rmse} unchanged).
#' With \code{stat = "all"}, the raw values of r, rmse, and kge.
#'
#' @references
#' \insertRef{gupta2009}{virtualRings}
#' 
#' \insertRef{tang2021}{virtualRings}
#'
#' @keywords internal

sim_vs_obs <- function(sim, tr_obs, tr_ind = "trw", normalize = TRUE, 
                       stat = c("r", "rmse", "kge", "all"), 
                       invert = TRUE, message = TRUE) {
  
  stat <- match.arg(stat)
  penalty <- 1e7
  # Error checks
  # Class of simulation object
  if (!inherits(sim, c("vsm_out", "rings3_out"))) {
    stop("Input 'sim' must be of class 'vsm_out' or 'rings3_out'.")
  }
  
  # Failed simulations
  if (!is.list(sim)) {
    return(penalty) # penalty value
  }
  
  # NULL tr_obs?
  if (is.null(tr_obs)) {
    stop("Input 'tr_obs' must not be NULL.")
  }
  
  if (length(tr_ind) > 1 && message) {
    message("Each metrics for ", paste(tr_ind, collapse = " and "), " are averaged.")
  }
  
  # Format tr_obs as a data frame with columns named by tr_ind
  if (is.vector(tr_obs) || (is.matrix(tr_obs) && ncol(tr_obs) == 1)) { # A vector or a single-column matrix
    if (length(tr_obs) != (sim$endYear - sim$startYear + 1)) {
      stop("Length of tree-ring series in 'tr_obs' must equal the simulation period.")
    } 
    
    if (length(tr_ind) == 1) {
      tr_obs <- data.frame(tr_obs)
      colnames(tr_obs) <- tr_ind
    } else {
      # Replicate N columns of tr_obs
      tr_obs <- as.data.frame(matrix(rep(tr_obs, length(tr_ind)), 
                                     byrow = FALSE, ncol = length(tr_ind)))
      colnames(tr_obs) <- tr_ind
      if (message) {
        message("Only one tree-ring chronology is used to evaluate ",
                paste(tr_ind, collapse = " and "), ".")
      }
    }
  }else if (is.data.frame(tr_obs) || (is.matrix(tr_obs) && ncol(tr_obs) > 1)) { # A data frame or a multi-column matrix) {
    tr_obs <- as.data.frame(tr_obs)
    if (nrow(tr_obs) != (sim$endYear - sim$startYear + 1)) {
      stop("Length of tree-ring series in 'tr_obs' must equal the  simulation period.")
    }
    
    if (ncol(tr_obs) == 1 && length(tr_ind) > 1) {
      # Replicate the single chronology for each tr_ind
      tr_obs <- as.data.frame(matrix(rep(tr_obs[,1], each = length(tr_ind)), byrow = T, ncol = length(tr_ind)))
      colnames(tr_obs) <- tr_ind
      if (message) {
        message(paste0("Only one tree-ring chronology is used to evaluate ", 
                       paste(tr_ind, collapse = " and "), "."))
      }
    } else if (ncol(tr_obs) != length(tr_ind)) {
      stop("Number of columns in 'tr_obs' must match 'tr_ind'.")
    } else if (!all(colnames(tr_obs) %in% tr_ind)) {
      stop("Column names in 'tr_obs' must match 'tr_ind'.")
    } else {
      tr_obs <- tr_obs[, tr_ind, drop = FALSE]
    }
  } else {
    stop("'tr_obs' must be a numeric vector, matrix, or data frame.")
  }
  
  if (any(colSums(!is.na(tr_obs)) == 0)) {
    stop("A column of 'tr_obs' contains only NA values.")
  }
  
  # Re-order tr_obs data frame
  tr_obs <- tr_obs[, tr_ind, drop = FALSE]
  
  # tr_ind
  model <- sub("_.*", "", class(sim))
  
  if (model == 'vsm') {
    if (!all(tr_ind %in% c("trw", "trws"))) {
      stop("'tr_ind' must be a subset of 'trw' and 'trws' or both for VSM output.")
    }
  }
  
  if (model == 'rings3') {
    if (!all(tr_ind %in% c("trw", "mxd", "mnd", "meanden", "wmass"))) {
      stop("'tr_ind' must be a subset of 'trw', 'mxd', 'mnd', 'meanden', and 'wmass' or all of them for RINGS3 output.")
    }
  }
  
  # Extract simulated data
  missing_ind <- setdiff(tr_ind, names(sim))
  if (length(missing_ind) > 0) {
    stop("'sim' does not contain: ", paste(missing_ind, collapse = ", "))
  }
  
  y <- as.data.frame(sim[tr_ind])
  
  if (any(colSums(is.na(y)) > nrow(y) / 5 | colSums(y == 0, na.rm = TRUE) > nrow(y) / 5)) { 
    # Each column should contain less than 1/5 of NAs or 0 (i.e., missing rings)
    return(penalty) # penalty value
  } else {
    # Use only years where both simulation and observation are available
    na_mask <- is.na(y) | is.na(tr_obs)
    y[na_mask] <- NA
    tr_obs[na_mask] <- NA
    
    # Constant series over the evaluation years cannot be evaluated
    sd_y <- sapply(y, stats::sd, na.rm = TRUE)
    if (any(is.na(sd_y) | sd_y == 0)) {
      return(penalty)
    }
    
    # Normalize data?
    if (normalize) {
      y_z <- as.data.frame(scale(y))
      obs_z <- as.data.frame(scale(tr_obs))
    } else {
      y_z <- as.data.frame(y)
      obs_z <- as.data.frame(tr_obs)
    }
    
    # Calculate stats
    if (stat == "all" || stat == "r") {
      r <- sapply(seq_len(ncol(y_z)), function(i) {
        cor(y_z[, i], obs_z[, i], use = "pairwise.complete.obs")
      })
      
      if (length(tr_ind) > 1) {
        r <- mean(r)
      }
    }
    
    if (stat == "all" || stat == "rmse") {
      rmse <- sapply(seq_len(ncol(y_z)), function(i) {
        sqrt(mean((y_z[, i] - obs_z[, i])^2, na.rm = TRUE))
      })
      
      if (length(tr_ind) > 1) {
        rmse <- mean(rmse)
      }
    }
    
    # Tang et al. (2021) method
    if (stat == "all" || stat == "kge") {
      kge <- sapply(seq_len(ncol(y_z)), function(i) {
        simple_KGE(sim = y_z[, i], obs = obs_z[, i])
      })
      
      if (length(tr_ind) > 1) {
        kge <- mean(kge)
      }
    }
    
    if (stat == "all") {
      out <- c(r = r, rmse = rmse, kge = kge)
    } else if (stat == "r") {
      out <- c(r = r)
    } else if (stat == "rmse") {
      out <- c(rmse = rmse)
    } else if (stat == "kge") {
      out <- c(kge = kge)
    } 
    
    if (invert && stat %in% c("r", "kge")) { # This does not apply to "all", meaning that the returned stat dataframe is correct.
      out <- 1 - out
    }
    
    if (any(is.na(out))) {
      return(penalty)
    } else {
      return(out)
    }
  }
}

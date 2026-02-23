#' Compare Simulated And Observed Tree-Ring Data
#' 
#' Computes statistical metrics (e.g., Pearson's correlation coefficient, root mean square error, 
#' and 1 minus Kling-Gupta Efficiency) between simulated and observed tree-ring chronologies. 
#' 
#' @description
#' This function evaluates the agreement between simulated and observed tree-ring data 
#' standard performance metrics.
#' If multiple tree-ring parameters are specified in \code{tr_ind}, the function 
#' returns the average metric value across all parameters.
#' Statistics will return NA if the simulated values are identical for more than 10% of the series length.
#'
#' @details
#' The available statistical metrics include:
#' \itemize{
#'   \item{\code{"r"}: Pearson's correlation coefficient, a measure of linear association.}
#'   \item{\code{"rmse"}: Root mean square error, measuring the average magnitude of error.}
#'   \item{\code{"kge"}: Kling-Gupta Efficiency, combining correlation, bias, and variability 
#'   to assess model performance (Gupta et al., 2009). The returned value ranges from 
#'   negative infinity to 1, where larger values indicate better agreement between simulation and observation. 
#'   A method by Tang et al. (2021) is used to calculate Kling-Gupta Efficiency to avoid the anomalously negative 
#'   values when the mean value is close to zero. Returned kge value equals r when \code{normalize = TRUE}}
#' }
#' 
#' If the observed input is a vector or single-column matrix, and multiple tree-ring 
#' indices are specified, the observation will be duplicated across all targets.
#' @param sim A 'vsm_out' or 'rings3_out' object.
#' @param tr_obs Numeric vector, matrix or data frame. A vector, matrix or a data frame 
#' containing one or multiple columns of tree-ring parameter chronologies to be evaluated. 
#' If \code{obs} is a data frame and \code{tr_ind} contains more than one tree-ring parameters to be evaluated, 
#' the number and names of columns of obs must match \code{tr_ind}. Otherwise error message will pop out.
#' @param tr_ind Character scalar or vector. Type of tree-ring indices to be used for 
#' evaluation (default: \code{"trw"}). Must be in accordance with the simulated tree-ring parameters by VSM or RINGS3.
#' @param normalize Logical. Whether the metrics are calculated based on normalized data? 
#' If \code{normalize = TRUE} (default), the assessment will be conducted based on Z-scored series.
#' @param stat Character. Statistic metrics used to assess the performance of simulated tree rings.
#'  Must be one of \code{"r"}, \code{"rmse"}, \code{"kge"}, or \code{"all"} (default: \code{"kge"}).
#' \itemize{
#'   \item{\code{"r"}: Pearson's correlation coefficient.}
#'   \item{\code{"rmse"}: Root mean square error.}
#'   \item{\code{"kge"}: Kling-Gupta Efficiency.}
#'   \item{\code{"all"}: Returns all three metrics above.}
#' }
#' @param invert Logical. Whether the metric will be inverted by 1-metric? This only applies 
#' to \code{stat = "r"} or \code{stat = "kge"} during calibration. Default: \code{FALSE}.
#' @param message Logical. Whether print error messages (default: \code{TRUE})?
#' @param discard_identical_value Logical. Whether to discard chronologies for which more than 10% of the values are identical (default: \code{TRUE}).
#' 
#' @return A numeric vector of assessment metric(s).
#' 
#' @references 
#' Gupta, H. V., Kling, H., Yilmaz, K. K., & Martinez, G. F. (2009). Decomposition of the mean squared error and NSE performance criteria: Implications for improving hydrological modelling. \emph{Journal of Hydrology}, 377(1-2), 80–91. \doi{10.1016/j.jhydrol.2009.08.003}
#' Tang, G., Clark, M. P., & Papalexiou, S. M. (2021). SC-earth: A station-based serially complete earth dataset from 1950 to 2019. \emph{Journal of Climate}, \bold{34}(16), 6493–6511. \doi{10.1175/JCLI-D-21-0067.1}

#' @examples
#' # Return all assessing metrics comparing simulated and observed ring width and maximum density for RINGS3
#' # out <- sim_vs_obs(sim, tr_obs = tr_obs, tr_ind = c("mxd", "trw"), stat = "all")
#' 
#' # Return Pearson's r between simulated and observed ring width (trws) for VSM
#' # out <- sim_vs_obs(sim, tr_obs = tr_obs, tr_ind = c("trws"), stat = "r")

sim_vs_obs <- function(sim, tr_obs, tr_ind = "trw", normalize = TRUE, stat = "r", 
                       invert = FALSE, message = TRUE, discard_identical_value = TRUE) {
  # Error checks
  # sim
  if (!class(sim) %in% c("vsm_out", "rings3_out") ){
    stop("Input 'sim' must be of class 'vsm_out' or 'rings3_out'.")
  }
  
  # NA values in tr_obs?
  if (length(which(is.na(tr_obs))) > 0 || length(which(is.null(tr_obs))) > 0 ) {
    stop("Input 'tr_obs' must NOT contain NA or NULL.")
  }
  
  if (length(tr_ind) > 1 && message) {
    message("Each metrics for ", paste(tr_ind, collapse = " and "), " are averaged.")
  }
  
  # Format a single numeric vector or a single column data frame / matrix
  if (is.vector(tr_obs) || is.matrix(tr_obs)) { # A vector or a matrix will be converted to a data frame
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
        message("The only one tree-ring chronology is used to evaluate ",
                paste(tr_ind, collapse = " and "), ".")
      }
    }
  }else if (is.data.frame(tr_obs)) {
    if (nrow(tr_obs) != (sim$endYear - sim$startYear + 1)) {
      stop("Length of tree-ring series in 'tr_obs' must equal the  simulation period.")
    }
    
    if (ncol(tr_obs) == 1 && length(tr_ind) > 1) {
      # Replicate N columns of 
      tr_obs <- as.data.frame(matrix(rep(tr_obs[,1], each = length(tr_ind)), byrow = T, ncol = length(tr_ind)))
      colnames(tr_obs) <- tr_ind
      if (message) {
        message(paste0("The only one tree-ring chronology is used to evaluate ", 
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
  
  # stat
  if (!any(stat %in% c("r", "rmse", "kge", "all"))) {
    stop("'stat' must be a one of 'r', 'rmse', 'kge', 'all'.")
  }
  
  # Extract simulated data
  if (length(sim) == 1) { # NA
    y <- as.data.frame(matrix(NA, nrow = length(tr_obs), ncol = length(tr_ind)))
    colnames(y) <- tr_ind
  } else {
    y <- sim[names(sim) %in% tr_ind]
    y <- as.data.frame(y)
  }
  
  y <- y[, tr_ind, drop = FALSE]
  
  # In this version we use several metrics including Pearson's r, RMSE, and Kling-Gupta Efficiency (kge) to assess model performance
  if (discard_identical_value) {
    if ((any(is.na(y)) || 
         !all.equal(dim(y), dim(tr_obs)) || 
         any(table(unlist(y)) >= length(unlist(y)) / 10))){ # if values are identical for more than 1/10 of the length
      return(1e7)  # penalty value
      }
    } else {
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
        cor(y_z[, i], obs_z[, i], use = "na.or.complete")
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
    
    if (invert && stat %in% c("r", "kge")) {
      out <- 1 - out
    }
    
    if (any(is.na(out))) {
      return(1e7)
    } else {
      return(out)
    }
  }
}

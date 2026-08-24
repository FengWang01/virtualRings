#' Get Optimal Parameters.
#'
#' Get optimal simulation parameters based on the nbest calibrated outputs. 
#' 
#' @param x A `vsm_calibration_result` or `rings3_calibration_result` object.
#' @param nbest The number of the "best" simulations to be .
#' @param para_ci Numeric. The uncertainty range of parameters and model outputs.
#'
#' @return A listing containing optimal and best parameters and parameter ranges.
#' 
#' @examples
#' # Bootstrap calibration
#' # parameters <- build_parameter(param, method = "boot", nboot = 200)
#' 
#' # Run calibration
#' # vsm_cali <- vsm_calibration(
#' #   clim = input_climate,
#' #   tr_obs = tr_obs,
#' #   tr_ind = "trw",
#' #   method = "boot",
#' #   parameters = parameters,
#' #   nbest = 10
#' # )
#' 
#' # opt_param <- get_opt_parameter(vsm_cali, nbest = 10, para_ci = 0.05)
#' 
#' @export

get_opt_parameter <- function(x, nbest = NULL, para_ci = 0.05) {
  
  # Error checks
  # x
  if (!inherits(x, c("vsm_calibration_result", "rings3_calibration_result"))){
    stop("Input 'x' must be of class 'vsm_calibration_result' or 'rings3_calibration_result'.")
  }
  
  # nbest
  if(is.null(nbest)){
    nbest <- ncol(x$best_paras)
  }
  
  if(nbest > ncol(x$best_paras)){
   stop("'nbest' exceeds the maximum number of simulations in input.")
  }

  # Subset nbest simulations
  para_sub <- x$best_paras[ ,1:nbest]
  sim_sub <- x$best_sim[1:nbest]

  # Get median and range of optimal parameters
  para_names <- sub(".*\\.", "", rownames(para_sub))
  
  para_df <- data.frame(matrix(ncol = 5, nrow = length(para_names)))
  colnames(para_df) <- c("parameter", paste0("lower.", para_ci/2), paste0("upper.", 1-para_ci/2), 
                         "median", "best")
  
  para_df$parameter <- para_names
  para_df$best <- x$best_paras[ ,1]

  para_df[,2:4] <- t(apply(para_sub, 1, function(x) {
    if (all(is.na(x))) {
      return(rep(NA, 3))  # or length of your quantile vector
    } else {
      return(quantile(x, probs = c((para_ci/2),  (1-para_ci/2), 0.5), na.rm = TRUE))
    }
  }))
  
  para_out <- list(para_list = list(lower = setNames(as.list(para_df[,2]), para_df$parameter),
                                    upper = setNames(as.list(para_df[,3]), para_df$parameter),
                                    median = setNames(as.list(para_df[,4]), para_df$parameter),
                                    best = setNames(as.list(para_df[,5]), para_df$parameter)),
                   para_df = para_df,
                   uncertaity = para_ci,
                   nbest = nbest)
  
  return(para_out)
}

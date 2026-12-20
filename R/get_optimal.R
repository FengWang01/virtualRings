#' Get Optimal Parameters.
#'
#' Gets optimal simulation parameters from the best-performing calibrated
#' outputs. 
#' 
#' @param x A `vsm_calibration_result` or `rings3_calibration_result` object.
#' @param nbest Integer (>= 1). Number of best-performing simulations used to
#'   summarize the optimized parameters. If \code{NULL} (default), all
#'   returned simulations are used.
#' @param para_ci Numeric. Percentile range used to summarize optimized
#'   parameters; e.g., \code{0.05} gives the 2.5th to 97.5th percentiles
#'   (default: \code{0.05}).
#'
#' @return A list containing the optimal parameter set, best-performing
#'   parameter sets, and parameter uncertainty ranges.
#' 
#' @examples
#' # Read the standard VSM parameter file in CSV format
#' file_path <- system.file("extdata", "VSM_parameter_sheet.csv", package = "virtualRings")
#' vsm_param <- read.csv(file_path)
#'
#' # Load the White Mountains daily climate data
#' data(wmclim)
#' clim_input <- build_climate_input(Temp = wmclim$Temp,
#'                                   Prec = wmclim$Prec,
#'                                   phi = wmclim$phi,
#'                                   syear = 1956,
#'                                   eyear = 1977)
#'
#' # Load the White Mountains chronology
#' data(wmcrn)
#' wmcrn_input <- wmcrn[wmcrn$Year %in% 1956:1977, "trw", drop = FALSE]
#'
#' \donttest{
#' set.seed(123)
#' # For Monte Carlo calibration
#' param_input_mc <- build_parameter(vsm_param, method = "mc", n_sets = 200)
#'
#' # Run calibration
#' vsm_calibration_mc <- vsm_calibration(clim = clim_input,
#'                                       tr_obs = wmcrn_input,
#'                                       tr_ind = "trw",
#'                                       method = "mc",
#'                                       parameters = param_input_mc,
#'                                       nbest = 10)
#'
#' # Obtain the optimal parameter set and uncertainty ranges
#' opt_vsm_param <- get_opt_parameter(vsm_calibration_mc, nbest = 5, para_ci = 0.05)
#'
#' }
#' @export
get_opt_parameter <- function(x, nbest = NULL, para_ci = 0.05) {
  
  # Error checks
  # x
  if(!inherits(x, c("vsm_calibration_result", "rings3_calibration_result"))){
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
  para_sub <- x$best_paras[, 1:nbest, drop = FALSE]

  # Get median and range of optimal parameters
  para_names <- sub(".*\\.", "", rownames(para_sub))
  
  para_df <- data.frame(matrix(ncol = 5, nrow = length(para_names)))
  colnames(para_df) <- c("parameter", paste0("lower.", para_ci/2), paste0("upper.", 1-para_ci/2), 
                         "median", "best")
  
  para_df$parameter <- para_names
  para_df$best <- x$best_paras[ ,1]

  para_df[,2:4] <- t(apply(para_sub, 1, function(x) {
    if(all(is.na(x))) {
      return(rep(NA, 3))  # or length of your quantile vector
    } else {
      return(quantile(x, probs = c((para_ci/2),  (1-para_ci/2), 0.5), na.rm = TRUE))
    }
  }))
  
  # Format parameter values
  for (i in seq_len(nrow(para_df))) {
    
    x <- para_sub[i, ]
    x <- x[!is.na(x)]
    
    if(length(x) > 0 && all(x == round(x))) {
      para_df[i, 2:5] <- round(para_df[i, 2:5])
    } else {
      para_df[i, 2:5] <- signif(para_df[i, 2:5], 3)
    }
  }
  
  para_out <- list(para_list = list(lower = setNames(as.list(para_df[,2]), para_df$parameter),
                                    upper = setNames(as.list(para_df[,3]), para_df$parameter),
                                    median = setNames(as.list(para_df[,4]), para_df$parameter),
                                    best = setNames(as.list(para_df[,5]), para_df$parameter)),
                   para_df = para_df,
                   uncertainty = para_ci,
                   nbest = nbest)
  
  return(para_out)
}

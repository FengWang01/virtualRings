#' Calibrate the Vaganov-Shashkin Cambial Growth Model (VSM) 
#'
#' Calibrates the VSM model using CMA-ES or bootstrap methods.
#' CMA-ES is described by Hansen and Ostermeier (2001) and adapted from
#' the implementation by Van der Meersch et al. (2023).
#'
#' @param clim A list of climate inputs returned from 
#'  \code{\link{build_climate_input}}.
#' @param parameters A parameter list returned from
#'  \code{\link{build_parameter}} using either \code{method = "boot"} or 
#'  \code{method = "cmaes"}.
#' @param method Character. Calibration method:
#'  \code{"cmaes"} or \code{"boot"}.
#' @param tr_obs Numeric vector, matrix, or data frame containing observed
#'  tree-ring chronologies.
#' @param tr_ind Character. Tree-ring index used for the sensitivity test
#'  (default: \code{"trw"}). Must match the simulated tree-ring index
#'  (\code{"trw"} or \code{"trws"}).
#' @param stat Character. Evaluation metric used to assess model performance.
#'  Must be one of \code{"r"} (Pearson correlation coefficient),
#'  \code{"rmse"} (root mean square error), or \code{"kge"} (Kling-Gupta
#'  efficiency, Gupta et al. (2009) and Tang et al., (2021)). 
#'  Default is \code{"rmse"}.\code{stat = "all"} is not allowed in
#'  calibration mode.
#' @param nbest Numeric. Number of best simulations to return (default: \code{100}).
#' @param cmaes_controls A list of CMA-ES control parameters:
#' \itemize{
#'   \item \code{sigma} (default 2)
#'   \item \code{mu} (default NULL)
#'   \item \code{lambda} (default NULL)
#'   \item \code{maxit} (default 500)
#'   \item \code{scale_factor} (default 10)
#'   \item \code{stoptol} (default NULL)
#' }
#'
#' @return A list containing calibrated VSM outputs:
#' \itemize{
#'   \item \code{best_paras}: Best parameter sets.
#'   \item \code{best_stat}: Performance statistics.
#'   \item \code{best_inx}: Simulated tree-ring indices.
#'   \item \code{best_sim}: Simulation outputs. 
#'   See details in \code{\link{vsmR}}.
#'   \item \code{tr_obs}: Observed tree-ring chronology.
#'   \item \code{start_year}: Start year.
#'   \item \code{end_year}: End year.
#'   \item \code{cali_method}: Calibration method used.
#'   \item \code{runtime}: Execution time.
#' }
#'
#' @references
#' \insertRef{hansen2001}{virtualRings}
#' 
#' \insertRef{vandermeersch2023}{virtualRings}
#' 
#' \insertRef{gupta2009}{virtualRings}
#' 
#' \insertRef{tang2021}{virtualRings}
#' 
#' @examples
#' # Read the standard VSM parameter file in CSV format
#' file_path <- system.file("extdata", "VSM_parameter_sheet.csv", package = "virtualRings")
#' vsm_param <- read.csv(file_path)
#' 
#' # Load the White Mountains daily climate data
#' data(wmclim)
#' 
#' # Build climate input
#' clim_input <- build_climate_input(Temp = wmclim$Temp, 
#'                                   Prec = wmclim$Prec, 
#'                                   phi = wmclim$phi, 
#'                                   syear = 1956, 
#'                                   eyear = 1977)
#' 
#' # Load the White Mountains chronology
#' data(wmcrn)
#' wmcrn_input <- wmcrn[wmcrn$Year %in% c(1956: 1977), "trw", drop = FALSE]
#' 
#' ## Bootstrap calibration using rmse
#' param_input_boot <- build_parameter(vsm_param, method = "boot", nboot = 200)
#' 
#' # Run calibration
#' 
#' vsm_calibration_boot <- vsm_calibration(clim = clim_input,
#'                                         tr_obs = wmcrn_input,
#'                                         tr_ind = "trw",
#'                                         method = "boot",
#'                                         parameters = param_input_boot,
#'                                         nbest = 10)
#' 
#' # Plot calibration results
#' plot_calibration(vsm_calibration_boot)
#' 
#' \dontrun{
#' ## CMA-ES calibration using Pearson's r (no convergence criterion applied, stoptol not defined)
#' param_input_cmaes <- build_parameter(vsm_param, method = "cmaes")
#' 
#' # Run calibration
#' vsm_calibration_cmaes <- vsm_calibration(clim = clim_input,
#'                             tr_obs = wmcrn_input,
#'                             tr_ind = "trw",
#'                             method = "cmaes",
#'                             parameters = param_input_cmaes,
#'                             stat = "r",
#'                             nbest = 10,
#'                             cmaes_controls = list(
#'                             sigma = 2, mu = NULL, lambda = NULL,
#'                             maxit = 25, scale_factor = 10))
#'                             
#' # Plot calibration results
#' plot_calibration(vsm_calibration_cmaes)
#' }
#' 
#' @export

vsm_calibration <- function(clim, parameters, method = "cmaes", tr_obs, tr_ind = "trw", 
                            nbest = 100, stat = "rmse",  
                            cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, maxit=500, 
                                                  scale_factor=10, stoptol = NULL)) {

  # Error checks
  if (!inherits(clim, "clim_input")) {
    stop("Input 'clim' must be a 'clim_input' object.")
  }
  if (!inherits(parameters, c("bootstrap_par_input", "cmaes_par_input"))) {
    stop("Input 'parameters' must be a 'bootstrap_par_input' or 'cmaes_par_input' object.")
  }
  if (!method %in% c("cmaes", "boot")) {
    stop("Method must be 'cmaes' or 'boot'.")
  }
  
  # stat
  if (!any(stat %in% c("r", "rmse", "kge"))) {
    stop("'stat' must be a one of 'r', 'rmse', 'kge'.")
  }
  if (stat == "all") {
    stop("'stat' cannot equal 'all' for calibration.")
  }
  
  Temp <- clim$Temp
  Prec <- clim$Prec
  phi <- clim$phi
  syear <- clim$syear
  eyear <- clim$eyear
  
  # NA values in tr_obs?
  if (length(which(is.na(tr_obs))) > 0 || length(which(is.null(tr_obs))) > 0 ) {
    stop("Input 'tr_obs' must NOT contain NA or NULL.")
  }
  
  if (length(tr_ind) > 1) {
    message("The metric values for ", paste(tr_ind, collapse = " and "), " are averaged.")
  }
  
  # Format a single numeric vector or a single column data frame / matrix
  if (is.vector(tr_obs) || is.matrix(tr_obs)) { # A vector or a matrix will be converted to a data frame
    if (length(tr_obs) != (eyear - syear + 1)) {
      stop("Length of tree-ring series in 'tr_obs' must equal the simulation period.")
    } 
    
    if (length(tr_ind) == 1) {
      tr_obs <- data.frame(tr_obs)
      colnames(tr_obs) <- tr_ind
    } else {
      tr_obs <- as.data.frame(matrix(rep(tr_obs, length(tr_ind)), 
                                     byrow = FALSE, ncol = length(tr_ind)))
      colnames(tr_obs) <- tr_ind
      message("Only one tree-ring chronology is used to calibrate ",
              paste(tr_ind, collapse = " and "), ".")
    }
  }else if (is.data.frame(tr_obs)) {
    if (nrow(tr_obs) != (eyear - syear + 1)) {
      stop("Length of tree-ring series in 'tr_obs' must equal the  simulation period.")
    }
    
    if (ncol(tr_obs) == 1 && length(tr_ind) > 1) {
      # Replicate N columns of 
      tr_obs <- as.data.frame(matrix(rep(tr_obs[,1], each = length(tr_ind)), byrow = T, ncol = length(tr_ind)))
      colnames(tr_obs) <- tr_ind
      message(paste0("Only one tree-ring chronology is used to evaluate ", 
                   paste(tr_ind, collapse = " and "), "."))
      
    } else if (ncol(tr_obs) != length(tr_ind)) {
      stop("Number of columns in 'tr_obs' must match length of 'tr_ind'.")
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
  if (!all(tr_ind %in% c("trw", "trws"))) {
    stop("'tr_ind' must be a subset of 'trw' and 'trws' or both for VSM output.")
  }
  
  # Calibration process
  if (method == "cmaes") {
    # Must be parameter input for cmaes algorithm
    if (!inherits(parameters, "cmaes_par_input")) {
      stop("Parameters must be of class 'cmaes_par_input'.")
    }
    
    # Use 10 if scale_factor is not defined
    if (is.null(cmaes_controls$scale_factor)) { 
      cmaes_controls$scale_factor <- 10
    }
    # Use 100 if nbest is not defined
    if (is.null(nbest)) {
      nbest <- 100
    }
    
    # Save nbest in cmaes_controls
    cmaes_controls$nbest <- nbest
    
    # Run cmaes
    cali_output <- cmaes_vectorized(obj_function = vsm_obj_function,
                                    parameters = parameters,
                                    controls = cmaes_controls,
                                    tr_obs = tr_obs,
                                    tr_ind = tr_ind, 
                                    Temp = Temp,
                                    Prec = Prec,
                                    phi = phi,
                                    syear = syear,
                                    eyear = eyear,
                                    stat = stat)

    out <- cali_output[c("model_out", "runtime", "convergence", "message")]
    #out$cali_method <- method
   
    message(paste0(length(out$model_out), " best simulations returned."))
  } else if (method == "boot") {
    # Must be parameter input for cmaes algorithm
    if (!inherits(parameters, "bootstrap_par_input")) {
      stop("Parameters must be of class 'bootstrap_par_input'.")
    }
    
    start_time <- Sys.time()
    nboot <- length(parameters)
    boot_output <- run_vsm_boot(Temp = Temp, 
                                Prec = Prec,
                                phi = phi,
                                syear = syear,
                                eyear = eyear, 
                                parameters = parameters)

    end_time <- Sys.time()
    
    # Keep nbest outputs
    boot_output_clean <- boot_output[!sapply(boot_output, function(x) is.null(x) || all(is.na(x)))]
    
    metric_out <- do.call("c", lapply(boot_output_clean, function(x) {
      tryCatch({
        sim_vs_obs(
          sim = x,
          tr_obs = tr_obs,
          tr_ind = tr_ind,
          normalize = TRUE,
          stat = stat,
          message = FALSE,
          invert = TRUE # This ensures that r and kge is inverted for evaluation
        )
      }, error = function(e) {
        return(1e7)  # Penalty for failure or poor-quality output
      })
    }))

    # metric_out < 1e5 is used to ensure that only simulations with fully valid parameters are retained, excluding partially valid or poor-quality outputs.
    nonpenalty.idx <- as.numeric(which(metric_out != 1e7 | metric_out < 1e5))

    if (length(nonpenalty.idx) > 0) {
      metric_valid <- metric_out[nonpenalty.idx]
      boot_valid <- boot_output_clean[nonpenalty.idx]

      # Keep the top nbest of valid output
      nout <- min(length(metric_valid), nbest)
      best.fit.idx <- order(metric_valid)[1:nout]
      
      best.fit <- metric_valid[best.fit.idx]
      best.out <- boot_valid[best.fit.idx]
    } else {
      best.fit <- c()
      best.out <- list()
    }

    res <- list(value = best.fit, model_out = best.out)
    out <- (c(res, runtime=round(as.numeric(end_time - start_time, units="secs"),1)))

    message(paste0(length(out$model_out), " best simulations returned from a total of ", nboot, " bootstrap runs."))
    
  }else{
    stop("Unsupported calibration method. Use 'boot' or 'cmaes'.")
  }
  
  if(length(out$model_out) == 0){
    stop("Increase number of interations.")
  }else{
    ## Re-organize output
    # Best parameters
    best_para <- do.call(cbind, lapply(out$model_out, function(x){
      unlist(x[names(x) == "parameters"])
    }))
    
    # Duplicate the column in case there is only one column in the data frame
    # This is very important for reporting stats for both simulated trw and trws
    if (ncol(tr_obs) == 1) {
      tr_obs_new <- data.frame(trw = tr_obs[,1],
                            trws = tr_obs[,1])
    } else {
      tr_obs_new <- tr_obs
    }

    # Best stats for trw and trws
    best_stat <- lapply(out$model_out, function(x) {
      out_list <- list()

      # Loop over parameters
      for (ind in c("trw", "trws")) {
        out_list[[ind]] <- sim_vs_obs(sim = x,
                                      tr_obs = tr_obs_new[, ind, drop = FALSE], 
                                      tr_ind = ind,
                                      normalize = TRUE,
                                      stat = "all",
                                      message = FALSE)
      }
      return(out_list)
    }) 

    # Combine into two data frames
    best_stat_combined <- lapply(tr_ind, function(ind) {
      do.call(rbind, lapply(best_stat, function(x) {
        if (length(x[[ind]]) == 1) {
          data.frame(r = NA, rmse = NA, kge = NA)
        } else {
          as.data.frame(t(x[[ind]]))
        }
      }))
    })
    names(best_stat_combined) <- tr_ind

    # Best tree-ring data
    best_tr_combined <- lapply(tr_ind, function(ind) {
      do.call(cbind, lapply(out$model_out, function(x) {
        x[[ind]]
      }))
    })
    names(best_tr_combined) <- tr_ind
    
    # Save output
    sim_out <- list(best_paras = best_para,
                    best_stat = best_stat_combined,
                    best_inx = best_tr_combined,
                    best_sim = out$model_out,
                    tr_obs = tr_obs,
                    tr_ind = tr_ind,
                    startYear = syear,
                    endYear = eyear,
                    cali_method = method,
                    cali_stat = stat,
                    runtime = out$runtime
                    )
    if (method == "cmaes") {
      sim_out$message <- out$message
      sim_out$convergence <- out$convergence
    }
    class(sim_out) <- "vsm_calibration_result"
    return(sim_out)
  }
}

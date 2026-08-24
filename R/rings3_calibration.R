#' Calibrate the RINGS3 Cambial Growth Model
#' 
#' Calibrate the RINGS3 Model using CMA-ES or random bootstrapping resampling.
#' 
#' @param clim A list of input climate data returned from \code{\link{build_climate_input}}.
#' @param parameters A full list returned from \code{\link{build_climate_input}} 
#' (with \code{calibration_method = "boot"} or \code{calibration_method = "cmaes"}).
#' @param method Character. Calibration method, either \code{"cmaes"} or \code{"boot"}.
#' @param tr_obs Numeric vector, matrix or data frame. A vector, matrix or a data frame 
#' containing one or multiple columns of tree-ring parameter chronologies to be evaluated. 
#' @param tr_ind Character scalar or vector. Type of tree-ring indices to be used for CMA-ES calibration (default: \code{"mxd"}). 
#' Must be in accordance with the simulated tree-ring parameters by RINGS3  
#' (\code{"trw"}, \code{"mxd"}, \code{"mnd"}, \code{"meanden"}, or \code{"wmass"}).
#' @param stat Character. Statistic metrics used to assess the performance of simulated tree rings for calibration purposes. 
#' Must be one of \code{"r"}, \code{"rmse"}, or \code{"kge"} (default: \code{"kge"}). 
#' See details in \code{\link{sim_vs_obs}}. \code{stat} cannot be 'all'.
#' @param normalize Logical. Whether the metrics are calculated based on normalized data (default: \code{TRUE}).
#' @param gr_coupling Logical. Whether calculate growth rate coupled with VSM?
#' @param full_rate Logical. Whether to fully couple VSM rates. 
#' If \code{TRUE}, the model will use VSM simulated radial and wall thickening rates. 
#' If \code{FALSE}, the model will only use VSM simulated radial rates while retaining
#' the temperature-dependent growth rate from the original RINGS3 model. This option is 
#' used only for separating climatic control on radial and wall growth. The partial coupling
#' was shown to better simulate both TRW and MXD data at boreal sites, likely because these
#' two parameters are limited by different environmental factors at boreal sites 
#' (TRW: temperature + precipitation; MXD: mainly temperature). 
#' @param vsm_out A list containing the output of a single VSM run (a 'model_out' object).
#' @param coupling_method Character. Coupling method: \code{"nonlinear"} (default) or \code{"linear"}.
#' See \code{\link{vsm2rings3_growth_rate}}.
#' @param vsm_dormancy Logical. Whether or not using cambial dormancy status from VSM output (default: \code{FALSE})?
#' @param vsm_dormancy_use Character. Must be \code{"sday"} (default) or \code{"fday"}.
#' @param nfi Numeric. The number of radial files for simulation (default: \code{1}).
#' @param nbest Numeric. The number of the "best" matches to be returned.
#' @param cmaes_controls A list of control parameters for CMA-ES calibration,
#'  including \code{sigma} (default: \code{2}), 
#'  \code{mu} (default: \code{NULL}), \code{lambda} (default: \code{NULL}), 
#'  \code{maxit} (default: \code{500}), and \code{scale_factor} (default: \code{10}).
#'  
#' @return A list containing the calibrated RINGS3 simulation output:
#' \itemize{
#'   \item{\code{best_paras}: Best parameters.}
#'   \item{\code{best_stat}: Best statistics including RMSE and Pearson's r.}
#'   \item{\code{best_inx}: Best simulated trw and trws series.}
#'   \item{\code{best_sim}: A list of key outputs of best simulations. 
#'    See \code{\link{run_rings3_boot}} with \code{return_all = FALSE} for details.}
#'   \item{\code{tr_obs}: Observed tree-ring chronology.}
#'   \item{\code{startYear}: Start year of simulation.}
#'   \item{\code{endyear}: End year of simulation.}
#'   \item{\code{cali_method}: Calibration method.}
#'   \item{\code{runtime}: Calibration runtime.}
#' }
#' @examples
#' \dontrun{
#' x <- rings3_calibration(clim, parameters, method = "cmaes")
#' }
#' @export

rings3_calibration <- function(clim, parameters, method = "cmaes", tr_obs, tr_ind = "mxd", 
                               stat = "kge", normalize = TRUE, 
                               gr_coupling = FALSE, full_rate = FALSE, 
                               vsm_out = NULL, coupling_method = NULL, 
                               vsm_dormancy = FALSE, vsm_dormancy_use = "sday", nfi = 1, nbest = 100, 
                               cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, maxit=100, 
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
  if (!any(stat %in% c("r", "rmse", "kge"))) {
    stop("'stat' must be a one of 'r', 'rmse', 'kge'.")
  }
  if (stat == "all") {
    stop("'stat' cannot equal 'all' for calibration.")
  }
  
  Temp <- clim$Temp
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
  
  # Re-order tr_obs data frame, but excludes first three years (excluding model spin-up)
  tr_obs <- tr_obs[, tr_ind, drop = FALSE]
  
  # tr_ind
  if (!all(tr_ind %in% c("trw", "mxd", "mnd", "meanden", "wmass"))) {
    stop("'tr_ind' must be a subset of 'trw', 'mxd', 'mnd', 'meanden', and 'wmass' or all of them for RINGS3 output.")
  }

  #
  if (gr_coupling | vsm_dormancy) {
    # Is there vsm_out?
    if (is.null(vsm_out)) {
      stop("The input vsm_out must be defined if gr_coupling is TRUE.")
    }
    
    # Is the vsm_out a "vsm_out" object?
    if (!inherits(vsm_out, "vsm_out")) {
      stop("The input vsm_out must be a 'vsm_out' object.")
    }
    
    # Do the start and end years match RINGS3?
    if (vsm_out$startYear != syear | vsm_out$endYear != eyear) {
      stop("Start and end years in the input 'vsm_out' object must match with simulation ranges for RINGS3.")
    }
    
    if(is.null(coupling_method) & gr_coupling){
      message("'coupling_method' is not provided if gr_coupling or vsm_dormancy is TRUE. So, the 'nonlinear' method is used.")
      coupling_method <- "nonlinear"
    }
  }
  
  if (method == "cmaes") {
    # Must be parameter input for cmaes algorithm
    if (!inherits(parameters, "cmaes_par_input")) {
      stop("Parameters must be of class 'cmaes_par_input'.")
    }
    
    # Use 10 if scale_factor is not defined
    if(is.null(cmaes_controls$scale_factor)){ 
      cmaes_controls$scale_factor <- 10
    }
    # Use 100 if nbest is not defined
    if(is.null(nbest)){
      nbest <- 100
    }
    
    cmaes_controls$nbest <- nbest
    
    # Run cmaes
    cali_output <- cmaes_vectorized(obj_function = rings3_obj_function,
                                    parameters = parameters,
                                    controls = cmaes_controls,
                                    tr_obs = tr_obs,
                                    tr_ind = tr_ind, 
                                    Temp = Temp,
                                    phi = phi,
                                    syear = syear,
                                    eyear = eyear,
                                    normalize = normalize,
                                    gr_coupling = gr_coupling,
                                    full_rate = full_rate,
                                    vsm_out = vsm_out,
                                    coupling_method = coupling_method,
                                    vsm_dormancy = vsm_dormancy,
                                    vsm_dormancy_use = vsm_dormancy_use,
                                    nfi = nfi,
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
    boot_output <- run_rings3_boot(Temp = Temp,
                                   phi = phi,
                                   syear = syear,
                                   eyear = eyear,
                                   parameters = parameters, 
                                   gr_coupling = gr_coupling,
                                   full_rate = full_rate,
                                   vsm_out = vsm_out, 
                                   coupling_method = coupling_method, 
                                   vsm_dormancy = vsm_dormancy,
                                   vsm_dormancy_use = vsm_dormancy_use,
                                   return_all = FALSE, 
                                   control = list(nfi = nfi, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                  density_diagnostic = FALSE))
    
    end_time <- Sys.time()

    # Keep nbest outputs
    boot_output_clean <- boot_output[!sapply(boot_output, function(x) is.null(x) || all(is.na(x)))]
    
    metric_out <- do.call("c", lapply(boot_output_clean, function(x) {
      tryCatch({
        sim_vs_obs(
          sim = x,
          tr_obs = tr_obs,
          tr_ind = tr_ind,
          normalize = normalize,
          stat = stat,
          message = FALSE,
          invert = TRUE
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
    out$cali_method <- "bootstrap"
    
    message(paste0(length(out$model_out), " best simulations returned from a total of ", nboot, " bootstrap runs."))
    
  } else {
    stop("Unsupported calibration method. Use 'boot' or 'cmaes'.")
  }
  
  if (length(out$model_out) == 0) {
    stop("Increase number of iterations.")
  } else {
    ## Re-organize output
    # Best parameter
    best_para <- do.call(cbind, lapply(out$model_out, function(x){
      unlist(x[names(x) == "parameters"])
    }))

    # Best stat to be returned
    best_stat <- lapply(out$model_out, function(x) {
      out_list <- list()
      
      # Loop over parameters
      for (ind in tr_ind) {
        out_list[[ind]] <- sim_vs_obs(
          sim = x,
          tr_obs = tr_obs[, ind, drop = FALSE], 
          tr_ind = ind,
          normalize = normalize,
          stat = "all",
          message = FALSE
        )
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
                    startYear = syear,
                    endYear = eyear,
                    cali_method = method,
                    tr_ind = tr_ind,
                    runtime = out$runtime
                    )
    
    if (method == "cmaes") {
      sim_out$message <- out$message
      sim_out$convergence <- out$convergence
    }
    
    class(sim_out) <- "rings3_calibration_result"
    return(sim_out)
  }
}

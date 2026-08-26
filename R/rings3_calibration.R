#' Calibrate RINGS3 Wood Formation Model
#' 
#' Calibrates the RINGS3 model using CMA-ES or bootstrap methods.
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
#' @param tr_obs Numeric vector, matrix, or data frame containing one or more
#'   observed tree-ring chronologies.
#' @param tr_ind Character scalar or vector. Tree-ring indices used for
#'  calibration (default: \code{"mxd"}). Must match the simulated tree-ring
#'  indices: \code{"trw"}, \code{"mxd"}, \code{"mnd"}, \code{"meanden"},
#'  or \code{"wmass"}.
#' @param stat Character. Evaluation metric used to assess model performance.
#'  Must be one of \code{"r"} (Pearson correlation coefficient),
#'  \code{"rmse"} (root mean square error), or \code{"kge"} (Kling-Gupta
#'  efficiency; Gupta et al., 2009; Tang et al., 2021).
#'  Default is \code{"rmse"}. \code{stat = "all"} is not allowed in
#'  calibration mode.
#' @param normalize Logical. Whether performance metrics are calculated using
#'   normalized observed and simulated data (default: \code{TRUE}).
#' @param gr_coupling Logical. Whether to couple RINGS3 growth rates with
#'  VSM output.
#' @param full_rate Logical. Whether to fully couple VSM growth rates. If
#'  \code{TRUE}, the model uses VSM-simulated radial growth rate to drive 
#'  both radial growth and cell wall thickening in RINGS3. 
#'  If \code{FALSE}, the model uses only the VSM-simulated radial growth rate 
#'  while retaining the temperature-dependent cell wall thickening rate from 
#'  the original RINGS3 model.
#' @param vsm_out A single object of class \code{"vsm_out"} used for 
#'  coupling (required if \code{gr_coupling = TRUE}).
#' @param coupling_method Character. Coupling method: \code{"nonlinear"} 
#'  (default) or \code{"linear"}. See \code{\link{vsm2rings3_growth_rate}}.
#' @param vsm_dormancy Logical. Whether to use cambial dormancy derived from
#'  VSM output (default: \code{FALSE}).
#' @param vsm_dormancy_use Character. Start-day definition for VSM-simulated 
#'  cambial dormancy. Must be either \code{"sday"} (default) or \code{"fday"}.
#' @param nfi Numeric. The number of radial files to be simulated 
#'  (default: \code{1}).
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
#' @return A list containing calibrated RINGS3 outputs:
#' \itemize{
#'   \item \code{best_paras}: Best parameter sets.
#'   \item \code{best_stat}: Performance statistics.
#'   \item \code{best_inx}: Simulated tree-ring indices.
#'   \item \code{best_sim}: Simulation outputs. 
#'   See details in \code{\link{rings3R}}.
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
#' # Read the standard RINGS3 parameter file in CSV format
#' file_path <- system.file("extdata", "RINGS3_parameter_sheet.csv", package = "virtualRings")
#' rings3_param <- read.csv(file_path)
#' 
#' # Load the Tornetrask daily climate data
#' data(tornclim)
#' 
#' # Build climate input
#' torn_clim_input <- build_climate_input(Temp = tornclim$Temp, 
#'                                       phi = tornclim$phi, 
#'                                       syear = 1950, 
#'                                       eyear = 2004)
#'                                   
#' # Load the Tornetrask tree-ring chronologies
#' data(torncrn)
#' torncrn_mxd_input <- torncrn[torncrn$Year %in% 1950:2004, "mxd", drop = FALSE]
#' 
#' ## Bootstrap calibration using rmse
#' param_input_boot <- build_parameter(rings3_param, method = "boot", nboot = 200)
#' 
#' # Run calibration
#' rings3_ori_cali_mxd_boot <- rings3_calibration(clim = torn_clim_input, 
#'                                                parameters = param_input_boot,
#'                                                method = "boot", 
#'                                                tr_obs = torncrn_mxd_input,
#'                                                tr_ind = "mxd", 
#'                                                normalize = TRUE, 
#'                                                gr_coupling = FALSE, 
#'                                                vsm_dormancy = FALSE, 
#'                                                nfi = 1, 
#'                                                nbest = 10)
#'                                           
#' # Plot calibration results
#' plot_calibration(rings3_ori_cali_mxd_boot)
#'                                                     
#' # Plot calibration results
#' plot_calibration(rings3_ori_cali_mxd_trw_cmaes)   
#' \dontrun{
#' ## CMA-ES calibration of RINGS3 fully coupled with VSM using Pearson's r
#' data(tornvsm)
#' param_input_cmaes <- build_parameter(rings3_param, method = "cmaes")
#' 
#' rings3_vsm_full_cali_mxd_cmaes <- rings3_calibration(clim = torn_clim_input, 
#'                                   parameters = param_input_cmaes,
#'                                   method = "cmaes", 
#'                                   tr_obs = torncrn_mxd_input,
#'                                   tr_ind = "mxd", 
#'                                   normalize = TRUE, 
#'                                   gr_coupling = TRUE, 
#'                                   full_rate = TRUE,
#'                                   vsm_out = tornvsm, 
#'                                   coupling_method = "nonlinear", 
#'                                   vsm_dormancy = TRUE, 
#'                                   vsm_dormancy_use = "sday",
#'                                   nfi = 1, 
#'                                   nbest = 10,
#'                                   stat = "r",
#'                                   cmaes_controls = list(sigma=2, mu=NULL,
#'                                   lambda=20, maxit=50,
#'                                   scale_factor=10, stoptol= 0.1))
#'                                   
#' # Plot calibration results
#' plot_calibration(rings3_vsm_full_cali_mxd_cmaes)        
#' 
#' ## CMA-ES calibration of the original RINGS3 based on both MXD and TRW
#' torncrn_input <- torncrn[torncrn$Year %in% 1950: 2004, c("trw", "mxd"), drop = FALSE]
#' 
#' rings3_ori_cali_mxd_trw_cmaes <- rings3_calibration(clim = torn_clim_input, 
#'                                                     parameters = param_input_cmaes,
#'                                                     method = "cmaes", 
#'                                                     tr_obs = torncrn_input,
#'                                                     tr_ind = c("mxd", "trw"), 
#'                                                     normalize = TRUE, 
#'                                                     nfi = 1, 
#'                                                     nbest = 10,
#'                                                     stat = "r",
#'                                                     cmaes_controls = list(sigma=2, mu=NULL,
#'                                                     lambda=20, maxit=50,
#'                                                     scale_factor=10, stoptol= 0.1))
#' }
#' 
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

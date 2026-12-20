#' Calibrate the Vaganov-Shashkin Cambial Growth Model (VSM) 
#'
#' Calibrates the VSM model using CMA-ES or Monte Carlo random sampling.
#' CMA-ES is described by Hansen and Ostermeier (2001) and adapted from
#' the implementation by Van der Meersch et al. (2023).
#'
#' @param clim A list of climate inputs returned from 
#'  \code{\link{build_climate_input}}.
#' @param parameters A parameter list returned from
#'  \code{\link{build_parameter}} using either \code{method = "mc"} or 
#'  \code{method = "cmaes"}.
#' @param method Character. Calibration method:
#'  \code{"cmaes"} or \code{"mc"}.
#' @param tr_obs Numeric vector, matrix, or data frame containing one or more
#' observed tree-ring chronologies. With more than one column, column names
#' must match \code{tr_ind}. NA values are allowed (e.g., years withheld for
#' validation); metrics are computed only over years where both simulated and
#' observed values are available. 
#' @param tr_ind Character. Tree-ring index or indices used for calibration
#'  (default: \code{"trw"}). One or both of \code{"trw"} and \code{"trws"}.
#' @param stat Character. Evaluation metric used to assess model performance.
#'  Must be one of \code{"r"} (Pearson correlation coefficient),
#'  \code{"rmse"} (root mean square error), or \code{"kge"} (Kling-Gupta
#'  efficiency, Gupta et al. (2009) and Tang et al., (2021)). 
#'  Default is \code{"rmse"}. \code{stat = "all"} is not allowed in
#'  calibration mode.
#' @param nbest Integer (>= 1). Number of best simulations to return (default: \code{100}).
#' @param cmaes_controls A list of CMA-ES control parameters:
#' \itemize{
##'   \item \code{sigma} (default 2): Initial step size on the scaled parameter
#'   space (0 to \code{scale_factor}).
#'   \item \code{mu} (default NULL): Number of best candidates used to update
#'   the search distribution in each generation (default: \code{lambda / 2}).
#'   \item \code{lambda} (default NULL): Population size, i.e., the number of
#'   parameter sets evaluated in each generation (default:
#'   \code{4 + floor(3 * log(N))}, with N the number of calibrated parameters).
#'   Setting it to a multiple of the number of parallel workers uses them
#'   efficiently.
#'   \item \code{maxit} (default 500): Maximum number of generations.
#'   \item \code{scale_factor} (default 10): Upper bound of the scaled
#'   parameter space.
#'   \item \code{stoptol} (default NULL): Convergence tolerance as a fraction of
#'   each parameter range. The calibration stops when, for all calibrated
#'   parameters, the range of values within a generation is smaller than
#'   \code{stoptol}. If \code{NULL}, the calibration runs until \code{maxit}.
#'   Parameters with little influence on model performance may not converge,
#'   so fixing them beforehand (e.g., based on Morris screening) helps this
#'   criterion to be reached.
#' }
#'
#' @return A list containing calibrated VSM outputs:
#' \itemize{
#'   \item \code{best_paras}: Best parameter sets.
#'   \item \code{best_stat}: Performance statistics (r, rmse, kge) for each
#'   tree-ring index in \code{tr_ind}, computed over years with non-NA observations.
#'   \item \code{best_inx}: Simulated tree-ring indices.
#'   \item \code{best_sim}: Simulation outputs. 
#'   See details in \code{\link{vsmR}}.
#'   \item \code{tr_obs}: Observed tree-ring chronology.
#'   \item \code{startYear}: Start year.
#'   \item \code{endYear}: End year.
#'   \item \code{cali_method}: Calibration method used.
#'   \item \code{runtime}: Execution time.
#'   \item \code{tr_ind}: Tree-ring indices used for calibration.
#'   \item \code{cali_stat}: Evaluation metric used for calibration.
#'   \item \code{message}, \code{convergence}: CMA-ES messages and convergence status (CMA-ES only).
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
#' wmcrn_input <- wmcrn[wmcrn$Year %in% 1956:1977, "trw", drop = FALSE]
#' 
#' \donttest{
#' set.seed(123)
#' # Small values of n_sets, lambda, and maxit are used for a quick example.
#' # Use larger values in practice (e.g., n_sets = 1000 for Monte Carlo
#' # sampling, maxit = 500 for CMA-ES).
#' ## Monte Carlo calibration using rmse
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
#' # Plot calibration results
#' plot_calibration(vsm_calibration_mc)
#' }
#' 
#' \donttest{
#' set.seed(123)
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
  if (!inherits(parameters, c("mc_par_input", "cmaes_par_input"))) {
    stop("Input 'parameters' must be a 'mc_par_input' or 'cmaes_par_input' object.")
  }  
  if (!method %in% c("cmaes", "mc")) {
    stop("Method must be 'cmaes' or 'mc'.")
  }
  
  # stat
  stat <- match.arg(stat, c("rmse", "r", "kge"))
  
  Temp <- clim$Temp
  Prec <- clim$Prec
  phi <- clim$phi
  syear <- clim$syear
  eyear <- clim$eyear
  
  # NULL tr_obs?
  if (is.null(tr_obs)) {
    stop("Input 'tr_obs' must not be NULL.")
  }
  
  if (length(tr_ind) > 1) {
    message("The metric values for ", paste(tr_ind, collapse = " and "), " are averaged.")
  }
  
  # Format tr_obs as a data frame with columns named by tr_ind
  if (is.vector(tr_obs) || (is.matrix(tr_obs) && ncol(tr_obs) == 1)) { # A vector or a single-column matrix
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
  }else if (is.data.frame(tr_obs) || (is.matrix(tr_obs) && ncol(tr_obs) > 1)) { # A data frame or a multi-column matrix
    tr_obs <- as.data.frame(tr_obs)
    if (nrow(tr_obs) != (eyear - syear + 1)) {
      stop("Length of tree-ring series in 'tr_obs' must equal the simulation period.")
    }
    
    if (ncol(tr_obs) == 1 && length(tr_ind) > 1) {
      # Replicate the single chronology for each tr_ind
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
  
  if (any(colSums(!is.na(tr_obs)) == 0)) {
    stop("A column of 'tr_obs' contains only NA values.")
  }
  
  # tr_ind
  if (!all(tr_ind %in% c("trw", "trws"))) {
    stop("'tr_ind' must be a subset of 'trw' and 'trws' or both for VSM output.")
  }
  
  # Set up parallel workers once for the whole calibration
  if (inherits(future::plan(), "sequential")) {
    oplan <- future::plan(future::multisession, workers = future::availableCores(omit = 1))
    on.exit(future::plan(oplan), add = TRUE)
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
    
    message(paste0(length(out$model_out), " best simulations returned."))
  } else if (method == "mc") {
    # Must be parameter input for Monte Carlo sampling
    if (!inherits(parameters, "mc_par_input")) {
      stop("Parameters must be of class 'mc_par_input'.")
    }
    
    start_time <- Sys.time()
    n_sets <- length(parameters)
    mc_output <- run_vsm_batch(Temp = Temp, 
                               Prec = Prec,
                               phi = phi,
                               syear = syear,
                               eyear = eyear, 
                               parameters = parameters)
    
    end_time <- Sys.time()
    
    # Keep nbest outputs
    mc_output_clean <- mc_output[!sapply(mc_output, function(x) is.null(x) || all(is.na(x)))]
    
    metric_out <- do.call("c", lapply(mc_output_clean, function(x) {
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
    
    # Exclude penalized simulations
    nonpenalty.idx <- which(metric_out < 1e7)
    
    if (length(nonpenalty.idx) > 0) {
      metric_valid <- metric_out[nonpenalty.idx]
      mc_valid <- mc_output_clean[nonpenalty.idx]
      
      # Keep the top nbest of valid output
      nout <- min(length(metric_valid), nbest)
      best.fit.idx <- order(metric_valid)[1:nout]
      
      best.fit <- metric_valid[best.fit.idx]
      best.out <- mc_valid[best.fit.idx]
    } else {
      best.fit <- c()
      best.out <- list()
    }
    
    res <- list(value = best.fit, model_out = best.out)
    out <- (c(res, runtime=round(as.numeric(end_time - start_time, units="secs"),1)))
    
    message(paste0(length(out$model_out), " best simulations returned from a total of ", n_sets, " Monte Carlo runs."))
    
  }else{
    stop("Unsupported calibration method. Use 'mc' or 'cmaes'.")
  }
  
  if(length(out$model_out) == 0){
    stop("Increase number of iterations.")
  }else{
    ## Re-organize output
    # Best parameters
    best_para <- do.call(cbind, lapply(out$model_out, function(x){
      unlist(x[names(x) == "parameters"])
    }))
    
    # Best stats for each tr_ind
    best_stat <- lapply(out$model_out, function(x) {
      out_list <- list()
      
      # Loop over parameters
      for (ind in tr_ind) {
        out_list[[ind]] <- sim_vs_obs(sim = x,
                                      tr_obs = tr_obs[, ind, drop = FALSE], 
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

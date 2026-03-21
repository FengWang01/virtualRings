#' Calibrate the Vaganov-Shashkin (VSM) Cambial Growth Model
#' 
#' Calibrate the VSM Model using CMA-ES or random bootstrapping resampling.
#' 
#' @param clim A list of input climate data returned from \code{\link{build_climate_input}}.
#' @param parameters A full list returned from \code{\link{build_climate_input}} 
#' (with \code{calibration_method = "boot"} or \code{calibration_method = "cmaes"}).
#' @param method Character. Calibration method, either \code{"cmaes"} or \code{"boot"}.
#' @param tr_obs Numeric vector, matrix or data frame. A vector, matrix or a data frame 
#' containing one or multiple columns of tree-ring parameter chronologies to be evaluated. 
#' @param tr_ind Character. Type of tree-ring indices to be used for CMA-ES calibration  (default: \code{"trw"}). 
#' Must be in accordance with the simulated tree-ring parameters by VSM (\code{"trw"} or \code{"trws"}).
#' @param stat Character. Statistic metrics used to assess the performance of simulated tree rings (for calibration). 
#' Must be one of \code{"r"}, \code{"rmse"}, or \code{"kge"} (default: \code{"rmse"}). 
#' See details in \code{\link{sim_vs_obs}. \code{stat} cannot be 'all'.
#' @param nbest Numeric. The number of the "best" matches to be returned.
#' @param cmaes_controls A list of control parameters for CMA-ES calibration, 
#' including \code{sigma} (default: \code{2}), \code{mu} (default: \code{NULL}), 
#' \code{lambda} (default: \code{NULL}), \code{maxit} (default: \code{500}), 
#' \code{scale_factor} (default: \code{10}, and \code{stoptol} (default: \code{NULL}.).
#'  
#' @return A list containing the calibrated VSM simulation output:
#' \itemize{
#'   \item{\code{best_paras}: Best parameters.}
#'   \item{\code{best_stat}: Best statistics including RMSE and Pearson's r.}
#'   \item{\code{best_inx}: Best simulated trw and trws series.}
#'   \item{\code{best_sim}: A list of key outputs of best simulations. 
#'   See \code{\link{run_vsm_boot}} with \code{return_all = FALSE} for details.}
#'   \item{\code{tr_obs}: Observed tree-ring chronology.}
#'   \item{\code{startYear}: Start year of simulation.}
#'   \item{\code{endyear}: End year of simulation.}
#'   \item{\code{cali_method}: Calibration method.}
#'   \item{\code{runtime}: Calibration runtime.}
#' }
#' @examples
#' # Build climate input and parameter lists
#  # input_climate <- build_climate_input(Temp = Temp, Prec = Prec, phi = phi, 
#'     syear = syear, eyear = eyear, filter_Temp = FALSE)
#' 
#' # Parameters for CMA-ES
#' # parameters <- build_parameter(param, method = "cmaes")    
#' 
#' # Parameters for bootstrapping 
#' # parameters <- build_parameter(param, method = "boot", nboot = 10000)
#'     
#' # Calibrate the VSM model using trw and the CMA-ES method
#' # vsm_cali <- vsm_calibration(clim = input_climate, tr_obs = tr_obs, tr_ind = "trw", method = "cmaes", 
#'  parameters = parameters, nbest = 100, cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, maxit=1000, scale_factor = 10))
#' 
#' # Calibrate the VSM model using kge method, trws and the bootstrapping method 
#' # vsm_cali <- vsm_calibration(clim = input_climate, tr_obs = tr_obs, tr_ind = "trws", 
#'  method = "boot", stat = "kge", parameters = parameters, nbest = 100)
#'  
#' @export

vsm_calibration <- function(clim, parameters, method = "cmaes", tr_obs, tr_ind = "trw", 
                            nbest = 100, stat = "rmse",  
                            cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, maxit=500, 
                                                  scale_factor=10, stoptol = NULL)) {

  # Error checks
  if (class(clim) != "clim_input") {
    stop("Input 'clim' must be a 'clim_input' object.")
  }
  if (!class(parameters) %in% c("bootstrap_par_input", "cmaes_par_input")) {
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
    message("Each metrics for ", paste(tr_ind, collapse = " and "), " are averaged.")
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
      message("The only one tree-ring chronology is used to calibrate ",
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
      message(paste0("The only one tree-ring chronology is used to evaluate ", 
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
    if (class(parameters) != "cmaes_par_input") {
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
    if (class(parameters) != "bootstrap_par_input") {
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
    for (i in 1:100) {
      print(boot_output_clean[[i]]$trw)
      print(i)
    }
    x = boot_output_clean[[81]]
    sim$trw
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

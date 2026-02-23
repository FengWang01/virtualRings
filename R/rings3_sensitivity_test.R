#' Sensitivity test of the RINGS3 Cambial Growth Model
#' 
#' Run sensitivity test to determine parameters that RINGS3 more sensitive to.
#' 
#' @param clim A list of input climate data returned from \code{\link{build_climate_input}}.
#' @param parameters A full list returned from \code{\link{build_climate_input}} (calibration_method = "stest")}.
#' @param tr_obs Numeric vector or data frame. A vector of one standardized tree-ring width chronology.
#' @param tr_ind Character. Type of tree-ring indices to be used for sensitivity test (default: \code{"mxd"}). 
#' Must be in accordance with the simulated tree-ring parameters by RINGS3  
#' (\code{"trw"}, \code{"mxd"}, \code{"mnd"}, \code{"meanden"}, or \code{"wmass"}).
#' @param normalize Logical. Whether the metrics are calculated based on normalized data (default: \code{TRUE})?
#' @param test_model_par Character vector or \code{NULL}. Parameters for sensitivity test.
#' If \code{NULL} (default), all parameters in \code{parameters} will be tested. Otherwise, use a subset of parameters in \code{parameters}.
#' @param gr_coupling Logical. Whether calculate growth rate coupled with VSM?
#' @param vsm_out A list containing the output of a single VSM run (a 'vsm_out' object).
#' @param coupling_method Method for coupling, either \code{"linear"} or \code{"nonlinear"}. See details in \code{vsm2rings3_growth_rate()}.
#' @param vsm_dormancy Logical. Whether or not using cambial dormancy status from VSM output (default: \code{FALSE})?
#' 
#' @return A list containing Pearson's r and RMSE for sensitivity test on different parameters.
#' @examples
#' # Run sensitivity test on all the parameters that are not fixed, using non-normalized data.
#' # sens_test <- rings_sens_test(clim, parameters ,tr_obs, tr_ind = "mxd", normalize = FALSE)
#'  
#' # Run sensitivity test using growth rates coupled with VSM and cambial dormancy status fron VSM
#' # sens_test <- rings_sens_test(clim, parameters ,tr_obs, gr_coupling = TRUE,
#'                               vsm_out = vsm_out, coupling_method = c("nonlinear"),
#'                               vsm_dormancy = TRUE)
#' @export

rings3_sens_test <- function(clim, parameters, tr_obs, tr_ind = "mxd", normalize = TRUE, test_model_par = NULL,
                            gr_coupling = FALSE, vsm_out = NULL, coupling_method = NULL,
                            vsm_dormancy = FALSE) {
  
  # Error checks
  if (class(clim) != "clim_input") {
    stop("'clim' must be of class 'clim_input'.")
  }
  if (class(parameters) != "sensitivity_par_input") {
    stop("Parameters must be of class 'sensitivity_par_input'.")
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
    if (nrow(tr_obs) != (eyear - syear + 1)) {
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

  if (is.null(test_model_par)){
    test_model_par <- names(parameters)
  }
  test_model_par_names <- sub("^[^.]*\\.", "", test_model_par)
  
  if (!all(test_model_par %in% names(parameters))) {
    stop("test_model_par must be a subset of names in parameters.")
  }
  
  if (gr_coupling | vsm_dormancy) {
    # Is there vsm_out?
    if (is.null(vsm_out)) {
      stop("The input vsm_out must be defined if gr_coupling is TRUE.")
    }
    
    # Is the vsm_out a "vsm_out" object?
    if (class(vsm_out) != "vsm_out") {
      stop("The input vsm_out must be a 'vsm_out' object.")
    }
    
    # Do the start and end years match RINGS3?
    if (vsm_out$startYear != syear | vsm_out$endYear != eyear) {
      stop("Start and end years in the input 'vsm_out' object must match with simulation ranges for RINGS3.")
    }
    
    if(!coupling_method %in% c("linear", "nonlinear")){
      message("'coupling_method' is not provided if gr_coupling or vsm_dormancy is TRUE. So, the 'nonlinear' method is used.")
      coupling_method <- "nonlinear"
    }
  }

  # Run RINGS3
  parameters_sub <- parameters[test_model_par]
  
  res <- lapply(parameters_sub, function(par) {
    run_rings3_boot(Temp = Temp, phi = phi, syear = syear, eyear = eyear,
                    parameters = par, gr_coupling = gr_coupling, vsm_out = vsm_out,
                    coupling_method = coupling_method,
                    vsm_dormancy = vsm_dormancy, return_all = FALSE, 
                    control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                   density_diagnostic = FALSE))
  })

  stat_res <- lapply(c(1:length(test_model_par)), function(k) {
    # remove invalid simulation
    vsm_k <- res[[k]][!sapply(res[[k]], function(x) is.null(x) || all(is.na(x)))]
    #test_model_par_names_k <- test_model_par[k]
    vsm_sim_k <- do.call("rbind", lapply(vsm_k, function(x) {
      metric_vals <- sim_vs_obs(
        sim = x,
        tr_obs = tr_obs,
        tr_ind = tr_ind,
        normalize = TRUE,
        stat = "all", 
        message = FALSE,
        discard_identical_value = FALSE
      )
      
      if (length(metric_vals) == 1) {
        metric_vals = c(r = NA, rmse = NA, kge = NA)
      }
      # Extract the tested parameter value
      par_val <- x[["parameters"]][[test_model_par_names[k]]]
      
      return(data.frame(
        value = par_val,
        r = metric_vals[["r"]],
        rmse = metric_vals[["rmse"]],
        kge = metric_vals[["kge"]],
        param = test_model_par_names[k]
      ))
    }))
    
    colnames(vsm_sim_k) <- c("value", "r", "rmse", "kge", "param")
    
    return(vsm_sim_k)
  })

  names(stat_res) <- test_model_par
  class(stat_res) <- "vsm_sensitivity_test"
  return(stat_res)
}

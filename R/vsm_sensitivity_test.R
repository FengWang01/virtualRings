#' Sensitivity test of the Vaganov-Shashkin (VSM) Cambial Growth Model
#' 
#' Run sensitivity test to determine parameters that VSM is more sensitive to.
#' 
#' @param clim A list of input climate data returned from \code{build_climate_input()}.
#' @param parameters A full list returned from \code{\link{build_climate_input}} (with \code{calibration_method = "stest"}).
#' @param tr_obs Numeric vector, matrix, or data frame containing
#' observed tree-ring chronologies.
#' @param tr_ind Character. Type of tree-ring indices to be used for sensitivity test (default: \code{"trw"}). 
#' Must be in accordance with the simulated tree-ring parameters by VSM (\code{"trw"} or \code{"trws"}).
#' @param test_model_par Character vector or \code{NULL}. Parameters for sensitivity test. 
#' If \code{NULL} (default), all parameters in \code{parameters} will be tested. Otherwise, use a subset of parameters in \code{parameters}.
#' 
#' @return A list containing Pearson's r, Root Mean Square Error, and Kling-Gupta Efficiency (see) for sensitivity test on different parameters.
#' @examples
#' # Build climate input
#' # input_climate <- build_climate_input(
#' #   Temp = wmclim$Temp, 
#' #   Prec = wmclim$Prec, 
#' #   phi = wmclim$phi, 
#' #   syear = 1956, 
#' #   eyear = 1977
#' # )
#' 
#' # For sensitivity test with a uniform sampling space
#' # parameters <- build_parameter(param, method = "stest", s_points = 10)
#' 
#' # Run sensitivity test on all the parameters that are not fixed
#' # sens_test <- vsm_sens_test(input_climate, 
#' #                            parameters, tr_obs, tr_ind = "trw")
#'  
#' @export

vsm_sens_test <- function(clim, parameters, tr_obs, tr_ind = "trw", test_model_par = NULL) {
  
  # Error checks
  if (!inherits(clim, "clim_input")) {
    stop("'clim' must be of class 'clim_input'.")
  }
  
  if (!inherits(parameters, "sensitivity_par_input")) {
    stop("'parameters' must be of class 'sensitivity_par_input'.")
  }
  
  if (!"Prec" %in% names(clim)) {
    stop("Prec must be included in 'clim' in order to run vsm sensitivity test.")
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
  
  # Run VSM
  parameters_sub <- parameters[test_model_par]
  
  res <- lapply(parameters_sub, function(par) {
    # Remove some large matrices in the output which are less useful...
    run_vsm_boot(Temp, Prec, phi, syear, eyear, parameters = par)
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
        message = FALSE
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

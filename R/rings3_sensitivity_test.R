#' Sensitivity Test of the RINGS3 Wood Formation Model
#'
#' Runs a sensitivity test to identify RINGS3 parameters to which model
#' performance is sensitive.
#'
#' @param clim A list of climate inputs returned from 
#'  \code{\link{build_climate_input}}.
#' @param parameters A parameter list returned from
#'  \code{\link{build_parameter}} using \code{method = "stest"}.
#' @param tr_obs Numeric vector, matrix, or data frame containing one or more
#'   observed tree-ring chronologies. NA values are not allowed.
#' @param tr_ind Character scalar or vector. Tree-ring indices used for
#'  sensitivity test (default: \code{"mxd"}). Must match the simulated tree-ring
#'  indices: \code{"trw"}, \code{"mxd"}, \code{"mnd"}, \code{"meanden"},
#'  or \code{"wmass"}.
#' @param normalize Logical. Whether performance metrics are calculated using
#'   normalized observed and simulated data (default: \code{TRUE}).
#' @param test_model_par Character vector or \code{NULL}. Parameters included
#'   in the sensitivity test. If \code{NULL} (default), all non-fixed
#'   parameters in \code{parameters} are tested. Otherwise, a subset of
#'   parameters can be specified, e.g., \code{c("Ea", "Eaw")}.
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
#'
#' @return A list containing Pearson's r, root mean square error (RMSE), and
#'   Kling-Gupta efficiency (KGE; Gupta et al. (2009) and Tang et al., (2021)) 
#'   from sensitivity tests of different parameters. 
#'
#' @references
#' \insertRef{gupta2009}{virtualRings}
#' 
#' \insertRef{tang2021}{virtualRings}
#' 
#' @examples
#' # Read the standard RINGS3 parameter file in CSV format
#' file_path <- system.file("extdata", "RINGS3_parameter_sheet.csv", package = "virtualRings")
#' rings3_param <- read.csv(file_path)
#'
#' # Build parameters for sensitivity test
#' param_input_stest <- build_parameter(rings3_param, method = "stest", s_points = 10)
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
#' # Run sensitivity test of the original RINGS3 all non-fixed parameters
#' rings3_ori_sens_test <- rings3_sens_test(clim = torn_clim_input, 
#'                                         parameters = param_input_stest, 
#'                                         tr_obs = torncrn_mxd_input, 
#'                                         tr_ind = "mxd", 
#'                                         normalize = TRUE)
#'                                         
#' # Visualize results
#' plot_sens_test(rings3_ori_sens_test)
#' 
#' \dontrun{
#' # Sensitivity test of RINGS3 fully coupled with VSM all non-fixed parameters
#' data(tornvsm)
#' rings3_vsm_full_sens_test <- rings3_sens_test(clim = torn_clim_input, 
#'                                               parameters = param_input_stest, 
#'                                               tr_obs = torncrn_mxd_input,  
#'                                               tr_ind = "mxd", 
#'                                               gr_coupling = TRUE,
#'                                               full_rate = TRUE,
#'                                               vsm_out = tornvsm,
#'                                               normalize = TRUE,
#'                                               coupling_method = "nonlinear",
#'                                               vsm_dormancy = TRUE,
#'                                               vsm_dormancy_use = "sday")
#'                                              
#' # Visualize results
#' plot_sens_test(rings3_vsm_full_sens_test)
#' }
#' 
#' @export

rings3_sens_test <- function(clim, parameters, tr_obs, tr_ind = "mxd", normalize = TRUE, test_model_par = NULL,
                             gr_coupling = FALSE, vsm_out = NULL, coupling_method = NULL,
                             full_rate = TRUE, vsm_dormancy = FALSE, vsm_dormancy_use = "sday") {
  
  # Error checks
  if (!inherits(clim, "clim_input")) {
    stop("'clim' must be of class 'clim_input'.")
  }
  if (!inherits(parameters, "sensitivity_par_input")) {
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
      # Replicate the single chronology for each tr_ind
      tr_obs <- as.data.frame(matrix(rep(tr_obs, length(tr_ind)), 
                                     byrow = FALSE, ncol = length(tr_ind)))
      colnames(tr_obs) <- tr_ind
      message("The only one tree-ring chronology is used to evaluate ",
              paste(tr_ind, collapse = " and "), ".")
    }
  }else if (is.data.frame(tr_obs)) {
    if (nrow(tr_obs) != (eyear - syear + 1)) {
      stop("Length of tree-ring series in 'tr_obs' must equal the  simulation period.")
    }
    
    if (ncol(tr_obs) == 1 && length(tr_ind) > 1) {
      # Replicate the single chronology for each tr_ind
      tr_obs <- as.data.frame(matrix(rep(tr_obs[,1], each = length(tr_ind)), byrow = T, ncol = length(tr_ind)))
      colnames(tr_obs) <- tr_ind
      message("The only one tree-ring chronology is used to evaluate ",
              paste(tr_ind, collapse = " and "), ".")
      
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
  
  if (is.null(test_model_par)) {
    test_model_par <- names(parameters)
  } else {
    test_model_par <- paste0("test.", sub("^test\\.", "", test_model_par))
  }
  
  test_model_par_names <- sub("^[^.]*\\.", "", test_model_par)
  
  if (!all(test_model_par %in% names(parameters))) {
    stop("test_model_par must be names of non-fixed parameters.")
  }
  
  if (gr_coupling || vsm_dormancy) {
    # Is there vsm_out?
    if (is.null(vsm_out)) {
      stop("The input vsm_out must be defined if gr_coupling or vsm_dormancy is TRUE.")
    }
    
    # Is the vsm_out a "vsm_out" object?
    if (!inherits(vsm_out, "vsm_out")) {
      stop("The input vsm_out must be a 'vsm_out' object.")
    }
    
    # Do the start and end years match RINGS3?
    if (vsm_out$startYear != syear | vsm_out$endYear != eyear) {
      stop("Start and end years in the input 'vsm_out' object must match with simulation ranges for RINGS3.")
    }
    
    if (is.null(coupling_method) || !coupling_method %in% c("linear", "nonlinear")) {
      message("'coupling_method' is not provided if gr_coupling or vsm_dormancy is TRUE. So, the 'nonlinear' method is used.")
      coupling_method <- "nonlinear"
    }
  }
  
  # Run RINGS3
  parameters_sub <- parameters[test_model_par]
  
  res <- lapply(parameters_sub, function(par) {
    run_rings3_batch(Temp = Temp, phi = phi, syear = syear, eyear = eyear,
                     parameters = par, gr_coupling = gr_coupling, vsm_out = vsm_out,
                     coupling_method = coupling_method,
                     full_rate = full_rate,
                     vsm_dormancy = vsm_dormancy, 
                     vsm_dormancy_use = vsm_dormancy_use,
                     return_all = FALSE, 
                     control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                    density_diagnostic = FALSE))
  })
  
  stat_res <- lapply(c(1:length(test_model_par)), function(k) {
    # remove invalid simulations
    rings3_k <- res[[k]][!sapply(
      res[[k]],
      function(x) is.null(x) || all(is.na(x))
    )]
    
    if (length(rings3_k) == 0) {
      warning(
        "All RINGS3 simulations failed for parameter: ",
        test_model_par_names[k]
      )
      return(NULL)
    }
    #test_model_par_names_k <- test_model_par[k]
    rings3_sim_k <- do.call("rbind", lapply(rings3_k, function(x) {
      metric_vals <- sim_vs_obs(
        sim = x,
        tr_obs = tr_obs,
        tr_ind = tr_ind,
        normalize = normalize,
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
    
    colnames(rings3_sim_k) <- c("value", "r", "rmse", "kge", "param")
    
    return(rings3_sim_k)
  })
  
  names(stat_res) <- test_model_par
  class(stat_res) <- "rings3_sensitivity_test"
  return(stat_res)
}

#' Sensitivity Test of the RINGS3 Wood Formation Model
#'
#' Runs a sensitivity test to identify RINGS3 parameters to which model
#' performance or simulated tree-ring indices are sensitive, using either a
#' local one-at-a-time (OAT) test or the Morris global screening method.
#'
#' @param clim A list of climate inputs returned from 
#'  \code{\link{build_climate_input}}.
#' @param parameters A parameter list returned from
#'  \code{\link{build_parameter}} using \code{method = "oat"} or
#'  \code{method = "morris"}.
#' @param tr_obs Numeric vector, matrix, data frame, or \code{NULL} (default)
#'   containing one or more observed tree-ring chronologies. NA values are not
#'   allowed. Required for the OAT test. For Morris screening, it can be
#'   \code{NULL} if \code{check_median = TRUE}.
#' @param tr_ind Character scalar or vector. Tree-ring indices used for
#'  sensitivity test (default: \code{"mxd"}). Must match the simulated tree-ring
#'  indices: \code{"trw"}, \code{"mxd"}, \code{"mnd"}, \code{"meanden"},
#'  or \code{"wmass"}.
#' @param normalize Logical. Whether performance metrics are calculated using
#'   normalized observed and simulated data (default: \code{TRUE}).
#' @param test_model_par Character vector or \code{NULL}. Parameters included
#'   in the OAT test. If \code{NULL} (default), all non-fixed parameters in
#'   \code{parameters} are tested. Otherwise, a subset of parameters can be
#'   specified, e.g., \code{c("Ea", "Eaw")}. Ignored for Morris screening,
#'   for which parameters are fixed in the parameter sheet instead.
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
#' @param check_median Logical. Whether to also evaluate the sensitivity of
#'   the median of each simulated tree-ring index in \code{tr_ind} over the
#'   simulation period, which does not use \code{tr_obs} (default:
#'   \code{FALSE}). The median is used instead of the mean to be robust to
#'   occasional numerical outliers in single years. Only used for Morris
#'   screening.
#'
#' @details
#' With \code{tr_obs}, model performance is evaluated with Pearson's r, root
#' mean square error (RMSE), and Kling-Gupta efficiency (KGE; Gupta et al.,
#' 2009; Tang et al., 2021) between the simulated and observed chronologies.
#' With \code{check_median = TRUE}, the median of each simulated tree-ring
#' index (e.g., \code{median_mxd}, in the units of the RINGS3 output) is also
#' evaluated.
#'
#' In the OAT test (\code{method = "oat"}), each non-fixed parameter is varied
#' across its bounds while all other parameters are held at their default
#' values. The results thus depend on the default parameter values.
#'
#' In Morris screening (\code{method = "morris"}; Morris, 1991), each
#' trajectory starts from a random point in the parameter space and changes one
#' parameter at a time. The elementary effect of a parameter is the change in
#' the metric divided by the change in the parameter, expressed as a fraction
#' of its range. For each parameter, \code{mu_star} (the mean absolute
#' elementary effect; Campolongo et al., 2007) measures its overall influence,
#' and \code{sigma} (the standard deviation of elementary effects) indicates
#' nonlinear effects or interactions with other parameters. Steps with a failed
#' simulation are skipped, and the number of valid elementary effects is
#' reported as \code{n_ee}. The uncertainty of \code{mu_star} is given by the
#' 20th to 80th percentiles of 1000 bootstrap resamples of the elementary
#' effects.
#'
#' @return For the OAT test, an object of class \code{"rings3_oat"}: a list
#'   with one data frame per tested parameter, containing the parameter values
#'   and the corresponding r, RMSE, and KGE.
#'
#'   For Morris screening, an object of class \code{"rings3_morris"}: a list
#'   containing
#'   \describe{
#'     \item{\code{summary}}{A data frame with \code{n_ee}, \code{mu},
#'     \code{mu_star} with its bootstrap interval (20th to 80th percentiles;
#'     \code{mu_star_lo}, \code{mu_star_hi}), and \code{sigma} for each
#'     parameter and metric.}
#'     \item{\code{ee}}{A data frame of all elementary effects.}
#'     \item{\code{sim}}{A data frame of the metrics for each simulation, with
#'     the trajectory it belongs to.}
#'   }
#'
#' @references
#' \insertRef{gupta2009}{virtualRings}
#'
#' \insertRef{tang2021}{virtualRings}
#'
#' \insertRef{morris1991}{virtualRings}
#'
#' \insertRef{campolongo2007}{virtualRings}
#'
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
#' \donttest{
#' set.seed(123)
#' # Small values of s_points and n_traj are used for a quick example.
#' # Use larger values in practice (e.g., s_points = 10, n_traj = 50).
#' # Local one-at-a-time sensitivity test of the original RINGS3
#' param_input_oat <- build_parameter(rings3_param, method = "oat", s_points = 3)
#' rings3_oat <- rings3_sens_test(clim = torn_clim_input,
#'                                parameters = param_input_oat,
#'                                tr_obs = torncrn_mxd_input,
#'                                tr_ind = "mxd",
#'                                normalize = TRUE)
#' plot_sens_test(rings3_oat)
#'
#' # Morris global screening of the original RINGS3: performance against
#' # observed MXD and sensitivity of the simulated median MXD
#' param_input_morris <- build_parameter(rings3_param, method = "morris", n_traj = 4)
#' rings3_morris <- rings3_sens_test(clim = torn_clim_input,
#'                                   parameters = param_input_morris,
#'                                   tr_obs = torncrn_mxd_input,
#'                                   tr_ind = "mxd",
#'                                   check_median = TRUE)
#' plot_sens_test(rings3_morris, stat = "r")
#' plot_sens_test(rings3_morris, stat = "median_mxd")
#'
#' # Sensitivity of the simulated medians only, without observations
#' rings3_morris_median <- rings3_sens_test(clim = torn_clim_input,
#'                                          parameters = param_input_morris,
#'                                          tr_ind = c("trw", "mxd", "meanden"),
#'                                          check_median = TRUE)
#' plot_sens_test(rings3_morris_median, stat = "median_trw")
#'
#' # Sensitivity test of RINGS3 fully coupled with VSM all non-fixed parameters
#' data(tornvsm)
#' rings3_vsm_full_oat <- rings3_sens_test(clim = torn_clim_input,
#'                                         parameters = param_input_oat,
#'                                         tr_obs = torncrn_mxd_input,
#'                                         tr_ind = "mxd",
#'                                         gr_coupling = TRUE,
#'                                         full_rate = TRUE,
#'                                         vsm_out = tornvsm,
#'                                         normalize = TRUE,
#'                                         coupling_method = "nonlinear",
#'                                         vsm_dormancy = TRUE,
#'                                         vsm_dormancy_use = "sday")
#' plot_sens_test(rings3_vsm_full_oat)
#' }
#' 
#' @export

rings3_sens_test <- function(clim, parameters, tr_obs = NULL, tr_ind = "mxd", normalize = TRUE, test_model_par = NULL,
                             gr_coupling = FALSE, vsm_out = NULL, coupling_method = NULL,
                             full_rate = TRUE, vsm_dormancy = FALSE, vsm_dormancy_use = "sday",
                             check_median = FALSE){
  # Error checks
  if (!inherits(clim, "clim_input")) {
    stop("'clim' must be of class 'clim_input'.")
  }
  
  if (!inherits(parameters, c("oat_par_input", "morris_par_input"))) {
    stop("'parameters' must be of class 'oat_par_input' or 'morris_par_input'.")
  }
  
  if (is.null(tr_obs) && inherits(parameters, "oat_par_input")) {
    stop("'tr_obs' must be provided for the OAT test.")
  }
  
  if (inherits(parameters, "morris_par_input") && is.null(tr_obs) && !check_median) {
    stop("For Morris screening, provide 'tr_obs' and/or set 'check_median = TRUE'.")
  }

  Temp <- clim$Temp
  phi <- clim$phi
  syear <- clim$syear
  eyear <- clim$eyear
  
  if (!is.null(tr_obs)) {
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
  
  # Morris screening
  if (inherits(parameters, "morris_par_input")) {
    
    if (!is.null(test_model_par)) {
      warning("'test_model_par' is ignored for Morris screening. ",
              "Fix parameters in the parameter sheet instead.")
    }
    
    # Run all trajectories in a single batch
    res <- run_rings3_batch(Temp = Temp, phi = phi, syear = syear, eyear = eyear,
                            parameters = unlist(unclass(parameters), recursive = FALSE),
                            gr_coupling = gr_coupling, vsm_out = vsm_out,
                            coupling_method = coupling_method,
                            full_rate = full_rate,
                            vsm_dormancy = vsm_dormancy,
                            vsm_dormancy_use = vsm_dormancy_use,
                            return_all = FALSE,
                            control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100,
                                           density_diagnostic = FALSE))
    
    # r, RMSE, and KGE against tr_obs (if provided) and the median of each
    # simulated tree-ring index over the simulation period (if
    # check_median = TRUE) for each simulation; NA for failed simulations
    stat_df <- do.call(rbind, lapply(res, function(x) {
      out <- NULL
      if (!is.null(tr_obs)) {
        metric_vals <- sim_vs_obs(sim = x, tr_obs = tr_obs, tr_ind = tr_ind,
                                  normalize = normalize, stat = "all", message = FALSE)
        if (length(metric_vals) == 1) {
          metric_vals <- c(r = NA, rmse = NA, kge = NA)
        }
        out <- metric_vals
      }
      # Median of each simulated tree-ring index, robust to occasional
      # numerical outliers in single years
      if (check_median) {
        if (is.list(x)) {
          medians <- sapply(tr_ind, function(i) stats::median(x[[i]], na.rm = TRUE))
        } else {
          medians <- rep(NA, length(tr_ind))
        }
        names(medians) <- paste0("median_", tr_ind)
        out <- c(out, medians)
      }
      out
    }))
    stat_df <- data.frame(traj = rep(seq_along(parameters), lengths(parameters)), stat_df)
    
    n_failed <- sum(!sapply(res, is.list))
    if (n_failed > 0) {
      message(n_failed, " of ", nrow(stat_df), " RINGS3 simulations failed and were skipped.")
    }
    
    # Elementary effects and their summary statistics
    ee <- morris_ee(parameters, stat_df)
    if (is.null(ee)) {
      warning("No elementary effects could be computed: too many RINGS3 simulations failed.")
      return(NULL)
    }
    
    stat_res <- list(summary = morris_summary(ee, names(attr(parameters, "lower_bnd"))),
                     ee = ee,
                     sim = stat_df)
    class(stat_res) <- "rings3_morris"
    return(stat_res)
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
  
  # Run RINGS3 using OAT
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
  class(stat_res) <- "rings3_oat"
  return(stat_res)
}

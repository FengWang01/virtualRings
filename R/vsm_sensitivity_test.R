#' Sensitivity Test of the Vaganov-Shashkin Cambial Growth Model (VSM)
#' 
#' Runs a sensitivity test to identify VSM parameters to which model
#' performance is sensitive, using either a local one-at-a-time (OAT) test or
#' the Morris global screening method.
#' 
#' @param clim A list of climate inputs returned from 
#'  \code{\link{build_climate_input}}.
#' @param parameters A parameter list returned from
#'  \code{\link{build_parameter}} using \code{method = "oat"} or
#'  \code{method = "morris"}.
#' @param tr_obs Numeric vector, matrix, or data frame containing observed
#'   tree-ring chronologies. NA values are not allowed.
#' @param tr_ind Character. Tree-ring index used for the sensitivity test
#'   (default: \code{"trw"}). Must match the simulated tree-ring index
#'   (\code{"trw"} or \code{"trws"}).
#' @param test_model_par Character vector or \code{NULL}. Parameters included
#'   in the OAT test. If \code{NULL} (default), all non-fixed parameters in
#'   \code{parameters} are tested. Otherwise, a subset of parameters can be
#'   specified, e.g., \code{c("Tf1", "Wf1")}. Ignored for Morris screening,
#'   for which parameters are fixed in the parameter sheet instead. 
#' 
#' @details
#' Model performance is evaluated with Pearson's r, root mean square error
#' (RMSE), and Kling-Gupta efficiency (KGE; Gupta et al., 2009; Tang et al.,
#' 2021) between the normalized simulated and observed chronologies.
#'
#' In the OAT test (\code{method = "oat"}), each non-fixed parameter is varied
#' across its bounds while all other parameters are held at their default
#' values. The results thus depend on the default parameter values.
#'
#' In Morris screening (\code{method = "morris"}; Morris, 1991), each
#' trajectory starts from a random point in the parameter space and changes one
#' parameter at a time. The elementary effect of a parameter is the change in
#' the performance metric divided by the change in the parameter, expressed as
#' a fraction of its range. For each parameter, \code{mu_star} (the mean
#' absolute elementary effect; Campolongo et al., 2007) measures its overall
#' influence, and \code{sigma} (the standard deviation of elementary effects)
#' indicates nonlinear effects or interactions with other parameters. Steps
#' with a failed simulation are skipped, and the number of valid
#' elementary effects is reported as \code{n_ee}. The uncertainty of
#' \code{mu_star} is given by the 20th to 80th percentiles of 1000 bootstrap
#' resamples of the elementary effects.
#'
#' @return For the OAT test, an object of class \code{"vsm_oat"}:
#'   a list with one data frame per tested parameter, containing the parameter
#'   values and the corresponding r, RMSE, and KGE.
#'
#'   For Morris screening, an object of class \code{"vsm_morris"}: a list
#'   containing
#'   \describe{
#'     \item{\code{summary}}{A data frame with \code{n_ee}, \code{mu},
#'     \code{mu_star} with its bootstrap interval (20th to 80th percentiles;
#'     \code{mu_star_lo}, \code{mu_star_hi}), and \code{sigma} for each
#'     parameter and metric.}
#'     \item{\code{ee}}{A data frame of all elementary effects.}
#'     \item{\code{sim}}{A data frame of r, RMSE, and KGE for each simulation,
#'     with the trajectory it belongs to.}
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
#' @examples
#' # Read VSM parameter file from standard excel sheet in ".csv" format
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
#' colnames(wmcrn_input) <- "trws"
#'
#' \donttest{
#' set.seed(123)
#' # Small values of s_points and n_traj are used for a quick example.
#' # Use larger values in practice (e.g., s_points = 10, n_traj = 50).
#' # Local one-at-a-time sensitivity test on all non-fixed parameters
#' param_input_oat <- build_parameter(vsm_param, method = "oat", s_points = 5)
#' vsm_oat <- vsm_sens_test(clim = clim_input,
#'                          parameters = param_input_oat,
#'                          tr_obs = wmcrn_input,
#'                          tr_ind = "trws")
#' plot_sens_test(vsm_oat)
#'
#' # Morris global screening 
#' param_input_morris <- build_parameter(vsm_param, method = "morris", n_traj = 4)
#' vsm_morris <- vsm_sens_test(clim = clim_input,
#'                             parameters = param_input_morris,
#'                             tr_obs = wmcrn_input,
#'                             tr_ind = "trws")
#' plot_sens_test(vsm_morris)
#' }
#'
#' @export

vsm_sens_test <- function(clim, parameters, tr_obs, tr_ind = "trw", test_model_par = NULL) {
  
  # Error checks
  if (!inherits(clim, "clim_input")) {
    stop("'clim' must be of class 'clim_input'.")
  }
  
  if (!inherits(parameters, c("oat_par_input", "morris_par_input"))) {
    stop("'parameters' must be of class 'oat_par_input' or 'morris_par_input'.")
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

  # Morris screening
  if (inherits(parameters, "morris_par_input")) {
    
    if (!is.null(test_model_par)) {
      warning("'test_model_par' is ignored for Morris screening. ",
              "Fix parameters in the parameter sheet instead.")
    }
    
    # Run all trajectories in a single batch
    res <- run_vsm_batch(Temp, Prec, phi, syear, eyear,
                         parameters = unlist(unclass(parameters), recursive = FALSE))
    
    # r, RMSE, and KGE of each simulation; NA for failed simulations
    stat_df <- do.call(rbind, lapply(res, function(x) {
      metric_vals <- sim_vs_obs(sim = x, tr_obs = tr_obs, tr_ind = tr_ind,
                                normalize = TRUE, stat = "all", message = FALSE)
      if (length(metric_vals) == 1) {
        metric_vals <- c(r = NA, rmse = NA, kge = NA)
      }
      metric_vals
    }))
    stat_df <- data.frame(traj = rep(seq_along(parameters), lengths(parameters)), stat_df)
    
    n_failed <- sum(is.na(stat_df$r))
    if (n_failed > 0) {
      message(n_failed, " of ", nrow(stat_df), " VSM simulations failed and were skipped.")
    }
    
    # Elementary effects and their summary statistics
    ee <- morris_ee(parameters, stat_df)
    if (is.null(ee)) {
      warning("No elementary effects could be computed: too many VSM simulations failed.")
      return(NULL)
    }
    
    stat_res <- list(summary = morris_summary(ee, names(attr(parameters, "lower_bnd"))),
                     ee = ee,
                     sim = stat_df)
    class(stat_res) <- "vsm_morris"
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
  
  # Run VSM
  parameters_sub <- parameters[test_model_par]
  
  res <- lapply(parameters_sub, function(par) {
    # Remove some large matrices in the output which are less useful...
    run_vsm_batch(Temp, Prec, phi, syear, eyear, parameters = par)
  })
  
  stat_res <- lapply(c(1:length(test_model_par)), function(k) {
    # remove invalid simulation
    vsm_k <- res[[k]][!sapply(res[[k]], function(x) is.null(x) || all(is.na(x)))]

    if (length(vsm_k) == 0) {
      warning("All VSM simulations failed for parameter: ", test_model_par_names[k])
      return(NULL)
    }
    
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
  class(stat_res) <- "vsm_oat"
  
  return(stat_res)
}

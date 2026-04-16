#' Run RINGS3 Model with Bootstrap
#'
#' Run the RINGS3 process-based tree growth model using bootstrap parameter sets.
#'
#' The RINGS3 model is described in Friend et al. (2022):
#' https://doi.org/10.1038/s41467-022-35451-7.
#'
#' This function is an internal wrapper around \code{run_rings3_boot()}.
#'
#' @param Temp A numeric matrix (366 × number of years) of daily temperature (°C).
#' Leap years must include day 366; non-leap years should contain \code{NA} in row 366.
#' @param phi Numeric. Latitude of the site (decimal degrees).
#' @param syear Numeric. Start year of simulation.
#' @param eyear Numeric. End year of simulation.
#' @param parameters A single parameter set (named list) returned from \code{\link{build_parameter}}.
#' @param gr_coupling Logical. If TRUE, couples RINGS3 growth rate with VSM output.
#' @param vsm_out A single object of class \code{"vsm_out"} used for coupling (required if \code{gr_coupling = TRUE}).
#' @param coupling_method Character. Coupling method: \code{"linear"}, \code{"nonlinear"},
#' \code{"hybrid1"}, or \code{"hybrid2"}. See \code{\link{vsm2rings3_growth_rate}}.
#' @param vsm_dormancy Logical. If TRUE, uses cambial dormancy from VSM output (default: FALSE).
#' @param vsm_dormancy_use Character. Internal argument passed to dormancy calculation function.
#' @param return_all Logical. If TRUE, returns full model output; otherwise returns a reduced output
#' suitable for calibration (default: FALSE).
#' @param control A named list of RINGS3 control parameters. See package documentation for defaults.
#'
#' @return A list containing a single \code{"rings3_out"} object.
#' If the model fails, returns \code{NA}.
#'
#' @examples
#' # Basic run (no VSM coupling)
#' # rings3_out <- run_rings3_boot(
#' #   Temp, phi, syear, eyear, parameters,
#' #   return_all = FALSE
#' # )
#'
#' # Coupled run with VSM growth and dormancy
#' # rings3_out <- run_rings3_boot(
#' #   Temp, phi, syear, eyear, parameters,
#' #   gr_coupling = TRUE,
#' #   vsm_out = vsm_out,
#' #   coupling_method = "nonlinear",
#' #   vsm_dormancy = TRUE,
#' #   return_all = FALSE
#' # )
#'
#' @export

run_rings3_boot <- function(Temp, phi, syear, eyear, parameters, 
                            gr_coupling = FALSE, vsm_out = NULL, coupling_method = NULL, 
                            vsm_dormancy = FALSE, vsm_dormancy_use = "sday", return_all = FALSE, 
                            control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                           density_diagnostic = FALSE)) {

  # Error checks
  if (!requireNamespace("future", quietly = TRUE)) { 
    stop("Package 'future' is required but not installed.")}
  
  if (!requireNamespace("future.apply", quietly = TRUE)) {
    stop("Package 'future.apply' is required but not installed.")}
  
  if (!is.numeric(phi)) {stop("Latitude (phi) must be numeric.")}
  if (syear > eyear) {stop("The start year must not be later than the end year.")}
  if (ncol(Temp) != (eyear-syear+1)) {stop("Simulation period must match with climate length.")}
  
  if (return_all) {
    control$density_diagnostic <- TRUE
  } else {
    control$density_diagnostic <- FALSE
  }
  
  if (gr_coupling | vsm_dormancy) {
    # Is there vsm_out?
    if (is.null(vsm_out)) {
      stop("The input vsm_out must be defined if gr_coupling is TRUE.")
    }
    
    # Is the vsm_out a "vsm_out" object?
    if (inherits(vsm_out) != "vsm_out") {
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
  
  nboot <- length(parameters)
  
  # Dormancy matrix
  if (vsm_dormancy) {
    dormancy_matrix <- vsm_calc_dormancy(vsm_out, use = vsm_dormancy_use)
  } else {
    dormancy_matrix <- NULL
  }

  future::plan(future::multisession, workers = parallel::detectCores()-1)

  res <- future.apply::future_lapply(parameters, FUN = function(par) {
 
    if (gr_coupling) {
      growth_rate <- vsm2rings3_growth_rate(Temp = Temp, vsm_out = vsm_out, 
                                            rings3_gr_param = par, 
                                            method = coupling_method,
                                            make_plot = FALSE)
    } else {
      growth_rate <- rings3_growth_rate(Temp = Temp, gr_parameters = par)
    }
    
    # Remove some large matrices in the output which are less useful...
    rings3_out <- tryCatch(rings3R(Temp = Temp,
                                phi = phi,
                                syear = syear,
                                eyear = eyear,
                                parameters = par,
                                growth_rate = growth_rate,
                                dormancy_matrix = dormancy_matrix,
                                control = control),
                        error = function(e) rep(NA, 1))  # fallback if model crashes
    class(rings3_out) <- "rings3_out"
    return(rings3_out)
  }, future.seed = TRUE)

  names(res) <- paste0("rings3_out_iter_", 1:nboot)
  return(res)  
}

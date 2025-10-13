#' Run RINGS3 Model with Bootstrap
#' 
#' RINGS3 model is described by Friend et al., 2022: https://doi.org/10.1038/s41467-022-35451-7.
#' This function is internally wrapped in \code{run_rings3_boot()}.
#' 
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. The 366th row should be \code{NA} for non-leap years.
#' @param phi Numeric. Latitude of the tree location (decimal degrees).
#' @param syear Numeric. Start year of simulation.
#' @param eyear Numeric. End year of simulation.
#' @param parameters A list containing one set of model parameter sets returned from \code{build_parameter()}.
#' @param gr_coupling Logical. Whether calculate growth rate coupled with VSM?
#' @param vsm_out A list containing the output of a single VSM run (a 'vsm_out' object).
#' @param coupling_method Method for coupling, one of: \code{"linear"}, \code{"nonlinear"}, 
#' \code{"hybrid1"}, and \code{"hybrid2"}. See details in \code{vsm2rings3_growth_rate()}.
#' @param vsm_dormancy Logical. Whether or not using cambial dormancy status from VSM output (default: \code{FALSE})?
#' @param return_all Logical. Whether or not return full model output (default: \code{FALSE})?
#'  If \code{FALSE} (default), returns a subset of key outputs sufficient for calibration.
#' @param control A list containing control parameters for running RINGS3.
#' 
#' @return A list containing N = \code{nboot} 'rings3_out' object or NA (if RINGS3 fails).
#' If \code{return_all = TRUE}, only a subset of output will be included in the 'rings3_out' object.
#' 
#' @examples
#' # No growth rate decoupling with VSM and uses RINGS3 dormancy
#' # rings3_out <- run_rings3_boot(Temp, phi, syear, eyear, parameters, return_all = FALSE)
#' 
#' # Growth rate is decoupled with VSM and uses VMS dormancy
#' # rings3_out <- run_rings3_boot(Temp, phi, syear, eyear, parameters, 
#'                                 gr_coupling = TRUE, vsm_out = vsm_out, 
#'                                 coupling_method = "nonlinear", 
#'                                 vsm_dormancy = TRUE, return_all = FALSE)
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
    if (class(vsm_out) != "vsm_out") {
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
    require(dplyr)
    require(lubridate)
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

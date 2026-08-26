#' Run RINGS3 Wood Formation Model with Bootstrap Parameters
#'
#' Runs RINGS3 using multiple parameter sets.
#'
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. The 366th row should be 
#'  \code{NA} for non-leap years.
#' @param Prec A numeric matrix (366 x number of years) of daily precipitation (mm).
#'  Data for day 366 must be provided for leap years. The 366th row should be 
#'  \code{NA} for non-leap years.
#' @param phi Numeric. Latitude of the site (decimal degrees).
#' @param syear Numeric. Start year of simulation.
#' @param eyear Numeric. End year of simulation.
#' @param parameters A list containing multiple sets of model parameters returned
#'  from \code{\link{build_parameter}} using \code{method = "boot"} and 
#'  \code{nboot} greater than 1.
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
#' @param return_all Logical. Whether to return the full model output. If
#'  \code{FALSE} (default), returns a subset of key outputs.
#' @param control A named list of RINGS3 control parameters. 
#'  See \code{\link{rings3R}}.
#'
#' @return A list containing one RINGS3 output object for each parameter set,
#'   or \code{NA} if a RINGS3 run fails.
#'
#' @examples
#' \dontrun{
#' # Read the standard RINGS3 parameter file in CSV format
#' file_path <- system.file("extdata", "RINGS3_parameter_sheet.csv", package = "virtualRings")
#' rings3_param <- read.csv(file_path)
#' 
#' # Build parameters for bootstrapping
#' param_input_boot <- build_parameter(rings3_param, method = "boot", nboot = 200)
#' 
#' # Load the Tornetrask daily climate data
#' data(tornclim)
#' 
#' # Run original RINGS3
#' rings3_multiple_out <- run_rings3_boot(Temp = tornclim$Temp, 
#'                                        phi = tornclim$phi, 
#'                                        syear = 1950, 
#'                                        eyear = 2004, 
#'                                        parameters = param_input_boot,
#'                                        return_all = FALSE)
#'
#' # Coupled run with VSM growth rate (not dormancy)
#' data(tornvsm)
#' 
#' rings3_coupled_out <- run_rings3_boot(Temp = tornclim$Temp, 
#'                                        phi = tornclim$phi, 
#'                                        syear = 1950, 
#'                                        eyear = 2004, 
#'                                        parameters = param_input_boot,
#'                                        gr_coupling = TRUE,
#'                                        vsm_out = tornvsm,
#'                                        coupling_method = "nonlinear",
#'                                        full_rate = TRUE,
#'                                        vsm_dormancy = FALSE,
#'                                        return_all = FALSE)
#' }
#' @export

run_rings3_boot <- function(Temp, phi, syear, eyear, parameters, 
                            gr_coupling = FALSE, vsm_out = NULL, coupling_method = NULL, 
                            full_rate = TRUE, vsm_dormancy = FALSE, vsm_dormancy_use = "sday", 
                            return_all = FALSE, 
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
                                full_rate = full_rate,
                                dormancy_matrix = dormancy_matrix,
                                control = control),
                        error = function(e) rep(NA, 1))  # fallback if model crashes
    class(rings3_out) <- "rings3_out"
    return(rings3_out)
  }, future.seed = TRUE)

  names(res) <- paste0("rings3_out_iter_", 1:nboot)
  return(res)  
}

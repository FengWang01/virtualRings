#' Run Vaganov-Shashkin Cambial Growth Model (VSM) with Bootstrap Parameters
#' 
#' Runs VSM using multiple parameter sets.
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
#'   from \code{\link{build_parameter}} using \code{method = "boot"} and 
#'   \code{nboot} greater than 1.
#' @param return_all Logical. Whether to return the full model output. If
#'   \code{FALSE} (default), returns a subset of key outputs.
#' 
#' @return A list containing one VSM output object for each parameter set, or
#'   \code{NA} if a VSM run fails. If \code{return_all = FALSE}, only a subset
#'   of model outputs is included in each VSM output object.
#' 
#' @examples
#' \dontrun{
#' # Read the standard VSM parameter file in CSV format
#' file_path <- system.file("extdata", "VSM_parameter_sheet.csv", package = "virtualRings")
#' vsm_param <- read.csv(file_path)
#' 
#' # Build parameters for bootstrapping
#' param_input_boot <- build_parameter(vsm_param, method = "boot", nboot = 200)
#' 
#' # Load the White Mountains daily climate data
#' data(wmclim)
#' 
#' # Run VSM with multiple parameter sets in parallel
#' vsm_multiple_out <- run_vsm_boot(Temp = wmclim$Temp, 
#'                                  Prec = wmclim$Prec, 
#'                                  phi = wmclim$phi, 
#'                                  syear = 1956, 
#'                                  eyear = 1975, 
#'                                  parameters = param_input_boot, 
#'                                  return_all = FALSE)
#' }
#' 
#' @export

run_vsm_boot <- function(Temp, Prec, phi, syear, eyear, parameters, return_all = FALSE) {

  # Error checks
  if (!requireNamespace("future", quietly = TRUE)) { 
    stop("Package 'future' is required but not installed.")}
  
  if (!requireNamespace("future.apply", quietly = TRUE)) {
    stop("Package 'future.apply' is required but not installed.")}
  
  if (return_all) {
    res_out <- c("startYear", "endYear", "simulationLength", "latitude", 
                 "trw", "trws", "nXylem", "ncambium", "cellCount", "Gr", "GrT", "GrW",
                 "GrE", "transpiration", "sm", "soilDepth", "fday", "startDay",
                 "endDay", "parameters")
  } else {
    res_out <- c("startYear", "endYear", "trw", "trws", "nXylem", "cellCount", "Gr", "GrT", 
                 "GrW", "GrE", "fday", "startDay", "endDay", "parameters")
  }
  nboot <- length(parameters)

  future::plan(future::multisession, workers = parallel::detectCores() - 1)

  res <- future.apply::future_lapply(parameters, function(par) {

    # Remove some large matrices in the output which are less useful...
    vsm_out <- tryCatch(vsmR(Temp = Temp,
                             Prec = Prec,
                             phi = phi,
                             syear = syear,
                             eyear = eyear,
                             parameters = par)[res_out],
                        error = function(e) rep(NA, 1))  # fallback if model crashes
    class(vsm_out) <- "vsm_out"
    return(vsm_out)
  }, future.seed = TRUE)
  names(res) <- paste0("vsm_out_iter_", 1:nboot)
  return(res)  
}

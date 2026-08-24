#' Run Vaganov-Shashkin (VSM) Cambial Growth Model with Bootstrap
#' 
#' Simulate tree-ring growth using the VSM Model.
#' 
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. The 366th row should be \code{NA} for non-leap years.
#' @param Prec A numeric matrix (366 x number of years) of daily precipitation (mm).
#'  Data for day 366 must be provided for leap years. The 366th row should be \code{NA} for non-leap years.
#' @param phi Numeric. Latitude of the tree location (decimal degrees).
#' @param syear Numeric. Start year of simulation.
#' @param eyear Numeric. End year of simulation.
#' @param parameters A "bootstrap_par_input" object of model parameter sets returned from \code{\link{build_parameter}}.
#' @param return_all Logical. Whether or not return full model output. 
#'  If \code{FALSE} (default), returns a subset of key outputs sufficient for calibration.
#' 
#' @return A list containing N = \code{nboot} 'vsm_out' object or NA (if VSM fails).
#' If \code{return_all = TRUE}, only a subset of output will be included in the 'vsm_out' object.
#' 
#' @examples
#' # Build parameters
#' # parameters <- build_parameter(param, method = "boot", nboot = 200)
#' 
#' # Run VSM with multple parameter sets in parallel
#' # vsm_out <- run_vsm_boot(Temp = wmclim$Temp, 
#' #                         Prec = wmclim$Prec, 
#' #                         phi = wmclim$phi, 
#' #                         syear = 1956, 
#' #                         eyear = 1975, 
#' #                         parameters = parameters, 
#' #                         return_all = FALSE)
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

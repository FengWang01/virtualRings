#' Calculate Input Temperature-Dependent Growth Rate for the RINGS3 Model.
#' 
#' Calculate relative rate of radial cell growth (r) and a component of maximum rate of cell-wall growth.
#' This function strictly follows the model design of Friend et al., (2022), https://doi.org/10.1038/s41467-022-35451-7.
#'
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. The 366th row should be \code{NA} for non-leap years.
#' @param gr_parameters A list containing parameters for calculating growth rate. 
#'  Parameter list returned from \code{build_parameters(method = "boot")} can work.
#' @keywords internal

rings3_growth_rate <- function(Temp, gr_parameters){
  # Error checks
  gr_para_names <- c("r0", "kb", "Ea", "Eaw", "tf")
  if (sum(gr_para_names %in% names(gr_parameters)) != length(gr_para_names)) {
    stop(paste0("gr_parameters must contain: ", paste(gr_para_names, collapse = ", "), "."))
  }
  
  # gr_parameters <- gr_parameters[gr_para_names]
  # Unlist parameters to working environment
  list2env(gr_parameters, envir = environment())
  
  # r_radial = r_wall <- matrix(NA, nrow = 366, ncol = ncol(Temp))
  
  # Temperature in (K)
  Temp_k <- Temp + 273.15
  
  # T0
  t0 <- tf + 10
  
  r_wall <- exp(-Eaw / (kb * Temp_k)) / exp(-Eaw / (kb * t0))
  r_radial <- r0 * exp(-Ea / (kb * Temp_k)) / exp(-Ea / (kb * t0))
  
  out <- list(r_radial = r_radial,
              r_wall = r_wall)
  
 class(out) <- "growth_rate"
  return(out)
}

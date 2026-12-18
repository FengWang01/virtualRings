#' Object Function for Calibrating the RINGS3 Model (Internal)
#' 
#' Calculate root mean square error between RINGS3 simulated and observed tree-ring data.
#' 
#' @param cali_par A matrix containing model parameters to be calibrated.
#' @param parameters A full list returned from \code{build_parameter(calibration_method = "cmaes")}.
#' @param scale_factor Numeric. Factor for scaling the range of parameters.
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C). 
#' Data for day 366 must be provided for leap years.
#' @param phi Numeric. Latitude of the site (decimal degrees).
#' @param syear Integer. Start year of simulation.
#' @param eyear Integer. End year of simulation.
#' @param tr_obs Numeric vector, matrix or data frame. A vector, matrix or a data frame 
#' containing one or multiple columns of tree-ring parameter chronologies to be evaluated.
#' @param tr_ind Character scalar or vector. Type of tree-ring indices to be used for CMA-ES calibration (default: \code{"mxd"}). 
#' Must be in accordance with the simulated tree-ring parameters by RINGS3  
#' @param stat Character. Statistic metrics used to assess the performance of simulated tree rings. 
#' Must be one of \code{"r"}, \code{"rmse"}, \code{"kge"}, or \code{"all"} (default: \code{"kge"}).
#' @param normalize Logical. Whether the metrics are calculated based on normalized data (default: \code{TRUE})?
#' @param gr_coupling Logical. Whether calculate growth rate coupled with VSM?
#' @param full_rate Logical. Whether to fully couple VSM rates. 
#' If \code{TRUE}, the model will use VSM simulated radial and wall thickening rates. 
#' If \code{FALSE}, the model will only use VSM simulated radial rates while retaining
#' the temperature-dependent growth rate from the original RINGS3 model. This option is 
#' used only for separating climatic control on radial and wall growth. The partial coupling
#' was shown to better simulate both TRW and MXD data at boreal sites, likely because these
#' two parameters are limited by different environmental factors at boreal sites 
#' (TRW: temperature + precipitation; MXD: mainly temperature). 
#' @param vsm_out A list containing the output of a single VSM run (a 'vsm_out' object).
#' @param coupling_method Character. Coupling method: \code{"nonlinear"} (default) or \code{"linear"}.
#' See \code{\link{vsm2rings3_growth_rate}}.
#' @param vsm_dormancy Logical. Whether or not using cambial dormancy status from VSM output (default: \code{"sday"})?
#' @param nfi Integer (>= 1). The number of radial files for simulation (default: \code{1}).
#' 
#' @return A list similar to the output of \code{\link[cmaes]{cma_es}}.
#' 
#' @keywords internal

rings3_obj_function <- function(cali_par, parameters, scale_factor,
                                Temp, phi, syear, eyear, 
                                tr_obs, tr_ind, stat, normalize, 
                                gr_coupling, full_rate,
                                vsm_out, coupling_method, vsm_dormancy, 
                                vsm_dormancy_use, nfi) {
  # Error checks
  if (!all(tr_ind %in% c("trw", "mxd", "mnd", "meanden", "wmass"))) {
    stop("tr_ind must be one of the following parameters: 'trw', 'mxd', 'mnd', 'meanden', and 'wmass'.")
  }
  
  if (length(unlist(tr_obs))/length(tr_ind) != (eyear-syear+1)) {
    stop("Length of tr_obs must equal the length of simulation period.")
  }
  
  # Convert vectorized parameters to a list used by vsmR
  lambda <- if (is.null(dim(cali_par))) 1 else ncol(cali_par)
  
  parameters_inv <- list()
  for (i in 1:lambda) {
    if (lambda == 1) { # If only one set of parameters is passed
      cali_par_inv <- inv_linearscaling(cali_par, parameters$lower_bnd, parameters$upper_bnd, 
                                        scale_factor)
    } else {
      cali_par_inv <- inv_linearscaling(cali_par[,i], parameters$lower_bnd, parameters$upper_bnd, 
                                        scale_factor)
    }
    
    params <- insert_cali_par(cali_par_inv, 
                              parameters$cali_names,
                              parameters$full_par_list)
    
    parameters_inv[[i]] <- params
  }
  
  sim <- run_rings3_batch(Temp = Temp,
                          phi = phi,
                          syear = syear,
                          eyear = eyear,
                          parameters = parameters_inv, 
                          gr_coupling = gr_coupling,
                          full_rate = full_rate,
                          vsm_out = vsm_out, 
                          coupling_method = coupling_method, 
                          vsm_dormancy = vsm_dormancy,
                          vsm_dormancy_use = vsm_dormancy_use,
                          return_all = FALSE, 
                          control = list(nfi = nfi, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                         density_diagnostic = FALSE))
  
  metric_out <- do.call("c", lapply(sim, function(x) {
    tryCatch({
      sim_vs_obs(
        sim = x,
        tr_obs = tr_obs,
        tr_ind = tr_ind,
        normalize = normalize,
        stat = stat,
        message = FALSE,
        invert = TRUE
      )
    }, error = function(e) {
      return(1e7)  # Penalty for failure or poor-quality output
    })
  }))
  
  return(list(metric_out = metric_out,
              sim = sim))
}

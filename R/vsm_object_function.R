#' Object Function for Calibrating the VSM Model (Internal)
#' 
#' Calculate assessing metrics between VSM simulated and observed trw.
#' 
#' @param cali_par A matrix containing model parameters to be calibrated.
#' @param parameters A full list returned from \code{\link{build_climate_input}} (\code{calibration_method = "cmaes"}).
#' @param scale_factor Numeric. Factor for scaling the range of parameters.
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C). 
#' Data for day 366 must be provided for leap years.
#' @param Prec A numeric matrix (366 x number of years) of daily precipitation (mm).
#' Data for day 366 must be provided for leap years.
#' @param phi Numeric. Latitude of the site (decimal degrees).
#' @param syear Integer. Start year of simulation.
#' @param eyear Integer. End year of simulation.
#' @param tr_obs Numeric vector, matrix or data frame. A vector, matrix or a data frame 
#' containing one or multiple columns of tree-ring parameter chronologies to be evaluated. 
#' @param tr_ind Character scalar or vector. Type of tree-ring indices to be used for CMA-ES calibration. 
#' Must be in accordance with the simulated tree-ring parameters by VSM.
#' @param stat Character. Statistic metrics used to assess the performance of simulated tree rings.
#' Must be one of \code{"r"}, \code{"rmse"}, \code{"kge"}, or \code{"all"}.
#'
#' @return A list similar to the output of \code{\link[cmaes]{cma_es}}.
#' 
#' @keywords internal

vsm_obj_function <- function(cali_par, parameters, scale_factor, 
                             Temp, Prec, phi, syear, eyear,
                             tr_obs, tr_ind, stat) {
  # Error catching
  if (!all(tr_ind %in% c("trw", "trws"))) {
    stop("'tr_ind' must be a subset of 'trw' and 'trws' or both for VSM output.")
  }
  
  if (length(unlist(tr_obs))/length(tr_ind) != (eyear-syear+1)) {
    stop("Length of tr_obs must equal the length of simulation period.")
  }
  
  # Convert vectorized parameters to a list used by vsmR
  lambda <- if (is.null(dim(cali_par))) 1 else ncol(cali_par)

  parameters_inv <- list()
  for (i in 1:lambda) {
    if(lambda == 1){ # If only one set of parameters is passed
      cali_par_inv <- inv_linearscaling(cali_par, parameters$lower_bnd, parameters$upper_bnd, 
                                        scale_factor)
    }else{
      cali_par_inv <- inv_linearscaling(cali_par[,i], parameters$lower_bnd, parameters$upper_bnd, 
                                        scale_factor)
    }
    
    params <- insert_cali_par(cali_par_inv, 
                              parameters$cali_names,
                              parameters$full_par_list)

    # A calibrated Wo is a fraction of the range Wmin-Wmax (see build_parameter)
    if ("Wo" %in% parameters$cali_names) {
      params <- wo_from_fraction(params)
    }

    params_reordered <- reorder_para_vsm(params)
    parameters_inv[[i]] <- params_reordered
  }

  sim <- run_vsm_batch(Temp = Temp, 
                      Prec = Prec,
                      phi = phi,
                      syear = syear,
                      eyear = eyear, 
                      parameters = parameters_inv)

  metric_out <- do.call("c", lapply(sim, function(x) {
    tryCatch({
      sim_vs_obs(
        sim = x,
        tr_obs = tr_obs,
        tr_ind = tr_ind,
        normalize = TRUE,
        stat = stat,
        message = FALSE,
        invert = TRUE # This ensures that r and kge is inverted for evaluation
      )
    }, error = function(e) {
      return(1e7)  # Penalty for failure or poor-quality output
    })
  }))

  return(list(metric_out = metric_out,
              sim = sim))
}

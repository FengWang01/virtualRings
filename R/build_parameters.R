#' Build Parameter Sets for the VSM and RINGS3 Models
#' 
#' Convert parameters saved in CSV format into a list of parameter sets for use in the VSM and RINGS3 models.
#' 
#' @param param A data frame containing parameter settings read from standard Excel sheet.
#' @param method Character. Method to build parameter sets for calibration or sensitivity test.
#' Must be one of \code{"boot"}, \code{"cmaes"}, or \code{"stest"} (default: \code{"cmaes"}).
#' \itemize{
#'   \item{\code{"boot"}: Randomly samples parameter sets within user-defined bounds to be used with 
#'   \code{\link{vsm_calibration}} or \code{\link{rings3_calibration}} (method = \code{"boot"}).}
#'   \item{\code{"cmaes"}: Generates a structured list to be used with \code{\link{vsm_calibration}} 
#'   or \code{\link{rings3_calibration}} (method = \code{"cmaes"}).}
#'   \item{\code{"stest"}: Constructs sets for sensitivity test to be used with 
#'   \code{\link{vsm_sens_test}} or \code{\link{rings3_sens_test}}.}
#' }
#' @param s_interval Numeric. Uniform sampling interval for sensitivity test when using \code{method = "stest"}, (default: \code{10})
#' Not recommended to exceed \code{25}.
#' @param nboot Numeric. Number of parameter sets for bootstrapping calibration (default: \code{1000}). 
#' Use \code{nboot = 1} to return default parameter settings.
#'
#' @return A list of parameter sets.
#' \describe{
#'   \item{\code{method = "boot"}}{An object of class \code{"boot_par_input"} for bootstrap calibration.}
#'   \item{\code{method = "cmaes"}}{An object of class \code{"cmaes_par_input"} for CMA-ES calibration.}
#'   \item{\code{method = "stest"}}{An object of class \code{"sensitivity_par_input"} for parameter-wise sensitivity tests.}
#' }
#' 
#' @examples
#' # Read parameter file from standard excel sheet in ".csv" format
#' # param <- read.csv("VSM_parameter_sheet.csv")
#' 
#' # For bootstrapping calibration for VSM
#' # parameters <- build_parameter(param, method = "boot", nboot = 10000)
#' 
#' # For sensitivity test with a uniform sampling interval
#' # parameters <- build_parameter(param, method = "stest", s_interval = 10)
#' 
#' # For CMA-ES (covariance matrix adaptation evolution strategy) calibration for RINGS3
#' # parameters <- build_parameter(param, method = "cmaes")
#'      
#' @export

build_parameter <- function(param, method = "boot", nboot = 1000, s_interval = 10) {
  
  #Error checks
  # Check whether the format of the input data frame has been changed...
  if (!identical(names(param), c("parameter", "lower_bnd", "upper_bnd", "default_value", "data_type", "note"))) {
    stop("Column names must match: parameter, lower_bnd, upper_bnd, default_value.")
  }
  
  vsm_par <- c("Tf1", "Tf2", "Tf3", "Tf4", "Wf1", "Wf2", "Wf3", "Wf4", "SNo", "Wo", "Wmax",
               "Wmin", "rootd", "rated", "Pmax", "k1", "k2", "k3", "Tm", "a1", "a2", "Tg",  
               "SNr", "SNmt", "K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8", "K9", "K10",
               "ndc", "b1", "b2", "b3", "b4", "b5", "b6", "b7", "b8", "b9", "b10", "b11",
               "b12", "b13", "b14", "b15" )
  
  rings3_par <- c("r0", "kb", "Ea", "Eaw", "tf", "res", "m0", "Km", "dd_a", "mu_b", "f_phloem", "ttl",
                  "t_pw", "pz_a", "pz_b", "ez_a", "ez_a0", "ez_b", "ez_b0", "tz_a", "tz_b", "sigma_a", 
                  "sigma", "fd", "gasym", "tal", "rho_w", "rho_pw", "Cbase")
  
  if (!identical(param$parameter, vsm_par) && !identical(param$parameter, rings3_par)) {
    stop("Parameter names in the input sheet do not match parameters needed for running VSM and RINGS3.")
  } else {
    if (identical(param$parameter, vsm_par)) {
      is_vsm <- TRUE
    } else {is_vsm <- FALSE}
  }
  
  param_df <- param %>%
    mutate(is_fixed = (lower_bnd == upper_bnd) | is.na(lower_bnd) | is.na(upper_bnd))
  
  if (method == "cmaes") {
    # Error catching: if default occasionally falls outside the defined bound, use (lower_bnd + upper_bnd)/2
    param_df$initial <- with(param_df,
                             ifelse(is.na(lower_bnd) & is.na(upper_bnd),
                                    default_value,
                                    ifelse(default_value < lower_bnd | default_value > upper_bnd,
                                           (lower_bnd + upper_bnd) / 2,
                                           default_value))
    )
    
    cali_params <- param_df %>% filter(!is_fixed)
    fixed_params <- param_df %>% filter(is_fixed)
    
    param_list <- list(
      cali_names = cali_params$parameter,
      cali_ini = cali_params$initial,
      lower_bnd = cali_params$lower_bnd,
      upper_bnd = cali_params$upper_bnd,
      fixed_names = fixed_params$parameter,
      full_par_list = setNames(as.list(param_df$initial), param_df$parameter)
    )
    class(param_list) <- "cmaes_par_input"
    return(param_list)
    
  } else if (method == "boot") {
    # Error checks
    if (is.na(nboot) || is.null(nboot)) {
      stop("nboot must be defined when choosing 'boot' method.")
    }
    
    # Create a list of random parameters
    param_list <- list()
    if (nboot == 1) {
      # Use default parameters
      param_list[[1]] <- setNames(as.list(param_df$default_value), param_df$parameter)
      
      #return(para_list)
    } else {
      for (k in 1:nboot) {
        param_df$random_para <- mapply(function(lb, ub, default_value, dtype, is_fixed) {
          if (is_fixed) return(default_value)
          if (dtype == "integer"){
            sample(lb:ub, 1)
          } else if (dtype == "decimal"){
            runif(1, lb, ub)
          } 
        }, param_df$lower_bnd, param_df$upper_bnd, param_df$default_value, param_df$data_type, param_df$is_fixed)
        
        param_k <- setNames(as.list(param_df$random_para), param_df$parameter)
        if (is_vsm) {
          param_list[[k]] <- reorder_para_vsm(param_k)
        } else {
          param_list[[k]] <- param_k
        }
      }
    }
    class(param_list) <- "bootstrap_par_input"
    return(param_list)
  } else if (method == "stest") {
    if(is_vsm) {
      # Warning message
      message("Caution: parameter bounds for Tfs and Wfs must be in correct sequential for VSM sensitivity test!")
    }

    # Create a list of default parameters
    para_full <- setNames(as.list(param_df$default_value), param_df$parameter)
    # Create a list of parameters
    param_list <- list()
    stest_par_names <- param_df$parameter[!param_df$is_fixed]

    for (i in 1:length(stest_par_names)) {
      stest_par_i <- stest_par_names[i]
      stest_par_is <- seq(param_df[param_df$parameter == stest_par_i, "lower_bnd"],
                          param_df[param_df$parameter == stest_par_i, "upper_bnd"],
                          length.out = s_interval)
      
      param_list0 <- list()
      for (k in 1:s_interval) {
        stest_par_is[k]
        param_k <- insert_cali_par(stest_par_is[k], stest_par_i, para_full)
        if (is_vsm) {
          param_list0[[k]] <- reorder_para_vsm(param_k)
        } else {
          param_list0[[k]] <- param_k
        }
      }
      param_list[[i]] <- param_list0
    }

    names(param_list) <- paste0("test.", stest_par_names)
    class(param_list) <- "sensitivity_par_input"
    return(param_list)
  }else{
    stop("Unsupported calibration method. Use 'boot', 'cmaes', or 'stest'.")
  }
}

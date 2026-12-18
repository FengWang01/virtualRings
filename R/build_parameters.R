#' Build Parameter Sets for the VSM and RINGS3 Models
#'
#' Converts parameters saved in CSV format into structured parameter sets for
#' use in the VSM and RINGS3 models.
#'
#' @param param A data frame containing parameter settings read from a standard 
#'  CSV file.
#' @param method Character. Method to build parameter sets for calibration or sensitivity 
#'  testing. Must be one of \code{"cmaes"}, \code{"mc"}, or \code{"stest"}
#'  (default: \code{"cmaes"}).
#' \itemize{
#'   \item{\code{"mc"}: Monte Carlo random sampling of parameter sets within
#'   user-defined bounds, for \code{method = "mc"} in
#'   \code{\link{vsm_calibration}} or \code{\link{rings3_calibration}}.}
#'   \item{\code{"cmaes"}: Generates a structured parameter input for use with 
#'   \code{\link{vsm_calibration}} or \code{\link{rings3_calibration}}.}
#'   \item{\code{"stest"}: Construct parameter sets for sensitivity testing with
#'   \code{\link{vsm_sens_test}} or \code{\link{rings3_sens_test}}.}
#' }
#' @param s_points Integer (>= 2). Number of uniformly spaced sampling points used for
#'   sensitivity testing when \code{method = "stest"} (default: \code{10}).
#'   Values greater than \code{25} are not recommended.
#' @param n_sets Integer (>= 1). Number of parameter sets for Monte Carlo calibration (default: \code{1000}).
#' Use \code{n_sets = 1} to return default parameter settings.
#'
#' @return A structured list of parameter sets:
#' \describe{
#'   \item{\code{cmaes}}{Object of class \code{"cmaes_par_input"} for CMA-ES calibration.}
#'   \item{\code{mc}}{Object of class \code{"mc_par_input"} for Monte Carlo calibration.}
#'   \item{\code{stest}}{Object of class \code{"sensitivity_par_input"} for sensitivity analysis.}
#' }
#'
#' @examples
#' # Read the standard VSM parameter file in CSV format
#' file_path <- system.file("extdata", "VSM_parameter_sheet.csv", package = "virtualRings")
#' vsm_param <- read.csv(file_path)
#' 
#' # For Monte Carlo calibration
#' param_input_mc <- build_parameter(vsm_param, method = "mc", n_sets = 200)
#' 
#' # For CMA-ES (covariance matrix adaptation evolution strategy) calibration
#' param_input_cmaes <- build_parameter(vsm_param, method = "cmaes")
#' 
#' # For sensitivity test with a uniform sampling space
#' param_input_stest <- build_parameter(vsm_param, method = "stest", s_points = 10)
#' 
#' @export
#' @importFrom magrittr %>%

build_parameter <- function(param, method = c("cmaes", "mc", "stest"), n_sets = 1000, s_points = 10) {

  ## =========================
  ## INPUT VALIDATION
  ## =========================
  method <- match.arg(method)
  
  required_cols <- c("parameter", "lower_bnd", "upper_bnd",
                     "default_value", "data_type", "note")
  
  if (!is.data.frame(param)) {
    stop("param must be a data.frame.")
  }
  
  if (!all(required_cols %in% names(param))) {
    stop("Missing required columns: ",
         paste(setdiff(required_cols, names(param)), collapse = ", "))
  }
  
  ## =========================
  ## PARAMETER SETS
  ## =========================
  vsm_par <- c("Tf1","Tf2","Tf3","Tf4","Wf1","Wf2","Wf3","Wf4","SNo","Wo","Wmax",
               "Wmin","rootd","rated","Pmax","k1","k2","k3","Tm","a1","a2","Tg",
               "SNr","SNmt","K1","K2","K3","K4","K5","K6","K7","K8","K9","K10",
               "ndc","b1","b2","b3","b4","b5","b6","b7","b8","b9","b10","b11",
               "b12","b13","b14","b15")
  
  rings3_par <- c("r0", "kb", "Ea", "Eaw", "tf", "res", "m0", "Km", "dd_a", "dd_b", 
                  "dd_k", "mu_b", "f_phloem", "ttl", "t_pw", "pz_a", "pz_b", 
                  "ez_a", "ez_b", "tz_a", "tz_b", "sigma_a", "sigma", "fd", "gasym", 
                  "tal", "rho_w", "rho_pw", "Cbase")
  
  if (identical(param$parameter, vsm_par)) {
    is_vsm <- TRUE
  } else if (identical(param$parameter, rings3_par)) {
    is_vsm <- FALSE
  } else {
    stop("Parameter names do not match VSM or RINGS3 requirements.")
  }
  
  ## =========================
  ## PREPARE DATA
  ## =========================
  param_df <- param
  
  param_df$is_fixed <-
    (param_df$lower_bnd == param_df$upper_bnd) |
    is.na(param_df$lower_bnd) |
    is.na(param_df$upper_bnd)
  
  ## =========================
  ## CMA-ES METHOD
  ## =========================
  if (method == "cmaes") {
    
    param_df$initial <- ifelse(
      is.na(param_df$lower_bnd) & is.na(param_df$upper_bnd),
      param_df$default_value,
      ifelse(param_df$default_value < param_df$lower_bnd |
               param_df$default_value > param_df$upper_bnd,
             (param_df$lower_bnd + param_df$upper_bnd) / 2,
             param_df$default_value)
    )
    
    cali_idx <- !param_df$is_fixed
    fixed_idx <- param_df$is_fixed
    
    param_list <- list(
      cali_names = param_df$parameter[cali_idx],
      cali_ini   = param_df$initial[cali_idx],
      lower_bnd  = param_df$lower_bnd[cali_idx],
      upper_bnd  = param_df$upper_bnd[cali_idx],
      fixed_names = param_df$parameter[fixed_idx],
      full_par_list = setNames(as.list(param_df$initial), param_df$parameter)
    )
    
    class(param_list) <- "cmaes_par_input"
    return(param_list)
  }
  
  ## =========================
  ## MONTE CARLO METHOD
  ## =========================
  if (method == "mc") {
    
    if (!is.numeric(n_sets) || length(n_sets) != 1 || n_sets < 1 || n_sets != round(n_sets)) {
      stop("n_sets must be a positive integer.")
    }
    
    param_list <- vector("list", n_sets)
    
    # Case: default only
    if (n_sets == 1) {
      param_list[[1]] <- setNames(
        as.list(param_df$default_value),
        param_df$parameter
      )
      
    } else {
      
      for (k in seq_len(n_sets)) {
        
        random_para <- mapply(
          function(lb, ub, default_value, dtype, is_fixed) {
            
            if (is_fixed) return(default_value)
            
            if (is.na(lb) || is.na(ub)) {
              return(default_value)
            }
            
            if (dtype == "integer") {
              return(sample(seq.int(lb, ub), 1))
            } else if (dtype == "decimal") {
              return(stats::runif(1, lb, ub))
            } else {
              stop("Unknown data_type: ", dtype)
            }
            
          },
          param_df$lower_bnd,
          param_df$upper_bnd,
          param_df$default_value,
          param_df$data_type,
          param_df$is_fixed
        )
        
        param_k <- setNames(as.list(random_para), param_df$parameter)
        
        if (is_vsm) {
          param_list[[k]] <- reorder_para_vsm(param_k)
        } else {
          param_list[[k]] <- param_k
        }
      }
    }
    
    class(param_list) <- "mc_par_input"
    return(param_list)
  }
  
  ## =========================
  ## SENSITIVITY TEST METHOD
  ## =========================
  if (method == "stest") {
    
    if (!is.numeric(s_points) || length(s_points) != 1 || s_points < 2 || s_points != round(s_points)) {
      stop("s_points must be an integer >= 2.")
    }
    
    if (is_vsm) {
      warning("Ensure Tfs and Wfs bounds are sequential for VSM sensitivity test.")
    }
    
    para_full <- setNames(as.list(param_df$default_value), param_df$parameter)
    
    stest_par_names <- param_df$parameter[!param_df$is_fixed]
    
    param_list <- list()
    for (i in 1:length(stest_par_names)) {
      stest_par_i <- stest_par_names[i]
      stest_par_is <- seq(param_df[param_df$parameter == stest_par_i, "lower_bnd"],
                          param_df[param_df$parameter == stest_par_i, "upper_bnd"],
                          length.out = s_points)
      
      param_list_i <- list()
      for (k in 1:s_points) {
        param_k <- insert_cali_par(stest_par_is[k], stest_par_i, para_full)
        if (is_vsm) {
          param_list_i[[k]] <- reorder_para_vsm(param_k)
        } else {
          param_list_i[[k]] <- param_k
        }
      }
      
      param_list[[i]] <- param_list_i
    }
    
    names(param_list) <- paste0("test.", stest_par_names)
    class(param_list) <- "sensitivity_par_input"
    return(param_list)
  }
  
  stop("Unsupported method.")
}
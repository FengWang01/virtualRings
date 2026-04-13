#' Build Parameter Sets for the VSM and RINGS3 Models
#'
#' Convert parameters saved in CSV format into a list of parameter sets for use in the VSM and RINGS3 models.
#'
#' @param param A data frame containing parameter settings read from a standard CSV file.
#' @param method Character. Method to build parameter sets for calibration or sensitivity test.
#' Must be one of \code{"boot"}, \code{"cmaes"}, or \code{"stest"} (default: \code{"cmaes"}).
#' \itemize{
#'   \item{\code{"boot"}: Randomly samples parameter sets within user-defined bounds for calibration.}
#'   \item{\code{"cmaes"}: Generates a structured list for CMA-ES calibration.}
#'   \item{\code{"stest"}: Constructs parameter sets for sensitivity testing.}
#' }
#' @param s_interval Numeric. Uniform sampling interval for sensitivity tests when using \code{method = "stest"}
#' (default: \code{10}). Not recommended to exceed \code{25}.
#' @param nboot Numeric. Number of parameter sets for bootstrapping calibration (default: \code{1000}).
#' Use \code{nboot = 1} to return default parameter settings.
#'
#' @return A structured list of parameter sets:
#' \describe{
#'   \item{\code{boot}}{Object of class \code{"boot_par_input"} for bootstrap calibration.}
#'   \item{\code{cmaes}}{Object of class \code{"cmaes_par_input"} for CMA-ES calibration.}
#'   \item{\code{stest}}{Object of class \code{"sensitivity_par_input"} for sensitivity analysis.}
#' }
#'
#' @examples
#' # Read parameter file
#' # param <- read.csv("VSM_parameter_sheet.csv")
#'
#' # Bootstrap calibration
#' # parameters <- build_parameter(param, method = "boot", nboot = 1000)
#'
#' # Sensitivity test
#' # parameters <- build_parameter(param, method = "stest", s_interval = 10)
#'
#' # CMA-ES calibration
#' # parameters <- build_parameter(param, method = "cmaes")
#'
#' @export
#' @importFrom magrittr %>%

build_parameter <- function(param, method = c("boot", "cmaes", "stest"),
                            nboot = 1000, s_interval = 10) {
  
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
  
  rings3_par <- c("r0","kb","Ea","Eaw","tf","res","m0","Km","dd_a","mu_b","f_phloem",
                  "ttl","t_pw","pz_a","pz_b","ez_a","ez_a0","ez_b","ez_b0",
                  "tz_a","tz_b","sigma_a","sigma","fd","gasym","tal",
                  "rho_w","rho_pw","Cbase")
  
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
    
    inherits(param_list) <- "cmaes_par_input"
    return(param_list)
  }
  
  ## =========================
  ## BOOTSTRAP METHOD
  ## =========================
  if (method == "boot") {
    
    if (!is.numeric(nboot) || length(nboot) != 1 || nboot < 1) {
      stop("nboot must be a positive integer.")
    }
    
    param_list <- vector("list", nboot)
    
    # Case: default only
    if (nboot == 1) {
      param_list[[1]] <- setNames(
        as.list(param_df$default_value),
        param_df$parameter
      )
      
    } else {
      
      for (k in seq_len(nboot)) {
        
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
    
    inherits(param_list) <- "boot_par_input"
    return(param_list)
  }
  
  ## =========================
  ## SENSITIVITY TEST METHOD
  ## =========================
  if (method == "stest") {
    
    if (!is.numeric(s_interval) || length(s_interval) != 1 || s_interval < 2) {
      stop("s_interval must be >= 2.")
    }
    
    if (is_vsm) {
      warning("Ensure Tfs and Wfs bounds are sequential for VSM sensitivity test.")
    }
    
    para_full <- setNames(as.list(param_df$default_value), param_df$parameter)
    
    stest_par_names <- param_df$parameter[!param_df$is_fixed]
    
    param_list <- vector("list", length(stest_par_names))
    
    for (i in seq_along(stest_par_names)) {
      
      pname <- stest_par_names[i]
      
      lb <- param_df$lower_bnd[param_df$parameter == pname]
      ub <- param_df$upper_bnd[param_df$parameter == pname]
      
      if (is.na(lb) || is.na(ub)) {
        stop("Bounds cannot be NA for parameter: ", pname)
      }
      
      values <- seq(lb, ub, length.out = s_interval)
      
      param_list_i <- vector("list", s_interval)
      
      for (k in seq_len(s_interval)) {
        
        param_k <- insert_cali_par(values[k], pname, para_full)
        
        if (is_vsm) {
          param_list_i[[k]] <- reorder_para_vsm(param_k)
        } else {
          param_list_i[[k]] <- param_k
        }
      }
      
      param_list[[i]] <- param_list_i
    }
    
    names(param_list) <- paste0("test.", stest_par_names)
    inherits(param_list) <- "sensitivity_par_input"
    return(param_list)
  }
  
  stop("Unsupported method.")
}
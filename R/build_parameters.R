#' Build Parameter Sets for the VSM and RINGS3 Models
#'
#' Converts parameters saved in CSV format into structured parameter sets for
#' use in the VSM and RINGS3 models.
#'
#' @param param A data frame containing parameter settings read from a standard 
#'  CSV file.
#' @param method Character. Method to build parameter sets for calibration or sensitivity 
#'  testing. Must be one of \code{"cmaes"}, \code{"mc"}, \code{"oat"}, or
#'  \code{"morris"} (default: \code{"cmaes"}).
#' \itemize{
#'   \item \code{"mc"}: Monte Carlo random sampling of parameter sets within
#'   user-defined bounds, for \code{method = "mc"} in
#'   \code{\link{vsm_calibration}} or \code{\link{rings3_calibration}}.
#'   \item \code{"cmaes"}: Generates a structured parameter input for use with 
#'   \code{\link{vsm_calibration}} or \code{\link{rings3_calibration}}.
#'   \item \code{"oat"}: Construct parameter sets for a local one-at-a-time
#'   sensitivity test, in which each non-fixed parameter is varied across its
#'   bounds while all other parameters are held at their default values, with
#'   \code{\link{vsm_sens_test}} or \code{\link{rings3_sens_test}}.
#'   \item \code{"morris"}: Construct one-at-a-time trajectories for the Morris
#'   global screening method (Morris, 1991), in which elementary effects of each
#'   non-fixed parameter are evaluated at multiple randomly selected points
#'   across the parameter space, with \code{\link{vsm_sens_test}} or
#'   \code{\link{rings3_sens_test}}.
#' }
#' @param s_points Integer (>= 2). Number of uniformly spaced sampling points used for
#'   sensitivity testing when \code{method = "oat"} (default: \code{10}).
#'   Values greater than \code{25} are not recommended.
#' @param n_sets Integer (>= 1). Number of parameter sets for Monte Carlo calibration (default: \code{1000}).
#' Use \code{n_sets = 1} to return default parameter settings.
#' 
#' @param n_traj Integer (>= 2). Number of Morris trajectories when
#'   \code{method = "morris"} (default: \code{10}). Each trajectory requires
#'   (number of non-fixed parameters + 1) model runs.
#' @param n_levels Even integer (>= 2). Number of levels of the Morris grid
#'   when \code{method = "morris"} (default: \code{6}).
#'   
#' @return A structured list of parameter sets:
#' \describe{
#'   \item{\code{cmaes}}{Object of class \code{"cmaes_par_input"} for CMA-ES calibration.}
#'   \item{\code{mc}}{Object of class \code{"mc_par_input"} for Monte Carlo calibration.}
#'   \item{\code{oat}}{Object of class \code{"oat_par_input"} for the local one-at-a-time sensitivity test.}
#'   \item{\code{morris}}{Object of class \code{"morris_par_input"} for Morris screening.}
#' }
#'
#' @details
#' Template parameter files are shipped in the package's \code{extdata} folder:
#' \code{VSM_parameter_sheet.csv} and \code{RINGS3_parameter_sheet.csv}. 
#' Locate them with
#' \code{system.file("extdata", "VSM_parameter_sheet.csv", package = "virtualRings")},
#' and copy and edit them for your own sites.
#' The same default parameter sets are also provided as package datasets
#' \code{\link{vsm_param}} and \code{\link{rings3_param}}, which can be loaded
#' directly with \code{data(vsm_param)} and \code{data(rings3_param)}.
#' The default values in \code{VSM_parameter_sheet.csv} are the White Mountains
#' bristlecone pine (\emph{Pinus longaeva}) parameters of Anchukaitis et al.
#' (2020).
#'
#' For VSM, the initial soil moisture \code{Wo} is treated differently from
#' other parameters. When \code{Wo} is not fixed, its \code{lower_bnd} and
#' \code{upper_bnd} are fractions (0-1) of the range between \code{Wmin} and
#' \code{Wmax}: a fraction \eqn{f} is sampled and converted to
#' \eqn{Wo = Wmin + f (Wmax - Wmin)}, so that the initial soil moisture always
#' lies between the wilting point and field capacity of the same parameter set.
#' With the default bounds (0 and 1), \code{Wo} is thus sampled uniformly
#' between \code{Wmin} and \code{Wmax}. Its \code{default_value} is the initial
#' soil moisture (v/v) itself, used when \code{Wo} is fixed, for the default
#' parameter set (\code{n_sets = 1}), and as the starting point of CMA-ES.
#'
#' The default values in \code{RINGS3_parameter_sheet.csv} are the Tornetrask
#' Scots pine (\emph{Pinus sylvestris}) parameters of Friend et al. (2022).
#'
#' @references
#' \insertRef{anchukaitis2020}{virtualRings}
#'
#' \insertRef{friend2022}{virtualRings}
#'
#' \insertRef{morris1991}{virtualRings}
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
#' # For a local one-at-a-time sensitivity test
#' param_input_oat <- build_parameter(vsm_param, method = "oat", s_points = 10)
#' 
#' # For Morris global screening (requires the 'sensitivity' package)
#' param_input_morris <- build_parameter(vsm_param, method = "morris", n_traj = 10)
#' 
#' @export
#' @importFrom magrittr %>%

build_parameter <- function(param, method = c("cmaes", "mc", "oat", "morris"), n_sets = 1000,
                            s_points = 10, n_traj = 10, n_levels = 6) {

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

  ## VSM initial soil moisture (Wo): when not fixed, its bounds are fractions
  ## (0-1) of the range between Wmin and Wmax, so that sampled Wo always lies
  ## within this range. A fixed Wo uses default_value (v/v) directly.
  wo_row <- which(param_df$parameter == "Wo")
  wo_sampled <- is_vsm && !param_df$is_fixed[wo_row]
  if (wo_sampled &&
      (param_df$lower_bnd[wo_row] < 0 || param_df$upper_bnd[wo_row] > 1)) {
    stop("The bounds of 'Wo' must be within 0-1: when not fixed, 'Wo' is sampled ",
         "as a fraction of the range between 'Wmin' and 'Wmax'.")
  }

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

    if (is_vsm) {
      if (wo_sampled) {
        # Start from the default Wo, expressed as a fraction of the initial Wmin-Wmax range
        wmin0 <- param_df$initial[param_df$parameter == "Wmin"]
        wmax0 <- param_df$initial[param_df$parameter == "Wmax"]
        f0 <- (param_df$default_value[wo_row] - wmin0) / (wmax0 - wmin0)
        param_df$initial[wo_row] <- min(max(f0, param_df$lower_bnd[wo_row]),
                                        param_df$upper_bnd[wo_row])
      } else {
        param_df$initial[wo_row] <- param_df$default_value[wo_row]
      }
    }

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
          if (wo_sampled) param_k <- wo_from_fraction(param_k)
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
  ## SENSITIVITY TEST METHODS
  ## =========================
  
  ## Local one-at-a-time (OAT) sensitivity test
  if (method == "oat") {
    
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
          if (stest_par_i == "Wo") param_k <- wo_from_fraction(param_k)
          param_list_i[[k]] <- reorder_para_vsm(param_k)
        } else {
          param_list_i[[k]] <- param_k
        }
      }
      
      param_list[[i]] <- param_list_i
    }
    
    names(param_list) <- paste0("test.", stest_par_names)
    class(param_list) <- "oat_par_input"
    return(param_list)
  }
  
  ## Morris global one-at-a-time sensitivity test
  if (method == "morris") {
    
    if (!is.numeric(n_traj) || length(n_traj) != 1 || n_traj < 2 || n_traj != round(n_traj)) {
      stop("n_traj must be an integer >= 2.")
    }
    if (!is.numeric(n_levels) || length(n_levels) != 1 || n_levels < 2 || n_levels %% 2 != 0) {
      stop("n_levels must be an even integer >= 2.")
    }
    
    free_df <- param_df[!param_df$is_fixed, ]
    
    # One-at-a-time trajectories (Morris 1991)
    design <- sensitivity::morris(model = NULL, factors = free_df$parameter, r = n_traj,
                                  design = list(type = "oat", levels = n_levels,
                                                grid.jump = n_levels / 2),
                                  binf = free_df$lower_bnd, bsup = free_df$upper_bnd,
                                  scale = TRUE)$X
    int_par <- free_df$parameter[free_df$data_type == "integer"]
    design[, int_par] <- round(design[, int_par])
    
    para_full <- setNames(as.list(param_df$default_value), param_df$parameter)
    param_sets <- lapply(seq_len(nrow(design)), function(i) {
      param_i <- insert_cali_par(design[i, ], free_df$parameter, para_full)
      if (!is_vsm) return(param_i)
      if (wo_sampled) param_i <- wo_from_fraction(param_i)
      reorder_para_vsm(param_i)
    })
    
    # Group parameter sets by trajectory, as in the OAT structure
    traj <- rep(seq_len(n_traj), each = nrow(free_df) + 1)
    param_list <- split(param_sets, traj)
    names(param_list) <- paste0("traj.", seq_len(n_traj))
    
    # Bounds are needed to scale elementary effects
    attr(param_list, "lower_bnd") <- setNames(free_df$lower_bnd, free_df$parameter)
    attr(param_list, "upper_bnd") <- setNames(free_df$upper_bnd, free_df$parameter)
    # Sampled fractions of Wo, used instead of Wo (v/v) to compute elementary effects
    if (wo_sampled) attr(param_list, "wo_frac") <- as.numeric(design[, "Wo"])
    class(param_list) <- "morris_par_input"
    
    return(param_list)
  }
  
  stop("Unsupported method.")
}
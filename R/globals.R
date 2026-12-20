#' Global variable declarations for virtualRings package
#'
#' This file declares global variables to satisfy R CMD check.
#' Variables fall into three categories:
#' 1. Parameters dynamically extracted from parameter lists via list2env()
#' 2. Non-standard evaluation (NSE) variables from dplyr/tidyverse operations
#' 3. Standard R functions that should be imported from base packages
#'
#' @noRd

# ==============================================================================
# MODEL PARAMETERS (extracted from parameter lists at runtime)
# ==============================================================================

utils::globalVariables(c(
  # VSM growth model parameters
  "b1", "b4", "b5", "b6", "b7", "b8", "b9", "b10", "b11", "b14", "b15",
  
  # Temperature response function parameters
  "Tf1", "Tf2", "Tf3", "Tf4",
  
  # Moisture response function parameters
  "Wf1", "Wf2", "Wf3", "Wf4", "Wmin", "Wmax",
  
  # Soil and root parameters
  "rootd", "a1", "a2", "K1",
  
  # Thresholds and initial conditions
  "Tg", "Tm", "Wo", "SNo",
  
  # Other parameters
  "K9", "K10", "K4", "ndc",
  
  # Transpiration and water balance parameters
  "k1", "k2", "k3", "Pmax", "rated",
  
  # Snow parameters
  "SNmt", "SNr",
  
  # RINGS3 model parameters
  "tf", "dd_a", "pz_a", "pz_b", "sigma_a", "mu_b", "gasym", "sigma",
  "fd", "tal", "ttl", "t_pw", "rho_w", "f_phloem", "ez_a", "ez_b",
  "tz_a", "tz_b", "m0", "Cbase", "Km", "res", "itermax",
  
  # Growth rate parameters
  "r0", "Ea", "Eaw", "kb",
  
  # ==============================================================================
  # NSE VARIABLES (from dplyr, ggplot2, and data manipulation)
  # ==============================================================================
  
  # Column names used in dplyr/tidyverse operations
  "year", "n_days", "doy", "clim", "DOY",  "rate", "lo", "hi",
  "ID", "Var2", "value", "med", "med_label", "Year", "variable", "type",
  "VSM", "RINGS3", "VSM_phase2", "RINGS3_wall",
  "P5", "P50", "P95", "param", "mu_star", "mu_star_lo", "mu_star_hi",
  
  # Variables from climate data
  "Temp",
  
  # Other data frame column names
  "sd", "n"
))

# Note: The following are base R or package functions that should be imported
# in NAMESPACE rather than declared as global variables:
# - setNames, rnorm, runif, quantile, median, cor, sd, na.omit, tail, lm
# - matplot, sigma
# - leap_year (from lubridate)
# - %>%, group_by, summarise, tibble, sym (from dplyr/tidyverse)
# - ring3_calc_dormancy (internal package function)
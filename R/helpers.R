#' Reorder Parameters for VSM Model (Internal).
#' 
#' Reorder Tf1-Tf4, and Wf1-Wf4 parameters to ensure that Tf(Wf)1 represents the smallest and Tf(Wf)4 the largest value.
#' 
#' @param parameter_list A list of parameters to be used for the VSM.
#' 
#' @return A list of re-ordered parameters.
#' @keywords internal

reorder_para_vsm <- function(parameter_list){
  Tfs <- unlist(parameter_list[c("Tf1", "Tf2", "Tf3", "Tf4")])
  Wfs <- unlist(parameter_list[c("Wf1", "Wf2", "Wf3", "Wf4")])
  
  Tfs_order <- Tfs[order(Tfs, decreasing = F)]
  Wfs_order <- Wfs[order(Wfs, decreasing = F)]
  
  parameter_list["Tf1"] <- as.numeric(Tfs_order[1])
  parameter_list["Tf2"] <- as.numeric(Tfs_order[2])
  parameter_list["Tf3"] <- as.numeric(Tfs_order[3])
  parameter_list["Tf4"] <- as.numeric(Tfs_order[4])
  
  parameter_list["Wf1"] <- as.numeric(Wfs_order[1])
  parameter_list["Wf2"] <- as.numeric(Wfs_order[2])
  parameter_list["Wf3"] <- as.numeric(Wfs_order[3])
  parameter_list["Wf4"] <- as.numeric(Wfs_order[4])
  
  return(parameter_list)
}

#' Linear Scaling of Parameters for CMA-ES Calibration.
#' 
#' @param x Numeric vector. A vector of parameters to be scaled.
#' @param min Numeric vector. A vector of lower bounds on the parameters to be scaled.
#' @param max Numeric vector. A vector of upper bounds on the parameters to be scaled.
#' @param scale_factor Numeric. Scale factor (default: \code{10}).
#' 
#' @return A vector of scaled parameters.
#'  
#' @keywords internal

linearscaling <- function(x, min, max, scale_factor = 10){
  (x - min) / (max - min) * scale_factor
}

#' Inverse Scaling of Parameters for CMA-ES Calibration.
#' 
#' @param x Numeric vector. A vector of scaled parameters.
#' @param min Numeric vector. A vector of lower bounds on the parameters to be scaled.
#' @param max Numeric vector. A vector of upper bounds on the parameters to be scaled.
#' @param scale_factor Numeric. Scale factor (default: \code{10}).
#' 
#' @return A vector of inverse-scaled parameters.
#' @keywords internal

inv_linearscaling <- function(x, min, max, scale_factor = 10){
  x * (max - min) / scale_factor + min
}

#' Reinsert Parameters to be Calibrated into the List.
#' 
#' @param cali_par Numeric. A vector of parameters to be calibrated.
#' @param cali_names Character. A vector of parameter names to be calibrated.
#' @param full_par_list A list of parameters (equivalent to one member of the list returned from \code{build_parameter()}).
#' 
#' @return A list of parameters with new calibration parameters inserted.
#' @keywords internal

insert_cali_par <- function(cali_par,
                            cali_names,
                            full_par_list
){
  full_par_list[cali_names] <- as.list(cali_par)
  return(full_par_list)
}

#' Calculate Input Temperature and precipitation-Dependent Growth Rate for the RINGS3 Model.
#' 
#' This function converts the unitless growth rate of the VSM model to the rate with units for the RINGS3 model.
#'
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (Celsius).
#'  Data for day 366 must be provided for leap years. The 366th row should be \code{NA} for non-leap years.
#' @param vsm_out A listing containing the output of the VSM (a 'vsm_out' object).
#' @param rings3_gr_param A list containing parameters for calculating growth rate in RINGS3.
#' @param method Character. Method to generate moisture and temperature limited growth rate.
#' Must be one of (default: \code{"nonlinear"}):
#' \itemize{
#'   \item{\code{"linear"}: The unitless rates in VSM are linearly scaled according 
#'   to the rates in the Tf1 and Tf2 range to match the magnitude of rates. This will compress 
#'   the peak growth rate relative to RINGS3 rate which is based on the Boltzmann-Arrhenius approach. 
#'   Finally scaled growth rates will also be forced to be zero in days where the overall VSM rate is zero.}
#'   \item{\code{"nonlinear"}: The unitless rates in VSM are (non-linearly) scaled according 
#'   to the conversion equation (obtained from grow rate calculations in VSM and RINGS3) in the Tf1 and Tf2 range.
#'   This option will force the final slcaed rates identical to the RINGS3 rates in the Tf1-Tf2 range. 
#'   Similar to the \code{"linear"} method, the maximum of scaled growth rate may be smaller than that for 
#'   the RINGS3 rate and a rate of zero will be assigned in days where the overall VSM rate is zero.}
#'   \item{\code{"hybrid1"}: A biologically realistic multiplicative combination, e.g., Gnew = GT_rings3 × GM_vsm, 
#'   where Gnew is the newly scaled growth rate; GT_rings3 is the RINGS3 rate; GM_vsm is 
#'   the relative moisture-limited rate (range: 0-1) calculated by VSM.}
#'   \item{\code{"hybrid2"}: Same as \code{"hybrid1"}, but Gnew = GT_rings3 × GM_vsm * GE_vsm, where 
#'   GE_vsm is the energy related growth rate in VSM, proportional to normalized day length.}}
#' @param make_plot Logical. Whether plot the comparison of the VSM and RINGS3 growth rates (default: \code{FALSE}).
#' 
#' @return A list containing VSM-RINGS3 coupled growth rate (accounting for the impact of temperature and precipitation).
#' 
#' @examples
#' x <- vsm2rings3_growth_rate(Temp, vsm_out, rings3_gr_param, method = "nonlinear", make_plot = FALSE)
#' 
#' @keywords internal

vsm2rings3_growth_rate <- function(Temp, vsm_out, rings3_gr_param, method = "nonlinear",
                                   make_plot = FALSE){ 

  # Error checks
  if(inherits(vsm_out) != "vsm_out"){
    stop("The input vsm_out must be a 'vsm_out' object.")
  }
  
  if(!method %in% c("linear", "nonlinear", "hybrid1", "hybrid2")){
    stop("Method must one of: 'linear', 'nonlinear', 'hybrid1', and 'hybrid2'.")
  }
  
  list2env(rings3_gr_param, envir = environment())
  
  # Load vsm rates
  #for (cyear in 1:ncol(Temp)){
  #  for (kday in 1:366) {
  #    GrT[kday,cyear] = piece_wise_growth_rate(Temp[kday,cyear], para = T_thresh)
  #  }
  #}
  GrT <- vsm_out$GrT
  Gr <- vsm_out$Gr
  GrW <- vsm_out$GrW
  # GrE is a length of 366 matrix, need to convert it to a n*year matrix
  GrE <- matrix(rep(vsm_out$GrE, ncol(Gr)), ncol = ncol(Gr), byrow = FALSE)

  T_thresh <- c(vsm_out$parameters$Tf1, vsm_out$parameters$Tf2, vsm_out$parameters$Tf3, vsm_out$parameters$Tf4)
  
  # Calculate temperature-dependent growth rate in the RINGS3 model
  GrT_rings3 <- rings3_growth_rate(Temp, gr_parameters = rings3_gr_param)$r_radial
  GrT_rings3_w <- rings3_growth_rate(Temp, gr_parameters = rings3_gr_param)$r_wall
  
  #############################
  ### Scale the temperature-dependent growth rate (relative GrT) in the VSM model to rate with unit.
  
  ### Note that GrT_rings3 is a monotonic function of Temp, but GrT_vsm is a modal function of Temp.
  # This assumption actually can be invalid when temperature is too high according to 
  #  Michaletz (2018), https://doi.org/10.1111/nph.15015.
  # Instead, the assumption of VSM, the piece-wise linear function, is more likely
  #  a proper representation of photosynthesis rate in response to temperature.
  # To keep the philosophy of VSM, we assume that all the valid rate(> 0) can be 
  #  converted to rate with unit using a single relationship obtained during the "region"
  #  where both Gr_rings3 and Gr_vsm increase monotonically with Temp, i.e., between Tf1 and Tf2.
  
  ## Option 1: Nonlinear method:
  # Here is some mathematical derivations that bridge two growth rates:
  # r = r0 * exp(-Ea / (kb * t)) / exp(-Ea / (kb * (tf + 10)))
  # This can be simplified to r = exp(-Ea / (kb * t)) * k0, where k0 = r0 / exp(-Ea/ (kb * (tf + 10)))
  # So, log(r / k0) = -Ea / (kb * t)
  # t = -Ea / (log(r / k0) * kb), in Kelvin degrees
  
  # On the other hand, 
  # GrT = (t - T_thresh[1])/(T_thresh[2] - T_thresh[1])
  # If define k1 = T_thresh[2] - T_thresh[2], then GrT = (t - T_thresh[1]) / k1
  # t = GrT * k1 + T_thresh[1], in Celsius degrees
  
  # So, GrT * k1 + T_thresh[1] + 273.15 = -Ea / (log(r / k0) * kb)
  # log(r / k0) = -Ea / ((GrT * k1 + T_thresh[1] + 273.15) * kb)
  # r = exp(-Ea / ((GrT * k1 + T_thresh[1] + 273.15) * kb)) * k0, this is the conversion function
  
  ## Option 2: Linear method:
  # point1: the smallest GrT point in the Tf1-Tf2 range (GrT_min, GrT_rings3_1)
  # point2: the largest GrT point in the Tf1-Tf2 range (GrT_max, GrT_rings3_2)
  # linear model based on points 1&2 can be used for conversion.
  
  # GrT_mod saves temperature-growth rates between Tf1 and Tf2
  GrT_mod <- GrT
  GrT_mod[Temp > T_thresh[2] | Temp < T_thresh[1]] <- NA
  
  if (method == "nonlinear") {
    # Scaling parameters during the Tf1-Tf2 "region"
    k0 <- r0 / exp(-Ea/ (kb * (tf + 10))) # radial growth
    k0w <- 1 / exp(-Eaw/ (kb * (tf + 10))) # for wood density
    k1 <- T_thresh[2] - T_thresh[1]
    
    GrT_mod_unit <-  exp(-Ea / ((GrT_mod * k1 + T_thresh[1] + 273.15) * kb)) * k0
    GrT_unit <-  exp(-Ea / ((GrT * k1 + T_thresh[1] + 273.15) * kb)) * k0
    Gr_unit <-  exp(-Ea / ((Gr * k1 + T_thresh[1] + 273.15) * kb)) * k0
    
    GrT_unit[GrT == 0] <- 0
    Gr_unit[GrT == 0 | Gr == 0] <- 0

    GrT_mod_unit_w <-  exp(-Eaw / ((GrT_mod * k1 + T_thresh[1] + 273.15) * kb)) * k0w
    GrT_unit_w <-  exp(-Eaw / ((GrT * k1 + T_thresh[1] + 273.15) * kb)) * k0w
    Gr_unit_w <-  exp(-Eaw / ((Gr * k1 + T_thresh[1] + 273.15) * kb)) * k0w
    
    GrT_unit_w[GrT == 0] <- 0
    Gr_unit_w[GrT == 0 | Gr == 0] <- 0
    
  } else if (method == "linear") {
    points <- tibble(GrT = c(GrT_mod[which.max(GrT_mod)], GrT_mod[which.min(GrT_mod)]),
                        GrTrings3 = c(GrT_rings3[which.max(GrT_mod)],GrT_rings3[which.min(GrT_mod)]))
    lm_model <- lm(GrTrings3 ~ GrT, data = points)
    kl <- lm_model$coefficients[2]
    al <- lm_model$coefficients[1]
    
    # For wood
    points_w <- tibble(GrT = c(GrT_mod[which.max(GrT_mod)], GrT_mod[which.min(GrT_mod)]),
                     GrTrings3 = c(GrT_rings3_w[which.max(GrT_mod)],GrT_rings3_w[which.min(GrT_mod)]))
    lm_model_w <- lm(GrTrings3 ~ GrT, data = points_w)
    
    klw <- lm_model_w$coefficients[2]
    alw <- lm_model_w$coefficients[1]
    
    GrT_mod_unit <-  GrT_mod*kl + al
    GrT_unit <-  GrT*kl + al
    Gr_unit <-  Gr*kl + al
    
    GrT_mod_unit_w <-  GrT_mod*klw + alw
    GrT_unit_w <-  GrT*klw + alw
    Gr_unit_w <-  Gr*klw + alw
    
    GrT_unit[GrT == 0] <- 0
    Gr_unit[GrT == 0 | Gr == 0] <- 0
    
    GrT_unit_w[GrT == 0] <- 0
    Gr_unit_w[GrT == 0 | Gr == 0] <- 0
    
  } else if (method == "hybrid1") {
    GrW_scaled <- scales::rescale(GrW, to = c(0,1))
    Gr_unit <- GrT_rings3 * GrW_scaled
    Gr_unit_w <- GrT_rings3_w * GrW_scaled
  } else if (method == "hybrid2"){
    GrW_scaled <- scales::rescale(GrW, to = c(0,1))
    Gr_unit <- GrT_rings3 * GrW_scaled * GrE
    Gr_unit_w <- GrT_rings3_w * GrW_scaled * GrE
  } 
  
  # In this new version, we rescale Gr according to the range of GrT to avoid a wide range of Ea and Ewa
  if (method %in% c("linear", "nonlinear")) {
    Gr_unit <- scales::rescale(Gr_unit, to = c(min(GrT_unit, na.rm = T), max(GrT_unit, na.rm = T)))
    Gr_unit_w <- scales::rescale(Gr_unit_w, to = c(min(GrT_unit_w, na.rm = T), max(GrT_unit_w, na.rm = T)))
    
    out <- list(r_radial = Gr_unit,
                r_wall = Gr_unit_w,
                r_radial_T = GrT_unit,
                r_wall_T = GrT_unit_w)
  } else {
    out <- list(r_radial = Gr_unit,
                r_wall = Gr_unit_w)
  }
  
  class(out) <- "growth_rate"
  
  if (make_plot) { # Plot some basic graphs for comparison
    # Before conversion, compare temperature dependent growth rates for a single year: cyear = 1
    y1 <- GrT[,1]
    y2 <- GrW[,1]
    y3 <- Gr[,1]
    y4 <- GrE[,1]
    y5 <- scale(GrT_rings3[,1])
    y6 <- scale(GrT_rings3_w[,1])
    
    GrT_compare <- data.frame("DOY" = 1:366, "VSM_Gr" = y3, "VSM_GrT" = y1, "VSM_GrW" = y2, "VSM_GrE" = y4)
    GrT_compare_df <- reshape2::melt(GrT_compare, id= "DOY")
    GrT_compare_df$variable <- factor(GrT_compare_df$variable, levels = c("VSM_Gr", "VSM_GrT", "VSM_GrW", "VSM_GrE"))
    
    p1 <- ggplot2::ggplot(GrT_compare_df, ggplot2::aes(x = DOY, y = value, colour = variable)) +
      ggplot2::geom_line(linewidth = 0.5) + 
      ggplot2::ylab("Growth rate") + 
      ggplot2::scale_colour_manual(values = c("royalblue3", "#e41a1c", "orange", "forestgreen")) + 
      ggplot2::theme_bw() + 
      ggplot2::theme(aspect.ratio = 1, 
            plot.title = ggplot2::element_text(size = 9, face = "bold"),
            legend.position = c(0.2,0.8), 
            legend.title = ggplot2::element_blank(),
            legend.text = ggplot2::element_text(size = 8),
            legend.background = ggplot2::element_rect(fill = NA),
            legend.key.width = grid::unit(1,"line")) + 
      ggplot2::ggtitle("Relative VSM growth rates for Year 1")
    
    GrT_compare <- data.frame("DOY" = 1:366, "VSM_Gr" = scale(y3), "VSM_GrT" = scale(y1), 
                              "RINGS3_radial_rate" = y5, "RINGS3_wall_rate" = y6)
    GrT_compare_df <- reshape2::melt(GrT_compare, id= "DOY")
    GrT_compare_df$variable <- factor(GrT_compare_df$variable, levels = c("VSM_Gr", "VSM_GrT", 
                                                                          "RINGS3_radial_rate", "RINGS3_wall_rate"))
    
    p2 <- ggplot2::ggplot(GrT_compare_df, ggplot2::aes(x = DOY, y = value, colour = variable)) +
      ggplot2::geom_line(linewidth = 0.5) + 
      ggplot2::ylab("Scaled growth rate") + 
      ggplot2::scale_colour_manual(values = c("royalblue3", "#e41a1c", "orange", "forestgreen")) + 
      ggplot2::theme_bw() + 
      ggplot2::theme(aspect.ratio = 1, 
                     plot.title = ggplot2::element_text(size = 9, face = "bold"),
                     legend.position = c(0.2,0.8), 
                     legend.title = ggplot2::element_blank(),
                     legend.text = ggplot2::element_text(size = 8),
                     legend.background = ggplot2::element_rect(fill = NA),
                     legend.key.width = grid::unit(1,"line")) + 
      ggplot2::ggtitle("VSM and RINGS3 growth rates for Year 1")
    
    # Converted GrT
    if (method %in% c("nonlinear", "linear")) {
      # Relationship between GrT and GrT_rings3
      GrT_compare <- data.frame("DOY" = 1:366, "VSM" = GrT[,1], "RINGS3" = GrT_rings3[,1], 
                                "VSM_phase2" = GrT_mod[,1], "RINGS3_wall" = GrT_rings3_w[,1])
      
      p3 <- ggplot2::ggplot(GrT_compare) +
        ggplot2::geom_point(ggplot2::aes(x = VSM, y = RINGS3), colour = "gray50") + 
        ggplot2::geom_point(ggplot2::aes(x = VSM_phase2, y = RINGS3), colour = "royalblue3") + 
        ggplot2::xlim(c(0,1)) +
        ggplot2::ylab("RINGS3") + ggplot2::xlab("VSM") +
        ggplot2::theme_bw() + 
        ggplot2:: theme(aspect.ratio = 1, plot.title = ggplot2::element_text(size = 9, face = "bold")) + 
        ggplot2::ggtitle("Radial rate on Temp for Year 1")
      
      p4 <- ggplot2::ggplot(GrT_compare) +
        ggplot2::geom_point(ggplot2::aes(x = VSM, y = RINGS3_wall), colour = "gray50") + 
        ggplot2::geom_point(ggplot2::aes(x = VSM_phase2, y = RINGS3_wall), colour = "royalblue3") + 
        ggplot2::xlim(c(0,1)) +
        ggplot2::ylab("RINGS3") + ggplot2::xlab("VSM") +
        ggplot2::theme_bw() + 
        ggplot2:: theme(aspect.ratio = 1, plot.title = ggplot2::element_text(size = 9, face = "bold")) + 
        ggplot2::ggtitle("Wall rate on Temp for Year 1")
      
      GrT_compare <- data.frame("DOY" = 1:366, "VSM" = GrT_mod_unit[,1], "RINGS3" = GrT_rings3[,1])
      p5 <- ggplot2::ggplot(GrT_compare) +
        ggplot2::geom_abline(slope = 1, intercept = 0, colour = "#e41a1c") +
        ggplot2::geom_point(ggplot2::aes(x = VSM, y = RINGS3), colour = "royalblue3") + 
        ggplot2::ylab('RINGS3') + ggplot2::xlab('VSM') + 
        ggplot2::xlim(c(min(GrT_compare$VSM, na.rm = T), max(GrT_compare$VSM, na.rm = T))) + 
        ggplot2::ylim(c(min(GrT_compare$VSM, na.rm = T), max(GrT_compare$VSM, na.rm = T))) + 
        ggplot2::theme_bw() + 
        ggplot2::theme(aspect.ratio = 1, plot.title = ggplot2::element_text(size = 9, face = "bold")) + 
        ggplot2::ggtitle('Calibrated radial GR on Temp for Year 1')
      
      GrT_compare <- data.frame("DOY" = 1:366, "VSM" = GrT_mod_unit_w[,1], "RINGS3_wall" = GrT_rings3_w[,1])
      p6 <- ggplot2::ggplot(GrT_compare) +
        ggplot2::geom_abline(slope = 1, intercept = 0, colour = "#e41a1c") +
        ggplot2::geom_point(ggplot2::aes(x = VSM, y = RINGS3_wall), colour = "royalblue3") + 
        ggplot2::ylab('RINGS3') + ggplot2::xlab('VSM') + 
        ggplot2::xlim(c(min(GrT_compare$VSM, na.rm = T), max(GrT_compare$VSM, na.rm = T))) + 
        ggplot2::ylim(c(min(GrT_compare$VSM, na.rm = T), max(GrT_compare$VSM, na.rm = T))) + 
        ggplot2::theme_bw() + 
        ggplot2::theme(aspect.ratio = 1, plot.title = ggplot2::element_text(size = 9, face = "bold")) + 
        ggplot2::ggtitle('Calibrated wall GR on Temp for Year 1')
      
      # Converted Gr
      Gr_unit_df <- data.frame('DOY' = 1:366, 'type' = 'cali_Gr',
                               data.frame(t(apply(Gr_unit, 1, function(x){
                                 out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                 names(out) = c('P50', 'P5', 'P95')
                                 return(out)
                               }))))
      
      GrT_unit_df <- data.frame('DOY' = 1:366, 'type' = 'cali_GrT',
                                data.frame(t(apply(GrT_unit, 1, function(x){
                                  out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                  names(out) = c('P50', 'P5', 'P95')
                                  return(out)
                                }))))
      
      GrT_rings3_df <- data.frame('DOY' = 1:366, 'type' = 'RINGS3_GrT',
                                  data.frame(t(apply(GrT_rings3, 1, function(x){
                                    out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                    names(out) = c('P50', 'P5', 'P95')
                                    return(out)
                                  }))))
      
      Gr_compare <- rbind(Gr_unit_df, GrT_unit_df, GrT_rings3_df)
      Gr_compare$type <- factor(Gr_compare$type, levels = c("RINGS3_GrT", "cali_Gr", "cali_GrT"))
      
      p7 <- ggplot2::ggplot(Gr_compare, ggplot2::aes(x =DOY, y = P50, colour = type)) + 
        ggplot2::geom_line(linewidth = 1, show.legend = T) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = P5, ymax = P95, fill = type),  
                             alpha = 0.2, linewidth = 0.2, show.legend = T) + 
        ggplot2::scale_colour_manual(values = c('gray50', 'royalblue3', '#e41a1c')) + 
        ggplot2::scale_fill_manual(values = c('gray50', 'royalblue3', '#e41a1c')) + 
        ggplot2::ylab('Calibrate radial growth rate') +
        ggplot2::theme_bw() + 
        ggplot2::theme(aspect.ratio = 1, plot.title = ggplot2::element_text(size = 9, face = "bold"),
                       legend.position = 'bottom', legend.title = ggplot2::element_blank()) + 
        ggplot2::ggtitle('Radial growth rates for all years')
      
      Gr_unit_df <- data.frame('DOY' = 1:366, 'type' = 'cali_Gr',
                               data.frame(t(apply(Gr_unit_w, 1, function(x){
                                 out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                 names(out) = c('P50', 'P5', 'P95')
                                 return(out)
                               }))))
      
      GrT_unit_df <- data.frame('DOY' = 1:366, 'type' = 'cali_GrT',
                                data.frame(t(apply(GrT_unit_w, 1, function(x){
                                  out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                  names(out) = c('P50', 'P5', 'P95')
                                  return(out)
                                }))))
      
      GrT_rings3_df <- data.frame('DOY' = 1:366, 'type' = 'RINGS3_GrT',
                                  data.frame(t(apply(GrT_rings3_w, 1, function(x){
                                    out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                    names(out) = c('P50', 'P5', 'P95')
                                    return(out)
                                  }))))
      
      Gr_compare <- rbind(Gr_unit_df, GrT_unit_df, GrT_rings3_df)
      Gr_compare$type <- factor(Gr_compare$type, levels = c("RINGS3_GrT", "cali_Gr", "cali_GrT"))
      
      p8 <- ggplot2::ggplot(Gr_compare, ggplot2::aes(x =DOY, y = P50, colour = type)) + 
        ggplot2::geom_line(linewidth = 1, show.legend = T) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = P5, ymax = P95, fill = type),  
                             alpha = 0.2, linewidth = 0.2, show.legend = T) + 
        ggplot2::scale_colour_manual(values = c('gray50', 'royalblue3', '#e41a1c')) + 
        ggplot2::scale_fill_manual(values = c('gray50', 'royalblue3', '#e41a1c')) + 
        ggplot2::ylab('Calibrate wall growth rate') +
        ggplot2::theme_bw() + 
        ggplot2::theme(aspect.ratio = 1, plot.title = ggplot2::element_text(size = 9, face = "bold"),
                       legend.position = 'bottom', legend.title = ggplot2::element_blank()) + 
        ggplot2::ggtitle('Wall growth rates for all years')
    } else {
      # Converted Gr
      Gr_unit_df <- data.frame('DOY' = 1:366, 'type' = 'cali_Gr',
                               data.frame(t(apply(Gr_unit, 1, function(x){
                                 out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                 names(out) = c('P50', 'P5', 'P95')
                                 return(out)
                               }))))
      
      GrT_rings3_df <- data.frame('DOY' = 1:366, 'type' = 'RINGS3_GrT',
                                  data.frame(t(apply(GrT_rings3, 1, function(x){
                                    out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                    names(out) = c('P50', 'P5', 'P95')
                                    return(out)
                                  }))))
      Gr_compare <- rbind(Gr_unit_df, GrT_rings3_df)
      Gr_compare$type <- factor(Gr_compare$type, levels = c("RINGS3_GrT", "cali_Gr"))
      
      p7 <- ggplot2::ggplot(Gr_compare, ggplot2::aes(x =DOY, y = P50, colour = type)) + 
        ggplot2::geom_line(linewidth = 1, show.legend = T) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = P5, ymax = P95, fill = type),  
                             alpha = 0.2, linewidth = 0.2, show.legend = T) + 
        ggplot2::scale_colour_manual(values = c('gray50', '#e41a1c')) + 
        ggplot2::scale_fill_manual(values = c('gray50',  '#e41a1c')) + 
        ggplot2::ylab('Calibrate radial growth rate') +
        ggplot2::theme_bw() + 
        ggplot2::theme(aspect.ratio = 1, plot.title = ggplot2::element_text(size = 9, face = "bold"),
                       legend.position = 'bottom', legend.title = ggplot2::element_blank()) + 
        ggplot2::ggtitle('Radial growth rates for all years')
      
      Gr_unit_df <- data.frame('DOY' = 1:366, 'type' = 'cali_Gr_w',
                               data.frame(t(apply(Gr_unit_w, 1, function(x){
                                 out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                 names(out) = c('P50', 'P5', 'P95')
                                 return(out)
                               }))))
      
      GrT_rings3_df <- data.frame('DOY' = 1:366, 'type' = 'RINGS3_GrT_w',
                                  data.frame(t(apply(GrT_rings3_w, 1, function(x){
                                    out = t(quantile(x, probs = c(0.5, 0.05, 0.95), na.rm = T))
                                    names(out) = c('P50', 'P5', 'P95')
                                    return(out)
                                  }))))
      Gr_compare <- rbind(Gr_unit_df, GrT_rings3_df)
      Gr_compare$type <- factor(Gr_compare$type, levels = c("RINGS3_GrT_w", "cali_Gr_w"))
      
      p8 <- ggplot2::ggplot(Gr_compare, ggplot2::aes(x =DOY, y = P50, colour = type)) + 
        ggplot2::geom_line(linewidth = 1, show.legend = T) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = P5, ymax = P95, fill = type),  
                             alpha = 0.2, linewidth = 0.2, show.legend = T) + 
        ggplot2::scale_colour_manual(values = c('gray50', '#e41a1c')) + 
        ggplot2::scale_fill_manual(values = c('gray50',  '#e41a1c')) + 
        ggplot2::ylab('Calibrate wall growth rate') +
        ggplot2::theme_bw() + 
        ggplot2::theme(aspect.ratio = 1, plot.title = ggplot2::element_text(size = 9, face = "bold"),
                       legend.position = 'bottom', legend.title = ggplot2::element_blank()) + 
        ggplot2::ggtitle('Wall growth rates for all years')
    }
    
    p <- ggpubr::ggarrange(p1,p2, align = "hv")
    print(p)
    
    if (method %in% c("nonlinear", "linear")) {
      p <- ggpubr::ggarrange(p3,p4,p5,p6, align = "hv")
      print(p)
    }

    p <- ggpubr::ggarrange(p7,p8, align = "hv")
    print(p)
  }
  return(out)
}


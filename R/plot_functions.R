#' Plot Calibration Results
#'
#' @param x A `vsm_calibration_result` or `rings3_calibration_result` object.
#' @param plot_par Logical. Whether to plot distributions of calibrated 
#'  parameters (default: \code{TRUE}).
#' @param par Character vector. Names of parameters to plot. 
#'  If not defined:
#'  plot c("Tf1", "Tf2", "Tf3", "Tf4", "Wf1", "Wf2", "Wf3", "Wf4") 
#'  for a `vsm_calibration_result` object.
#'  plot all parameters if not defined for a `rings3_calibration_result` object.
#' @return No return value, called for side effects (plots of the calibration results).
#' 
#' @examples
#' \dontrun{
#' plot_calibration(vsm_cali)
#' }
#' 
#' @export
#' @importFrom magrittr %>%

plot_calibration <- function(x, plot_par = TRUE, par = NULL) {
  
  # Error checks
  if (!inherits(x, c("vsm_calibration_result", "rings3_calibration_result"))) {
    stop("Object must be of class 'vsm_calibration_result' or 'rings3_calibration_result'.")
  }
  if (!requireNamespace("reshape2", quietly = TRUE)) {
    stop("Package 'reshape2' is required for this function.")
  }
  if (ncol(x$best_paras) == 0) {
    warning("Nothing to plot: no valid results.")
    return(NULL)
  }
  if (is.null(par)) {
    if (inherits(x, "vsm_calibration_result")) {
      par <- c("Tf1", "Tf2", "Tf3", "Tf4", "Wf1", "Wf2", "Wf3", "Wf4")
    } else {
      par <- sub(".*\\.", "", names(which(apply(x$best_paras, 1, sd) != 0)))
    }
  }
  
  tr_ind = x$tr_ind
  
  capitalize <- function(s) {
    parts <- strsplit(s, " ", fixed = TRUE)[[1]]
    if (length(parts) == 0) return(s)
    paste(c(toupper(parts[1]), parts[-1]), collapse = " ")
  }
  
  model <- gsub("_", replacement = " ", class(x))
  model_title <- capitalize(model)
  
  # Plot simulated tree-ring data
  for (i in 1:length(tr_ind)) {
    ind <- tr_ind[i]
    
    sim_mat <- as.matrix(x$best_inx[[ind]])
    obs_ok <- !is.na(x$tr_obs[, ind])
    sim_mu <- colMeans(sim_mat[obs_ok, , drop = FALSE])
    sim_sd <- apply(sim_mat[obs_ok, , drop = FALSE], 2, sd)
    tr_df <- data.frame(sweep(sweep(sim_mat, 2, sim_mu), 2, sim_sd, "/"))
    
    tr_df$Year <- x$startYear:x$endYear
    tr_df_long <- reshape2::melt(tr_df, id = "Year")
    tr_df_long$type <- "Simulated"
    tr_obs <- tibble(Year = x$startYear:x$endYear, variable = "obs",
                     value = as.numeric(scale(x$tr_obs[,ind])), type = "Observed")
    tr_df_long <- rbind(tr_df_long, tr_obs)
    
    p1 <- ggplot2::ggplot(tr_df_long, ggplot2::aes(Year, value)) +
      ggplot2::geom_line(ggplot2::aes(group = variable, color = type, alpha = type, linewidth = type)) +
      ggplot2::scale_color_manual(values = c("Simulated" = "#4573b4", "Observed" = "#d73221")) +
      ggplot2::scale_alpha_manual(values = c("Simulated" = 0.3, "Observed" = 1)) +
      ggplot2::scale_linewidth_manual(values = c("Simulated" = 0.5, "Observed" = 0.8)) +
      ggplot2::theme_bw() +
      ggplot2::theme(legend.position = "inside",
                     legend.position.inside = c(0.98, 0.98),
                     legend.justification = c("right", "top"),
                     legend.key.width = grid::unit(1.8, "line"),
                     legend.key.height = grid::unit(0.7, "line"),
                     legend.background = ggplot2::element_rect(fill = "white", color = "black", linewidth = 0.2),
                     legend.title = ggplot2::element_blank()) +   
      ggplot2::ylab("Zscore") + 
      ggplot2::ggtitle(paste0(model_title, " for ", ind, ": timeseries and statistics"))
    #print(p1)
    
    # Plot r, rmse, and kge
    stat_long <- reshape2::melt(data.frame(x$best_stat[[ind]]), id = 0)
    
    p2 <- ggplot2::ggplot(stat_long, ggplot2::aes(x = value)) +
      ggplot2::geom_histogram(fill = "#4573b4", bins = 30) +
      ggplot2::facet_wrap(~variable, scales = "free", ncol = 3) +
      ggplot2::theme_bw()
    
    #print(p2)
    
    p_combined <- cowplot::plot_grid(p1, p2, ncol = 1,
                                     align = "v", axis = "lr", rel_heights = c(1.2, 1))
    
    print(p_combined)
  }
  
  
  if(plot_par) {
    # Plot parameters
    #par <- paste0("parameters.", par)
    par_df <- as.data.frame(t(x$best_paras[rownames(x$best_paras),]))
    par_all <- sub(".*\\.", "", colnames(par_df))
    
    par_df <- tibble::rownames_to_column(par_df, "ID") %>%
      tidyr::pivot_longer(-ID, names_to = "Var2", values_to = "value")
    par_df$Var2 <-  factor(sub(".*\\.", "", par_df$Var2), par_all)
    
    par_df <-  subset(par_df, Var2 %in% par)
    
    par_medians <- par_df %>%
      group_by(Var2) %>%
      summarise(
        med = median(value, na.rm = TRUE),
        is_integer = {
          v <- value[is.finite(value)]
          length(v) > 0 && all(v == round(v))
        },
        .groups = "drop"
      )
    
    par_medians$med_label <- mapply(
      function(med, is_integer) {
        if (is_integer) {
          as.character(round(med))
        } else {
          format(signif(med, 3), trim = TRUE, scientific = FALSE)
        }
      },
      par_medians$med,
      par_medians$is_integer
    )
    
    n_pages <- ceiling(length(par)/8)
    
    for (i in seq_len(n_pages)) {
      # plot
      p3 <- ggplot2::ggplot(par_df, ggplot2::aes(x = value)) +
        ggplot2::geom_histogram(fill = "#4573b4", bins = 30) +
        ggplot2::geom_vline(data = par_medians, ggplot2::aes(xintercept = med), 
                            color = "#d73221", linetype = "dashed", linewidth = 0.5) +
        ggplot2::geom_text(data = par_medians,
                           ggplot2::aes(x = med, y = Inf, label = med_label), 
                           inherit.aes = FALSE, color = "#d73221", vjust = 1.5, hjust = -0.1, size = 3.2) + 
        ggforce::facet_wrap_paginate(~Var2, scales = "free", ncol = 4, nrow = 2, page = i) +
        ggplot2::theme_bw() +
        ggplot2::theme(aspect.ratio = 1) +
        ggplot2::ggtitle((paste0(model_title, ": calibrated parameters", " (p.", i, "/", n_pages, ")")))
      print(p3)
    }
  }
}

#' Plot sensitivity test results
#'
#' @param x An object returned by either [vsm_sens_test()] or [rings3_sens_test()].
#' @param stat Character. Statistic metrics used to assess the performance of simulated tree rings.
#' Must be one of \code{"r"}, \code{"rmse"}, \code{"kge"} (default \code{"r"}).
#' @return No return value, called for side effects (plots of the sensitivity test).
#' 
#' @examples
#' \dontrun{
#' plot_sens_test(rings3_sens)
#' }
#' 
#' @export

plot_sens_test <- function(x, stat = "r") {
  # Error checks
  if (!inherits(x, c("vsm_sensitivity_test", "rings3_sensitivity_test"))) {
    stop("Object must be of inherits 'vsm_sensitivity_test' or 'rings3_sensitivity_test'. ")
  }
  
  if (!stat %in% c("r", "rmse", "kge")){
    stop("Stat must be 'r', 'rmse' or 'kge'.")
  }
  
  model <- toupper(sub("_.*", "", class(x)))
  x_df <- do.call("rbind", x)
  
  x_df$param <- factor(x_df$param, levels = sub(".*\\.", "", names(x)))
  n_pages <- ceiling(length(unique(x_df$param))/12)
  
  x_df <- x_df[, c("value", stat, "param")]
  x_df <- na.omit(x_df)
  for (i in seq_len(n_pages)) {
    p <- ggplot2::ggplot(x_df, ggplot2::aes(x = value, y = !!sym(stat))) +
      ggplot2::geom_line(color = "#d73221") +
      ggplot2::geom_point(color = "#4573b4") +
      ggplot2::theme_bw() +
      ggplot2::theme(aspect.ratio = 1) +
      ggplot2::ggtitle(paste0(model, ": Parameter sensitivity ", stat, ": (p.", i, "/", n_pages, ")"))
    
    if (stat == "r") {
      p <- p + ggplot2::coord_cartesian(ylim = c(-0.2, 1)) +
        ggforce::facet_wrap_paginate(~param, scales = "free_x", ncol = 4, nrow = 3, page = i)
    }
    
    if (stat == "kge") {
      p <- p + ggforce::facet_wrap_paginate(~param, scales = "free_x", ncol = 4, nrow = 3, page = i)
    }
    
    if (stat == "rmse") {
      p <- p + ggforce::facet_wrap_paginate(~param, scales = "free", ncol = 4, nrow = 3, page = i)
    }
    print(p)   
  }
}

#' Plot VSM Growth Rate Dynamics
#'
#' Plots the daily growth rates simulated by VSM: the temperature-related
#' (\code{GrT}), moisture-related (\code{GrW}), and day-length-related
#' (\code{GrE}) growth rates, and the overall growth rate
#' \code{Gr = GrE * min(GrT, GrW)}.
#'
#' @param x A \code{"vsm_out"} object returned by \code{\link{vsmR}}, or a
#'   \code{"vsm_calibration_result"} object returned by
#'   \code{\link{vsm_calibration}}. For a calibration result, lines show the
#'   median across the best simulations and shading shows the 20th to 80th
#'   percentiles.
#' @param year Integer vector or \code{NULL}. Years to plot. If \code{NULL}
#'   (default), all simulated years are used.
#' @param by_year Logical. If \code{FALSE} (default), growth rates are averaged
#'   over the selected years. If \code{TRUE}, each selected year is plotted in
#'   a separate panel (12 panels per page).
#' @return No return value, called for side effects (plots of the growth rates).
#'
#' @examples
#' \dontrun{
#' plot_vsm_growth(vsm_single_out)
#' plot_vsm_growth(vsm_calibration_mc, year = c(1959, 1967), by_year = TRUE)
#' }
#'
#' @export

plot_vsm_growth <- function(x, year = NULL, by_year = FALSE) {
  
  # Error checks
  if (inherits(x, "vsm_calibration_result")) {
    sims <- x$best_sim
  } else if (inherits(x, "vsm_out")) {
    sims <- list(x)
  } else {
    stop("'x' must be a 'vsm_out' or 'vsm_calibration_result' object.")
  }
  
  years <- sims[[1]]$startYear:sims[[1]]$endYear
  cols <- if (is.null(year)) seq_along(years) else match(year, years)
  if (anyNA(cols)) {
    stop("'year' must be within the simulation period.")
  }
  
  # Daily growth rates, either for each selected year or averaged over them
  gr_df <- do.call(rbind, lapply(seq_along(sims), function(k) {
    s <- sims[[k]]
    if (by_year) {
      do.call(rbind, lapply(cols, function(j) {
        data.frame(sim = k, Year = years[j], DOY = 1:366,
                   GrT = s$GrT[, j], GrW = s$GrW[, j], GrE = s$GrE, Gr = s$Gr[, j])
      }))
    } else {
      data.frame(sim = k, Year = NA, DOY = 1:366,
                 GrT = rowMeans(s$GrT[, cols, drop = FALSE], na.rm = TRUE),
                 GrW = rowMeans(s$GrW[, cols, drop = FALSE], na.rm = TRUE),
                 GrE = s$GrE,
                 Gr  = rowMeans(s$Gr[, cols, drop = FALSE], na.rm = TRUE))
    }
  }))
  gr_df <- tidyr::pivot_longer(gr_df, c("GrT", "GrW", "GrE", "Gr"),
                               names_to = "rate", values_to = "value")
  
  # Median and 20th-80th percentiles across the simulations
  gr_df <- gr_df %>%
    group_by(Year, DOY, rate) %>%
    summarise(med = median(value, na.rm = TRUE),
              lo = quantile(value, 0.2, na.rm = TRUE),
              hi = quantile(value, 0.8, na.rm = TRUE), .groups = "drop")
  gr_df$rate <- factor(gr_df$rate, levels = c("GrT", "GrW", "GrE", "Gr"))
  
  rate_cols <- c(GrT = "#d73221", GrW = "#4573b4", GrE = "#DAA520", Gr = "black")
  p <- ggplot2::ggplot(gr_df, ggplot2::aes(x = DOY, y = med, color = rate, fill = rate))
  if (length(sims) > 1) {
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi),
                                  alpha = 0.2, color = NA, na.rm = TRUE)
  }
  p <- p +
    ggplot2::geom_line(na.rm = TRUE) +
    ggplot2::scale_color_manual(values = rate_cols) +
    ggplot2::scale_fill_manual(values = rate_cols) +
    ggplot2::theme_bw() +
    ggplot2::theme(aspect.ratio = 0.7) +
    ggplot2::labs(x = "Day of year", y = "Growth rate", color = NULL, fill = NULL)
  
  if (!by_year) {
    print(p)
    return(invisible(NULL))
  }
  
  # One panel per year, up to 3 x 4 panels per page
  n_col <- min(3, length(cols))
  n_row <- min(4, ceiling(length(cols) / n_col))
  n_pages <- ceiling(length(cols) / (n_col * n_row))
  plots <- lapply(seq_len(n_pages), function(i) {
    pp <- p + ggforce::facet_wrap_paginate(~Year, ncol = n_col, nrow = n_row, page = i)
    if (n_pages > 1) pp <- pp + ggplot2::ggtitle(paste0("p.", i, "/", n_pages))
    pp
  })
  for (pp in plots) print(pp)
  return(invisible(NULL))
}
#' Plot Calibration Results
#'
#' Plots the simulated and observed chronologies with the distributions of
#' \code{r}, \code{rmse}, and \code{kge}, and the distributions of the
#' calibrated parameters.
#'
#' @param x A \code{"vsm_calibration_result"} or \code{"rings3_calibration_result"} object.
#' @param plot_par Logical. Whether to plot distributions of calibrated
#'   parameters (default: \code{TRUE}).
#' @param par Character vector or \code{NULL}. Names of parameters to plot. If
#'   \code{NULL} (default), \code{Tf1}-\code{Tf4} and \code{Wf1}-\code{Wf4} are
#'   plotted for VSM, and all non-fixed parameters for RINGS3.
#' @return No return value, called for side effects (plots of the calibration results).
#' 
#' @examples
#' \donttest{
#' set.seed(123)
#' # Read the VSM parameter sheet and the White Mountains example data
#' file_path <- system.file("extdata", "VSM_parameter_sheet.csv", package = "virtualRings")
#' vsm_param <- read.csv(file_path)
#' data(wmclim)
#' data(wmcrn)
#' clim_input <- build_climate_input(Temp = wmclim$Temp,
#'                                   Prec = wmclim$Prec,
#'                                   phi = wmclim$phi,
#'                                   syear = 1956,
#'                                   eyear = 1977)
#' wmcrn_input <- wmcrn[wmcrn$Year %in% 1956:1977, "trw", drop = FALSE]
#'
#' # Monte Carlo calibration of VSM with a small number of parameter sets
#' vsm_cali <- vsm_calibration(clim = clim_input,
#'                             parameters = build_parameter(vsm_param, method = "mc",
#'                                                          n_sets = 50),
#'                             method = "mc",
#'                             tr_obs = wmcrn_input,
#'                             tr_ind = "trw",
#'                             stat = "rmse",
#'                             nbest = 10)
#' plot_calibration(vsm_cali)
#' }
#' 
#' @export
#' @importFrom magrittr %>%

plot_calibration <- function(x, plot_par = TRUE, par = NULL) {
  
  # Error checks
  if (!inherits(x, c("vsm_calibration_result", "rings3_calibration_result"))) {
    stop("'x' must be a 'vsm_calibration_result' or 'rings3_calibration_result' object.")
  }
  if (!requireNamespace("reshape2", quietly = TRUE)) {
    stop("Package 'reshape2' is required for this function.")
  }
  if (ncol(x$best_paras) == 0) {
    warning("Nothing to plot: no valid results.")
    return(invisible(NULL))
  }
  if (is.null(par)) {
    if (inherits(x, "vsm_calibration_result")) {
      par <- c("Tf1", "Tf2", "Tf3", "Tf4", "Wf1", "Wf2", "Wf3", "Wf4")
    } else {
      par <- sub(".*\\.", "", names(which(apply(x$best_paras, 1, sd) != 0)))
    }
  }
  
  tr_ind <- x$tr_ind
  
  model <- toupper(sub("_.*", "", class(x)))
  
  # Plot simulated tree-ring data
  for (i in seq_along(tr_ind)) {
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
      ggplot2::ggtitle(paste0(model, ": calibration for ", ind))
    
    # Plot r, rmse, and kge
    stat_long <- reshape2::melt(data.frame(x$best_stat[[ind]]), id = 0)
    
    p2 <- ggplot2::ggplot(stat_long, ggplot2::aes(x = value)) +
      ggplot2::geom_histogram(fill = "#4573b4", bins = 30) +
      ggplot2::facet_wrap(~variable, scales = "free", ncol = 3) +
      ggplot2::theme_bw()
    
    p_combined <- cowplot::plot_grid(p1, p2, ncol = 1,
                                     align = "v", axis = "lr", rel_heights = c(1.2, 1))
    
    print(p_combined)
  }
  
  
  if (plot_par) {
    # Plot parameters
    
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
        ggplot2::ggtitle(paste0(model, ": calibrated parameters (p.", i, "/", n_pages, ")"))
      print(p3)
    }
  }
  return(invisible(NULL))
}

#' Plot Sensitivity Test Results
#'
#' For the local one-at-a-time (OAT) test, plots the performance metric
#' against the value of each tested parameter. For Morris screening, produces
#' two plots: the parameters ranked by \code{mu_star} with its bootstrap
#' interval (20th to 80th percentiles), and the \code{mu_star} versus \code{sigma} diagram.
#'
#' @param x An object returned by either [vsm_sens_test()] or [rings3_sens_test()].
#' @param stat Character. Metric to plot (default: \code{"r"}). Must be one of
#'   \code{"r"}, \code{"rmse"}, or \code{"kge"}, which evaluate simulated against
#'   observed chronologies. For Morris screening of RINGS3 with
#'   \code{check_median = TRUE}, \code{"median_<index>"} (e.g.,
#'   \code{"median_mxd"}; the median of the simulated tree-ring index) is also
#'   available.
#' @return No return value, called for side effects (plots of the sensitivity test).
#'
#' @examples
#' \donttest{
#' set.seed(123)
#' # Read the VSM parameter sheet and the White Mountains example data
#' file_path <- system.file("extdata", "VSM_parameter_sheet.csv", package = "virtualRings")
#' vsm_param <- read.csv(file_path)
#' data(wmclim)
#' data(wmcrn)
#' clim_input <- build_climate_input(Temp = wmclim$Temp,
#'                                   Prec = wmclim$Prec,
#'                                   phi = wmclim$phi,
#'                                   syear = 1956,
#'                                   eyear = 1977)
#' wmcrn_input <- wmcrn[wmcrn$Year %in% 1956:1977, "trw", drop = FALSE]
#'
#' # OAT test with 3 values per parameter
#' vsm_oat <- vsm_sens_test(clim = clim_input,
#'                          parameters = build_parameter(vsm_param, method = "oat",
#'                                                       s_points = 3),
#'                          tr_obs = wmcrn_input,
#'                          tr_ind = "trw")
#' plot_sens_test(vsm_oat)
#'
#' # Morris screening with 4 trajectories
#' vsm_morris <- vsm_sens_test(clim = clim_input,
#'                             parameters = build_parameter(vsm_param, method = "morris",
#'                                                          n_traj = 4),
#'                             tr_obs = wmcrn_input,
#'                             tr_ind = "trw")
#' plot_sens_test(vsm_morris, stat = "r")
#' }
#'
#' @export

plot_sens_test <- function(x, stat = "r") {
  # Error checks
  if (!inherits(x, c("vsm_oat", "rings3_oat", "vsm_morris", "rings3_morris"))) {
    stop("'x' must be an object returned by vsm_sens_test() or rings3_sens_test().")
  }
  
  # Morris screening
  if (inherits(x, c("vsm_morris", "rings3_morris"))) {
    
    if (!stat %in% unique(x$summary$stat)) {
      stop("'stat' must be one of: ", paste(unique(x$summary$stat), collapse = ", "), ".")
    }
    
    model <- toupper(sub("_.*", "", class(x)))
    s <- x$summary[x$summary$stat == stat & !is.na(x$summary$mu_star), ]
    s$param <- factor(s$param, levels = s$param[order(s$mu_star)])
    
    # Parameters ranked by mu_star
    p1 <- ggplot2::ggplot(s, ggplot2::aes(x = mu_star, y = param)) +
      ggplot2::geom_col(fill = "#4573b4") +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = mu_star_lo, xmax = mu_star_hi),
                             width = 0.3, na.rm = TRUE) +
      ggplot2::theme_bw() +
      ggplot2::theme(aspect.ratio = 1.5) +
      ggplot2::labs(title = paste0(model, ": Morris screening (", stat, "), overall influence"),
                    x = expression("Mean absolute elementary effect" ~ (mu^"*")),
                    y = "Model parameters")
    
    # mu_star versus sigma; points above the dashed line have strong
    # nonlinear or interaction effects
    p2 <- ggplot2::ggplot(s, ggplot2::aes(x = mu_star, y = sigma, label = param)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
      ggplot2::geom_point(color = "#d73221", na.rm = TRUE) +
      ggplot2::geom_text(size = 3, vjust = -0.7, check_overlap = TRUE, na.rm = TRUE) +
      ggplot2::theme_bw() +
      ggplot2::theme(aspect.ratio = 1) +
      ggplot2::labs(title = paste0(model, ": Morris screening (", stat, "), nonlinearity and interactions"),
                    x = expression("Mean absolute elementary effect" ~ (mu^"*")),
                    y = expression("Standard deviation of elementary effects" ~ (sigma)))
    
    print(p1)
    print(p2)
    return(invisible(NULL))
  }
  
  if (!stat %in% c("r", "rmse", "kge")){
    stop("'stat' must be one of: r, rmse, kge.")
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
      ggplot2::ggtitle(paste0(model, ": OAT sensitivity (", stat, ") (p.", i, "/", n_pages, ")"))
    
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
  
  return(invisible(NULL))
}

#' Plot VSM Growth Rate Dynamics
#'
#' Plots the daily growth rates simulated by VSM: the temperature-related
#' (\code{GrT}), moisture-related (\code{GrW}), and day-length-related
#' (\code{GrE}) growth rates, and the overall growth rate
#' \code{Gr = GrE * min(GrT, GrW * stm)}, where \code{stm} is the soil depth
#' modifier.
#'
#' @param x A \code{"vsm_out"} object returned by \code{\link{vsmR}}, or a
#'   \code{"vsm_calibration_result"} object returned by
#'   \code{\link{vsm_calibration}}.
#' @param year Integer vector or \code{NULL}. Years to plot. If \code{NULL}
#'   (default), all simulated years are used.
#' @param by_year Logical. If \code{FALSE} (default), the selected years are
#'   pooled: lines show the median and shading shows the 20th to 80th
#'   percentiles across years (and across the best simulations for a
#'   calibration result). If \code{TRUE}, each selected year is plotted in a
#'   separate panel, with shading across the best simulations for a calibration result.
#' @return No return value, called for side effects (plots of the growth rates).
#'
#' @examples
#' \donttest{
#' set.seed(123)
#' # Read the VSM parameter sheet and the White Mountains example data
#' file_path <- system.file("extdata", "VSM_parameter_sheet.csv", package = "virtualRings")
#' vsm_param <- read.csv(file_path)
#' data(wmclim)
#' data(wmcrn)
#' clim_input <- build_climate_input(Temp = wmclim$Temp,
#'                                   Prec = wmclim$Prec,
#'                                   phi = wmclim$phi,
#'                                   syear = 1956,
#'                                   eyear = 1977)
#' wmcrn_input <- wmcrn[wmcrn$Year %in% 1956:1977, "trw", drop = FALSE]
#'
#' # Growth rates of a single VSM run with the default parameters
#' vsm_single_out <- vsmR(Temp = wmclim$Temp,
#'                        Prec = wmclim$Prec,
#'                        phi = wmclim$phi,
#'                        syear = 1956,
#'                        eyear = 1977,
#'                        parameters = build_parameter(vsm_param, method = "mc",
#'                                                     n_sets = 1)[[1]])
#' plot_vsm_growth(vsm_single_out)
#' plot_vsm_growth(vsm_single_out, year = c(1959, 1967), by_year = TRUE)
#'
#' # Growth rates of the best simulations of a Monte Carlo calibration
#' vsm_cali <- vsm_calibration(clim = clim_input,
#'                             parameters = build_parameter(vsm_param, method = "mc",
#'                                                          n_sets = 50),
#'                             method = "mc",
#'                             tr_obs = wmcrn_input,
#'                             tr_ind = "trw",
#'                             stat = "rmse",
#'                             nbest = 10)
#' plot_vsm_growth(vsm_cali, year = c(1959, 1967), by_year = TRUE)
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
  
  # Median and 20th-80th percentiles of daily growth rates across simulations
  # (and across years if not by_year)
  q <- function(v) stats::quantile(v, c(0.5, 0.2, 0.8), na.rm = TRUE, names = FALSE)
  gr_df <- do.call(rbind, lapply(c("GrT", "GrW", "GrE", "Gr"), function(r) {
    # Array of day x year x simulation
    arr <- array(unlist(lapply(sims, function(s) {
      m <- if (r == "GrE") matrix(s$GrE, 366, length(years)) else s[[r]]
      m[, cols, drop = FALSE]
    })), c(366, length(cols), length(sims)))
    if (!by_year) arr <- array(arr, c(366, 1, length(cols) * length(sims)))
    qs <- apply(arr, c(1, 2), q)
    data.frame(Year = if (by_year) rep(years[cols], each = 366) else NA,
               DOY = 1:366, rate = r,
               med = c(qs[1, , ]), lo = c(qs[2, , ]), hi = c(qs[3, , ]))
  }))
  gr_df$rate <- factor(gr_df$rate, levels = c("GrT", "GrW", "GrE", "Gr"))
  
  rate_cols <- c(GrT = "#d73221", GrW = "#4573b4", GrE = "#DAA520", Gr = "black")
  p <- ggplot2::ggplot(gr_df, ggplot2::aes(x = DOY, y = med, color = rate, fill = rate))
  if (length(sims) > 1 || (!by_year && length(cols) > 1)) {
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi),
                                  alpha = 0.2, color = NA, na.rm = TRUE)
  }
  p <- p +
    ggplot2::geom_line(na.rm = TRUE) +
    ggplot2::scale_color_manual(values = rate_cols) +
    ggplot2::scale_fill_manual(values = rate_cols) +
    ggplot2::theme_bw() +
    ggplot2::theme(aspect.ratio = 0.7) +
    ggplot2::labs(title = "VSM: growth rates", x = "Day of year", y = "Growth rate", color = NULL, fill = NULL)
  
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
    if (n_pages > 1) pp <- pp + ggplot2::ggtitle(paste0("VSM: growth rates (p.", i, "/", n_pages, ")"))
    pp
  })
  for (pp in plots) print(pp)
  
  return(invisible(NULL))
}
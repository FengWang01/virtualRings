############################################################################################
# Examples for testing virtualRings (this name looks very cool to me).                     #
# Feng Wang, July 2025.                                                                    #
############################################################################################
### In this example file, I use daily temperature and precipitation close to the Tornestrask site.
### Daily climate data are obtained from the crujra.v.2.2/2.5 data set and are in .nc format.
### I currently use Temp from v2.2 (to be consistent with FORTRAN runs by Julie) and Prec from v2.5, 
### but in our papers I will use only v2.5.

############################################################################################
### Remove working space and load some requested packages/scripts.
rm(list = ls())

## packages
require(lubridate)
library(R.matlab)
library(dplyr)
library(future)
library(future.apply)
library(ncdf4)

package_url <- "https://cran.r-project.org/src/contrib/Archive/PCICt/PCICt_0.5-4.4.tar.gz"
install.packages(package_url, repos = NULL, type = "source")
library(PCICt)

## General
# To be exported
source('R/build_climate.R')
source('R/build_parameters.R')
source('R/build_parameters2.R')
source('R/clim_fillmiss.R')
source('R/day_length.R')
source("R/get_optimal.R")
source('R/long2short_dailyclim.R')
source('R/sim_vs_obs.R')
source('R/temp_filter.R')
source('R/plot_functions.R')

# Internal use
source('R/helpers.R')
source('R/cmaes_mod.R')

## For VSM
# To be exported
source('R/vsmR_v1.0.0.R')
source('R/calc_dormancy.R')
source("R/vsm_calibration.R")
source("R/vsm_sensitivity_test.R")
source("R/vsm_with_bootstrap.R")

# Internal use
source('R/piece_wise_growth_rate.R')
source("R/vsm_object_function.R")

## For RINGS3
# To be exported
source('R/rings3R_v1.2.0.R')
source('R/rings3_calibration.R')
source('R/rings3_cambial_dormancy.R')
source("R/rings3_sensitivity_test.R")
source('R/rings3_growth_rate.R')
source("R/rings3_sensitivity_test.R")
source('R/rings3_with_bootstrap.R')
source('R/vsm2rings3_growth_rate.R')

# Internal use
source('R/rings3_dist.R')
source('R/rings3_func.R')
source('R/rings3_object_function.R')

############################################################################################
### General settings
phi <- 68.26
syear <- 1901
eyear <- 2004
############################################################################################
### Read-in data
# Daily climate
temp <- nc_open("Data/crujra.v2.2.5d.tmp.1901-2020.365d_daily.noc_Torn.nc")
prec <- nc_open("Data/crujra.v2.5.5d.pre.1901-2020.365d_daily.noc_Torn.nc")

# Tree-ring chronology
crn <- read.csv("Data/Torn_crn.csv")
crn <- crn[crn$Year %in% c(1901:2004),]

# Simulation done by J. Edwards
rings3_fortran_JE <- read.csv('Data/RINGS3_Torn_TRWMXD.csv')

# Model parameters
vsm_param <- read.csv("Data/VSM_parameter_sheet.csv")
rings3_param <- read.csv("Data/RINGS3_parameter_sheet.csv")

############################################################################################
### Data preparation
temp_long <- ncvar_get(temp, varid = "tmp")-273.15
prec_long <- ncvar_get(prec, varid = "pre")

time <- ncvar_get(temp, varid = "time")
time_units <- ncatt_get(temp, "time", "units")$value
calendar <- ncatt_get(temp, "time", "calendar")$value

origin_date <- sub("days since ", "", time_units) 
time_secs <- time * 86400 

dates <- as.PCICt(time_secs, cal = calendar, origin = origin_date)

year <- as.numeric(format(dates, "%Y"))
doy <- as.numeric(format(dates, "%j"))
table(year)

## CRUJRA data only have 365 days and they are in long format.
## 1. Test long2short_dailyclim() that can convert long data format to short data format and fill data on day 366 with data on day 365 for leap years.
Temp_df <- data.frame(year = year, doy = doy, clim = temp_long)
Temp <- long2short_dailyclim(Temp_df)

Prec_df <- data.frame(year = year, doy = doy, clim = prec_long)
Prec <- long2short_dailyclim(Prec_df)

## 2. Use clim_fillmiss() function in case where some gaps exist in climate data.
## Randomly create some data gaps
Temp_miss <- Temp
set.seed(123)
missing_pos <- sample(1:length(Temp_miss), 100, replace = FALSE)
Temp_miss[missing_pos] <- NA

Temp_fill <- clim_fillmiss(clim = Temp_miss, outlier_bnd = c(-50,50), missing_flag = NA,
                           syear = 1901, eyear = 2020)

plot(Temp_fill[,2], type = 'l', ylim = c(-30,20))
lines(Temp_miss[,2], col = 2)

# Gap flag is -999.99 + method = "spline"
Temp_miss2 <- Temp_miss
Temp_miss2[missing_pos] <- -999.99
Temp_fill2 <- clim_fillmiss(clim = Temp_miss2, outlier_bnd = c(-50,50), missing_flag = NA,
                           syear = 1901, eyear = 2020, method = "spline")
plot(Temp_miss2[,2], type = 'l', ylim = c(-30,20))
lines(Temp_fill2[,2], col = 2)

## 3. Build climate input using build_climate_input() function
## Chronologies end in year 2004 so need to cut off climate matrices
Temp_sim <- Temp[,1:104]
Prec_sim <- Prec[,1:104]

# Input for VSM, this can also be entered for RIGNS3
vsm_clim_filtered <- build_climate_input(Temp = Temp_sim, Prec = Prec_sim, phi = phi, syear = syear, eyear = eyear, 
                                filter_Temp = TRUE, filter_type = 'A')

vsm_clim <- build_climate_input(Temp = Temp_sim, Prec = Prec_sim, phi = phi, syear = syear, eyear = eyear, 
                                         filter_Temp = FALSE)

# Input for RINGS3, this CANNOT be entered for VSM!!!
rings3_clim <- build_climate_input(Temp = Temp_sim, phi = phi, syear = syear, eyear = eyear, 
                                filter_Temp = FALSE)

## 4. Build parameters using using build_parameter() function
# For VSM:
# default parameters
vsm_param_default <- build_parameter(vsm_param, method = "boot", nboot = 1)

# random parameters for bootstrapping
vsm_param_boot <- build_parameter(vsm_param, method = "boot", nboot = 200)

# parameters for CMA-ES
vsm_param_cmaes <- build_parameter(vsm_param, method = "cmaes")

# parameters for sensitivity test
vsm_param_sens <- build_parameter(vsm_param, method = "stest")

# For RINGS3:
# default parameters
rings3_param_default <- build_parameter(rings3_param, method = "boot", nboot = 1)

# random parameters for bootstrapping
rings3_param_boot <- build_parameter(rings3_param, method = "boot", nboot = 200)

# parameters for CMA-ES
rings3_param_cmaes <- build_parameter(rings3_param, method = "cmaes")

# parameters for sensitivity test
rings3_param_sens <- build_parameter(rings3_param, method = "stest")

############################################################################################
### Run VSM
## 5. Run with default parameters using vsmR() function
vsm_run_default <- vsmR(Temp = vsm_clim$Temp, Prec = vsm_clim$Prec, phi = phi, syear = syear, eyear = eyear, 
                        parameters = vsm_param_default[[1]])

vsm_run_default_filtered <- vsmR(Temp = vsm_clim_filtered$Temp, Prec = vsm_clim_filtered$Prec, phi = phi, syear = syear, eyear = eyear, 
                        parameters = vsm_param_default[[1]])

# Compare two results
plot(vsm_run_default$trw, type = "l")
lines(vsm_run_default_filtered$trw, col = 2)

## 6. Run with default parameters using run_vsm_boot() function
# NOTE: I used "future" and "future.apply" package to run simulations parallel in N-1 cores
# N is the maximum number of cores in a PC.
# This always report a warning message(s) "'package:dplyr' may not be available when loading".
# But actually, all these scripts/models do not use dplyr.
# These messages shou;d be ignored.
vsm_run_default2 <- run_vsm_boot(Temp = vsm_clim$Temp, Prec = vsm_clim$Prec, phi = phi, syear = syear, eyear = eyear, 
                                  parameters = vsm_param_default)

vsm_run_default_filtered2 <- run_vsm_boot(Temp = vsm_clim_filtered$Temp, Prec = vsm_clim_filtered$Prec, phi = phi, syear = syear, eyear = eyear, 
                                 parameters = vsm_param_default)

vsm_run_bootstrap <- run_vsm_boot(Temp = vsm_clim$Temp, Prec = vsm_clim$Prec, phi = phi, syear = syear, eyear = eyear, 
                                 parameters = vsm_param_boot)

vsm_run_bootstrap_filtered <- run_vsm_boot(Temp = vsm_clim_filtered$Temp, Prec = vsm_clim_filtered$Prec, phi = phi, syear = syear, eyear = eyear, 
                                          parameters = vsm_param_boot)

## 7. Run VSM calibration based on bootstrapping
# Prepare tree-ring data for calibration
trw_obs <- crn[, "trw", drop = FALSE]
trw_obs_s <- crn[, "trw"]

# Run (calibrate with trw) and plot result
# Using a single column data frame of tree-ring data
vsm_cali_boot_trw <- vsm_calibration(clim = vsm_clim,
                                     parameters = vsm_param_boot,
                                     method = "boot",
                                     tr_obs = trw_obs,
                                     tr_ind = "trw",
                                     nbest = 100,
                                     stat = "r")

plot_calibration(vsm_cali_boot_trw)

# Using a vector of tree-ring data
vsm_cali_boot_trw_s <- vsm_calibration(clim = vsm_clim,
                                     parameters = vsm_param_boot,
                                     method = "boot",
                                     tr_obs = trw_obs_s,
                                     tr_ind = "trw",
                                     nbest = 100,
                                     stat = "r")

plot_calibration(vsm_cali_boot_trw_s)

# Run (calibrate with trws) and plot result
vsm_cali_boot_trws <- vsm_calibration(clim = vsm_clim,
                                     parameters = vsm_param_boot,
                                     method = "boot",
                                     tr_obs = trw_obs,
                                     tr_ind = "trws",
                                     nbest = 100,
                                     stat = "r")

plot_calibration(vsm_cali_boot_trws)

## 8. Run VSM calibration based on CMA-ES: to reduce computation time, maxit is set to 50
# Using rmse
vsm_cali_cmaes_trw <- vsm_calibration(clim = vsm_clim,
                                      parameters = vsm_param_cmaes,
                                      tr_obs = trw_obs,
                                      tr_ind = "trw",
                                      method = "cmaes",
                                      nbest = 10,
                                      stat = "rmse",
                                      cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, 
                                                            maxit=50, scale_factor=10))
                             

plot_calibration(vsm_cali_cmaes_trw)

## 9. Get the best parameter/simulation that may be coupled with RINGS3
vsm_best_parameters <- get_opt_parameter(vsm_cali_cmaes_trw, para_ci = 0.05)

# Using median, and this output will be used for RINGS3
vsm_with_best <- vsmR(Temp = vsm_clim$Temp, Prec = vsm_clim$Prec, phi = phi, syear = syear, eyear = eyear, 
                      parameters = vsm_best_parameters$para_list$median)

## 10. Compare with obs
# -- trw + all
sim_vs_obs(sim = vsm_with_best, tr_obs = trw_obs, tr_ind = "trw", stat = "all")
# -- trws + rmse
sim_vs_obs(sim = vsm_with_best, tr_obs = trw_obs[,"trw"], tr_ind = "trws", stat = "rmse")
# -- trw+trws + kge
sim_vs_obs(sim = vsm_with_best, tr_obs = trw_obs, tr_ind = c("trw", "trws"), stat = "kge")

## 11. Sensitivity test
vsm_sensitivity_test <- vsm_sens_test(clim = vsm_clim, 
                                      parameters = vsm_param_sens, 
                                      tr_obs = trw_obs, tr_ind = "trw")

## 12. Plot sensitivity test results
plot_sens_test(vsm_sensitivity_test)

############################################################################################
### Run RINGS3
## 13. Run with default parameters using rings3R() function
## Using temperature dependent rate
# One radial files
rings3_run_default_10nfi <- rings3R(Temp = rings3_clim$Temp,
                              phi = phi,
                              syear = syear,
                              eyear = eyear,
                              parameters = rings3_param_default[[1]],
                              growth_rate = NULL,
                              dormancy_matrix = NULL,
                              control = list(nfi = 10, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                             density_diagnostic = TRUE))

# One radial file
rings3_run_default <- rings3R(Temp = rings3_clim$Temp,
                                    phi = phi,
                                    syear = syear,
                                    eyear = eyear,
                                    parameters = rings3_param_default[[1]],
                                    growth_rate = NULL,
                                    dormancy_matrix = NULL,
                                    control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                   density_diagnostic = TRUE))

# Compare with J Edward simulations
plot(syear:eyear, rings3_run_default_10nfi$mxd, type = "l", ylab = "mxd", main = "nfi = 10")
lines(rings3_fortran_JE$year, rings3_fortran_JE$mxd, col = 2)

# Note that there are some differences regarding trw in this version because I tried to
# exclude cells in the proliferation zone...
# This needs to be verified by A. Friend who wrote the original model...
plot(syear:eyear, rings3_run_default_10nfi$trw, type = "l", ylab = "trw", main = "nfi = 10")
lines(rings3_fortran_JE$year, rings3_fortran_JE$trw/1000, col = 2)

# Compare nfi = 1 and = 10
plot(syear:eyear, rings3_run_default_10nfi$trw, type = "l", ylab = "mxd", main = "nfi = 10 vs. 1 (black vs. red)")
lines(syear:eyear, rings3_run_default$trw, col = 2)

plot(syear:eyear, rings3_run_default_10nfi$mxd, type = "l", ylab = "mxd", main = "nfi = 10 vs. 1 (black vs. red)")
lines(syear:eyear, rings3_run_default$mxd, col = 2)

## 14. Using temperature-dependent rate
coupled_growth_rate_n <- vsm2rings3_growth_rate(Temp = rings3_clim$Temp, 
                                              vsm_out = vsm_with_best,
                                              rings3_gr_param = rings3_param_default[[1]],
                                              method = "nonlinear",
                                              total_rate = TRUE, make_plot = TRUE)

# I made this option available, but nonlinear calibration is most likely used in most cases.
coupled_growth_rate_l <- vsm2rings3_growth_rate(Temp = rings3_clim$Temp, 
                                              vsm_out = vsm_with_best,
                                              rings3_gr_param = rings3_param_default[[1]],
                                              method = "linear",
                                              total_rate = TRUE, make_plot = TRUE)

# hybrid1 method
coupled_growth_rate_h1 <- vsm2rings3_growth_rate(Temp = rings3_clim$Temp, 
                                                     vsm_out = vsm_with_best,
                                                     rings3_gr_param = rings3_param_default[[1]],
                                                     method = "hybrid1",
                                                     total_rate = TRUE, make_plot = TRUE)

# hybrid2 method
coupled_growth_rate_h2 <- vsm2rings3_growth_rate(Temp = rings3_clim$Temp, 
                                                 vsm_out = vsm_with_best,
                                                 rings3_gr_param = rings3_param_default[[1]],
                                                 method = "hybrid2",
                                                 total_rate = TRUE, make_plot = TRUE)

# Run RINGS3 coupled with VSM rate, but dormancy matrix is still calculated based on RINGS3
# nonlinear
rings3_coupling_n <- rings3R(Temp = rings3_clim$Temp,
                              phi = phi,
                              syear = syear,
                              eyear = eyear,
                              parameters = rings3_param_default[[1]],
                              growth_rate = coupled_growth_rate_n,
                              dormancy_matrix = NULL,
                              control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                             density_diagnostic = TRUE))

# linear
rings3_coupling_l <- rings3R(Temp = rings3_clim$Temp,
                             phi = phi,
                             syear = syear,
                             eyear = eyear,
                             parameters = rings3_param_default[[1]],
                             growth_rate = coupled_growth_rate_l,
                             dormancy_matrix = NULL,
                             control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                            density_diagnostic = TRUE))

# hybrid1 method
rings3_coupling_h1 <- rings3R(Temp = rings3_clim$Temp,
                             phi = phi,
                             syear = syear,
                             eyear = eyear,
                             parameters = rings3_param_default[[1]],
                             growth_rate = coupled_growth_rate_h1,
                             dormancy_matrix = NULL,
                             control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                            density_diagnostic = TRUE))

# hybrid2 method
rings3_coupling_h2 <- rings3R(Temp = rings3_clim$Temp,
                             phi = phi,
                             syear = syear,
                             eyear = eyear,
                             parameters = rings3_param_default[[1]],
                             growth_rate = coupled_growth_rate_h2,
                             dormancy_matrix = NULL,
                             control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                            density_diagnostic = TRUE))

# 15. Run RINGS3 coupled VSM rate, with dormancy matrix calculated based on VSM
vsm_dormancy <- vsm_calc_dormancy(vsm_with_best)
rings3_dormancy <- rings3_calc_dormancy(Temp = rings3_clim$Temp, tfc = 0, dd_a = 15)

matplot(vsm_dormancy, type = "l", col = "#4573b4", lty = "solid")
matplot(rings3_dormancy, type = "l", col = "#d73221", lty = "solid", add = TRUE)

# nonlinear
rings3_coupling_n_vsm_dorm <- rings3R(Temp = rings3_clim$Temp,
                                       phi = phi,
                                       syear = syear,
                                       eyear = eyear,
                                       parameters = rings3_param_default[[1]],
                                       growth_rate = coupled_growth_rate_n,
                                       dormancy_matrix = vsm_dormancy,
                                       control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                      density_diagnostic = TRUE))

# linear
rings3_coupling_l_vsm_dorm <- rings3R(Temp = rings3_clim$Temp,
                                      phi = phi,
                                      syear = syear,
                                      eyear = eyear,
                                      parameters = rings3_param_default[[1]],
                                      growth_rate = coupled_growth_rate_l,
                                      dormancy_matrix = vsm_dormancy,
                                      control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                     density_diagnostic = TRUE))

# hybrid1
rings3_coupling_h1_vsm_dorm <- rings3R(Temp = rings3_clim$Temp,
                                      phi = phi,
                                      syear = syear,
                                      eyear = eyear,
                                      parameters = rings3_param_default[[1]],
                                      growth_rate = coupled_growth_rate_h1,
                                      dormancy_matrix = vsm_dormancy,
                                      control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                     density_diagnostic = TRUE))

# hybrid2
rings3_coupling_h2_vsm_dorm <- rings3R(Temp = rings3_clim$Temp,
                                      phi = phi,
                                      syear = syear,
                                      eyear = eyear,
                                      parameters = rings3_param_default[[1]],
                                      growth_rate = coupled_growth_rate_h2,
                                      dormancy_matrix = vsm_dormancy,
                                      control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                     density_diagnostic = TRUE))
# Run RINGS3 with its own growth rate but with dormancy matrix calculated based on VSM
rings3_run_default_vsm_dorm <- rings3R(Temp = rings3_clim$Temp,
                                                phi = phi,
                                                syear = syear,
                                                eyear = eyear,
                                                parameters = rings3_param_default[[1]],
                                                growth_rate = NULL,
                                                dormancy_matrix = vsm_dormancy,
                                                control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                               density_diagnostic = TRUE))

## Compare different RINGS3 simulations
# (1) temp-dependent RINGS3 rate without and with VSM dormancy
# mxd
plot(syear:eyear, rings3_run_default$mxd, type = "l", xlab = "Year", ylab = "mxd", main = "mxd")
lines(syear:eyear, rings3_run_default_vsm_dorm$mxd, col = 2)

plot(syear:eyear, scale(rings3_run_default$mxd), type = "l", xlab = "Year", ylab = "mxd", 
     col = "deepskyblue", main = "mxd", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(rings3_run_default_vsm_dorm$mxd), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"mxd"]), col = 2, lwd = 1)

# trw
plot(syear:eyear, rings3_run_default$trw, type = "l", xlab = "Year", ylab = "trw", main = "trw")
lines(syear:eyear, rings3_run_default_vsm_dorm$trw, col = 2)

plot(syear:eyear, scale(rings3_run_default$trw), type = "l", xlab = "Year", ylab = "trw", 
     col = "deepskyblue", main = "trw", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(rings3_run_default_vsm_dorm$trw), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"trw"]), col = 2, lwd = 1)

# statistic metric assessment 
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$trw, tr_ind = "trw", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn[,-1], tr_ind = c("trw", "mxd"), stat = "all")

sim_vs_obs(sim = rings3_run_default_vsm_dorm, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default_vsm_dorm, tr_obs = crn$trw, tr_ind = "trw", stat = "all")
sim_vs_obs(sim = rings3_run_default_vsm_dorm, tr_obs = crn[,-1], tr_ind = c("trw", "mxd"), stat = "all")

# (2) temp-dependent vs temp+prec dependent RINGS3
# --- nonlinear coupling
x <- rings3_coupling_n
# mxd
plot(syear:eyear, rings3_run_default$mxd, type = "l", xlab = "Year", ylab = "mxd", main = "mxd")
lines(syear:eyear, x$mxd, col = 2)

plot(syear:eyear, scale(rings3_run_default$mxd), type = "l", xlab = "Year", ylab = "mxd", 
     col = "deepskyblue", main = "mxd", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(x$mxd), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"mxd"]), col = 2, lwd = 1)

# trw
plot(syear:eyear, rings3_run_default$trw, type = "l", xlab = "Year", ylab = "trw", main = "trw")
lines(syear:eyear, x$trw, col = 2)

plot(syear:eyear, scale(rings3_run_default$trw), type = "l", xlab = "Year", ylab = "trw", 
     col = "deepskyblue", main = "trw", lwd = 2, ylim = c(-4,4))
lines(syear:eyear, scale(x$trw), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"trw"]), col = 2, lwd = 1)

# statistic metric assessment 
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

sim_vs_obs(sim = x, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = x, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

# --- linear coupling
x <- rings3_coupling_l
# mxd
plot(syear:eyear, rings3_run_default$mxd, type = "l", xlab = "Year", ylab = "mxd", main = "mxd")
lines(syear:eyear, x$mxd, col = 2)

plot(syear:eyear, scale(rings3_run_default$mxd), type = "l", xlab = "Year", ylab = "mxd", 
     col = "deepskyblue", main = "mxd", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(x$mxd), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"mxd"]), col = 2, lwd = 1)

# trw
plot(syear:eyear, rings3_run_default$trw, type = "l", xlab = "Year", ylab = "trw", main = "trw")
lines(syear:eyear, x$trw, col = 2)

plot(syear:eyear, scale(rings3_run_default$trw), type = "l", xlab = "Year", ylab = "trw", 
     col = "deepskyblue", main = "trw", lwd = 2, ylim = c(-4,4))
lines(syear:eyear, scale(x$trw), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"trw"]), col = 2, lwd = 1)

# statistic metric assessment 
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

sim_vs_obs(sim = x, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = x, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

# --- hybrid1
x <- rings3_coupling_h1
# mxd
plot(syear:eyear, rings3_run_default$mxd, type = "l", xlab = "Year", ylab = "mxd", main = "mxd")
lines(syear:eyear, x$mxd, col = 2)

plot(syear:eyear, scale(rings3_run_default$mxd), type = "l", xlab = "Year", ylab = "mxd", 
     col = "deepskyblue", main = "mxd", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(x$mxd), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"mxd"]), col = 2, lwd = 1)

# trw
plot(syear:eyear, rings3_run_default$trw, type = "l", xlab = "Year", ylab = "trw", main = "trw")
lines(syear:eyear, x$trw, col = 2)

plot(syear:eyear, scale(rings3_run_default$trw), type = "l", xlab = "Year", ylab = "trw", 
     col = "deepskyblue", main = "trw", lwd = 2, ylim = c(-4,4))
lines(syear:eyear, scale(x$trw), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"trw"]), col = 2, lwd = 1)

# statistic metric assessment 
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

sim_vs_obs(sim = x, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = x, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

# --- hybrid2
x <- rings3_coupling_h1
# mxd
plot(syear:eyear, rings3_run_default$mxd, type = "l", xlab = "Year", ylab = "mxd", main = "mxd")
lines(syear:eyear, x$mxd, col = 2)

plot(syear:eyear, scale(rings3_run_default$mxd), type = "l", xlab = "Year", ylab = "mxd", 
     col = "deepskyblue", main = "mxd", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(x$mxd), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"mxd"]), col = 2, lwd = 1)

# trw
plot(syear:eyear, rings3_run_default$trw, type = "l", xlab = "Year", ylab = "trw", main = "trw")
lines(syear:eyear, x$trw, col = 2)

plot(syear:eyear, scale(rings3_run_default$trw), type = "l", xlab = "Year", ylab = "trw", 
     col = "deepskyblue", main = "trw", lwd = 2, ylim = c(-4,4))
lines(syear:eyear, scale(x$trw), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"trw"]), col = 2, lwd = 1)

# statistic metric assessment 
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

sim_vs_obs(sim = x, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = x, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

# (3) temp-dependent vs temp+prec+vsm_dorm dependent RINGS3
# --- nonlinear coupling
x <- rings3_coupling_n_vsm_dorm
# mxd
plot(syear:eyear, rings3_run_default$mxd, type = "l", xlab = "Year", ylab = "mxd", main = "mxd")
lines(syear:eyear, x$mxd, col = 2)

plot(syear:eyear, scale(rings3_run_default$mxd), type = "l", xlab = "Year", ylab = "mxd", 
     col = "deepskyblue", main = "mxd", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(x$mxd), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"mxd"]), col = 2, lwd = 1)

# trw
plot(syear:eyear, rings3_run_default$trw, type = "l", xlab = "Year", ylab = "trw", main = "trw")
lines(syear:eyear, x$trw, col = 2)

plot(syear:eyear, scale(rings3_run_default$trw), type = "l", xlab = "Year", ylab = "trw", 
     col = "deepskyblue", main = "trw", lwd = 2, ylim = c(-4,4))
lines(syear:eyear, scale(x$trw), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"trw"]), col = 2, lwd = 1)

# statistic metric assessment 
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

sim_vs_obs(sim = x, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = x, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

# --- linear coupling
x <- rings3_coupling_l_vsm_dorm
# mxd
plot(syear:eyear, rings3_run_default$mxd, type = "l", xlab = "Year", ylab = "mxd", main = "mxd")
lines(syear:eyear, x$mxd, col = 2)

plot(syear:eyear, scale(rings3_run_default$mxd), type = "l", xlab = "Year", ylab = "mxd", 
     col = "deepskyblue", main = "mxd", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(x$mxd), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"mxd"]), col = 2, lwd = 1)

# trw
plot(syear:eyear, rings3_run_default$trw, type = "l", xlab = "Year", ylab = "trw", main = "trw")
lines(syear:eyear, x$trw, col = 2)

plot(syear:eyear, scale(rings3_run_default$trw), type = "l", xlab = "Year", ylab = "trw", 
     col = "deepskyblue", main = "trw", lwd = 2, ylim = c(-4,4))
lines(syear:eyear, scale(x$trw), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"trw"]), col = 2, lwd = 1)

# statistic metric assessment 
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

sim_vs_obs(sim = x, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = x, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

# --- hybrid1
x <- rings3_coupling_h1_vsm_dorm
# mxd
plot(syear:eyear, rings3_run_default$mxd, type = "l", xlab = "Year", ylab = "mxd", main = "mxd")
lines(syear:eyear, x$mxd, col = 2)

plot(syear:eyear, scale(rings3_run_default$mxd), type = "l", xlab = "Year", ylab = "mxd", 
     col = "deepskyblue", main = "mxd", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(x$mxd), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"mxd"]), col = 2, lwd = 1)

# trw
plot(syear:eyear, rings3_run_default$trw, type = "l", xlab = "Year", ylab = "trw", main = "trw")
lines(syear:eyear, x$trw, col = 2)

plot(syear:eyear, scale(rings3_run_default$trw), type = "l", xlab = "Year", ylab = "trw", 
     col = "deepskyblue", main = "trw", lwd = 2, ylim = c(-4,4))
lines(syear:eyear, scale(x$trw), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"trw"]), col = 2, lwd = 1)

# statistic metric assessment 
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

sim_vs_obs(sim = x, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = x, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

# --- hybrid2
x <- rings3_coupling_h1_vsm_dorm
# mxd
plot(syear:eyear, rings3_run_default$mxd, type = "l", xlab = "Year", ylab = "mxd", main = "mxd")
lines(syear:eyear, x$mxd, col = 2)

plot(syear:eyear, scale(rings3_run_default$mxd), type = "l", xlab = "Year", ylab = "mxd", 
     col = "deepskyblue", main = "mxd", lwd = 2, ylim = c(-3,3))
lines(syear:eyear, scale(x$mxd), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"mxd"]), col = 2, lwd = 1)

# trw
plot(syear:eyear, rings3_run_default$trw, type = "l", xlab = "Year", ylab = "trw", main = "trw")
lines(syear:eyear, x$trw, col = 2)

plot(syear:eyear, scale(rings3_run_default$trw), type = "l", xlab = "Year", ylab = "trw", 
     col = "deepskyblue", main = "trw", lwd = 2, ylim = c(-4,4))
lines(syear:eyear, scale(x$trw), col = "forestgreen", lwd = 2)
lines(syear:eyear, scale(crn[,"trw"]), col = 2, lwd = 1)

# statistic metric assessment 
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = rings3_run_default, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

sim_vs_obs(sim = x, tr_obs = crn$mxd, tr_ind = "mxd", stat = "all")
sim_vs_obs(sim = x, tr_obs = crn$trw, tr_ind = "trw", stat = "all")

#### Note that using the default parameters RING3S + Temp simulation shows the “best” stats compared with others.
#### This might be related to the fact that parameters are suited for RING3S + Temp simulation.
#### I will use CMA-ES calibration to test which hypo will show the best result!

## 16. Run with default parameters using run_rings3_boot() function
# Just want to make sure that run_rings_boot() function works well...
rings3_run_default_bootstrap <- run_rings3_boot(Temp = rings3_clim$Temp,
                              phi = phi,
                              syear = syear,
                              eyear = eyear,
                              parameters = rings3_param_default,
                              gr_coupling = FALSE,
                              vsm_dormancy = FALSE,
                              control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                             density_diagnostic = FALSE))

rings3_run_default_bootstrap_vsm_dorm <- run_rings3_boot(Temp = rings3_clim$Temp,
                                                phi = phi,
                                                syear = syear,
                                                eyear = eyear,
                                                parameters = rings3_param_default,
                                                gr_coupling = FALSE,
                                                vsm_out = vsm_with_best,
                                                vsm_dormancy = TRUE,
                                                control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                               density_diagnostic = FALSE))

rings3_run_default_bootstrap_coupling_h1 <- run_rings3_boot(Temp = rings3_clim$Temp,
                                                         phi = phi,
                                                         syear = syear,
                                                         eyear = eyear,
                                                         parameters = rings3_param_default,
                                                         gr_coupling = TRUE,
                                                         coupling_method = "hybrid1",
                                                         vsm_out = vsm_with_best,
                                                         vsm_dormancy = FALSE,
                                                         control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                                        density_diagnostic = FALSE))

rings3_run_default_bootstrap_coupling_n_vsm_dorm <- run_rings3_boot(Temp = rings3_clim$Temp,
                                                         phi = phi,
                                                         syear = syear,
                                                         eyear = eyear,
                                                         parameters = rings3_param_default,
                                                         gr_coupling = TRUE,
                                                         coupling_method = "nonlinear",
                                                         vsm_out = vsm_with_best,
                                                         vsm_dormancy = TRUE,
                                                         control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                                                        density_diagnostic = FALSE))

# Compare with single RINGS3 runs
plot(rings3_run_default$mxd, type = "l", main = "RINGS3+Temp+original dorm", ylim = c(0.3,1))
lines(rings3_run_default_bootstrap$rings3_out_iter_1$mxd, col = 2)

plot(rings3_run_default_vsm_dorm$mxd, type = "l", main = "RINGS3+Temp+VSM dorm", ylim = c(0.3,1))
lines(rings3_run_default_bootstrap_vsm_dorm$rings3_out_iter_1$mxd, col = 2)

plot(rings3_coupling_h1$mxd, type = "l", main = "RINGS3+Temp+Prec", ylim = c(0.3,1))
lines(rings3_run_default_bootstrap_coupling_h1$rings3_out_iter_1$mxd, col = 2)

plot(rings3_coupling_n$mxd, type = "l", main = "RINGS3+Temp+Prec+VSM dorm", ylim = c(0.3,1))
lines(rings3_run_default_bootstrap_coupling_n_vsm_dorm$rings3_out_iter_1$mxd, col = 2)

## 17. Run with default parameters using rings3_calibration() function
# Bootstrap method
trw_obs <- crn[, "trw", drop = FALSE]
trw_obs_s <- crn[, "trw"]
mxd_obs <- crn[, "mxd", drop = FALSE]

# Run (calibrate with trw) and plot result; using clim input for VSM
# Using a single column data frame of tree-ring data
rings3_cali_boot_trw <- rings3_calibration(clim = vsm_clim,
                                           parameters = rings3_param_boot,
                                           method = "boot",
                                           tr_obs = trw_obs,
                                           tr_ind = "trw",
                                           nbest = 100,
                                           stat = "r",
                                           gr_coupling = FALSE,
                                           vsm_out = NULL,
                                           vsm_dormancy = FALSE)

plot_calibration(rings3_cali_boot_trw)

rings3_cali_boot_trw_n_coupling_dorm <- rings3_calibration(clim = vsm_clim,
                                           parameters = rings3_param_boot,
                                           method = "boot",
                                           tr_obs = trw_obs,
                                           tr_ind = "trw",
                                           nbest = 100,
                                           stat = "r",
                                           gr_coupling = TRUE,
                                           coupling_method = "nonlinear",
                                           vsm_out = vsm_with_best,
                                           vsm_dormancy = TRUE)

plot_calibration(rings3_cali_boot_trw_n_coupling_dorm)

# Run (calibrate with mxd) and plot result
rings3_cali_boot_mxd <- rings3_calibration(clim = vsm_clim,
                                           parameters = rings3_param_boot,
                                           method = "boot",
                                           tr_obs = mxd_obs,
                                           tr_ind = "mxd",
                                           nbest = 100,
                                           stat = "r",
                                           gr_coupling = FALSE,
                                           vsm_out = NULL,
                                           vsm_dormancy = FALSE)

plot_calibration(rings3_cali_boot_mxd)

rings3_cali_boot_mxd_h1_coupling <- rings3_calibration(clim = vsm_clim,
                                           parameters = rings3_param_boot,
                                           method = "boot",
                                           tr_obs = mxd_obs,
                                           tr_ind = "mxd",
                                           nbest = 100,
                                           stat = "r",
                                           gr_coupling = TRUE,
                                           coupling_method = "hybrid1",
                                           vsm_out = vsm_with_best,
                                           vsm_dormancy = FALSE)

plot_calibration(rings3_cali_boot_mxd_h1_coupling)

# Using a vector of tree-ring data
rings3_cali_boot_trw_s <- rings3_calibration(clim = vsm_clim,
                                       parameters = rings3_param_boot,
                                       method = "boot",
                                       tr_obs = trw_obs_s,
                                       tr_ind = "trw",
                                       nbest = 100,
                                       stat = "r",
                                       gr_coupling = FALSE,
                                       vsm_out = vsm_with_best,
                                       vsm_dormancy = TRUE)

plot_calibration(rings3_cali_boot_trw_s)

## 18. Run with default parameters using rings3_calibration() function
# CMA-ES method vs mxd
rings3_cali_cmaes_mxd <- rings3_calibration(clim = vsm_clim,
                                           parameters = rings3_param_cmaes,
                                           method = "cmaes",
                                           tr_obs = mxd_obs,
                                           tr_ind = "mxd",
                                           nbest = 100,
                                           stat = "r",
                                           gr_coupling = FALSE,
                                           vsm_out = NULL,
                                           vsm_dormancy = FALSE,
                                           cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, 
                                                                 maxit=50, scale_factor=10))

plot_calibration(rings3_cali_cmaes_mxd)

rings3_cali_cmaes_mxd_vsm_dorm <- rings3_calibration(clim = vsm_clim,
                                            parameters = rings3_param_cmaes,
                                            method = "cmaes",
                                            tr_obs = mxd_obs,
                                            tr_ind = "mxd",
                                            nbest = 100,
                                            stat = "r",
                                            gr_coupling = FALSE,
                                            vsm_out = vsm_with_best,
                                            vsm_dormancy = TRUE,
                                            cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, 
                                                                  maxit=50, scale_factor=10))

plot_calibration(rings3_cali_cmaes_mxd_vsm_dorm)

rings3_cali_cmaes_mxd_n_coupling<- rings3_calibration(clim = vsm_clim,
                                                                parameters = rings3_param_cmaes,
                                                                method = "cmaes",
                                                                tr_obs = mxd_obs,
                                                                tr_ind = "mxd",
                                                                nbest = 100,
                                                                stat = "r",
                                                                gr_coupling = TRUE,
                                                                coupling_method = "nonlinear",
                                                                vsm_out = vsm_with_best,
                                                                vsm_dormancy = FALSE,
                                                                cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, 
                                                                                      maxit=50, scale_factor=10))

plot_calibration(rings3_cali_cmaes_mxd_n_coupling)

rings3_cali_cmaes_mxd_n_coupling_vsm_dorm <- rings3_calibration(clim = vsm_clim,
                                                     parameters = rings3_param_cmaes,
                                                     method = "cmaes",
                                                     tr_obs = mxd_obs,
                                                     tr_ind = "mxd",
                                                     nbest = 100,
                                                     stat = "r",
                                                     gr_coupling = TRUE,
                                                     coupling_method = "nonlinear",
                                                     vsm_out = vsm_with_best,
                                                     vsm_dormancy = TRUE,
                                                     cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, 
                                                                           maxit=50, scale_factor=10))

plot_calibration(rings3_cali_cmaes_mxd_n_coupling_vsm_dorm)

rings3_cali_cmaes_mxd_l_coupling<- rings3_calibration(clim = vsm_clim,
                                                      parameters = rings3_param_cmaes,
                                                      method = "cmaes",
                                                      tr_obs = mxd_obs,
                                                      tr_ind = "mxd",
                                                      nbest = 100,
                                                      stat = "r",
                                                      gr_coupling = TRUE,
                                                      coupling_method = "linear",
                                                      vsm_out = vsm_with_best,
                                                      vsm_dormancy = FALSE,
                                                      cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, 
                                                                            maxit=50, scale_factor=10))

plot_calibration(rings3_cali_cmaes_mxd_l_coupling)

rings3_cali_cmaes_mxd_l_coupling_vsm_dorm <- rings3_calibration(clim = vsm_clim,
                                                                parameters = rings3_param_cmaes,
                                                                method = "cmaes",
                                                                tr_obs = mxd_obs,
                                                                tr_ind = "mxd",
                                                                nbest = 100,
                                                                stat = "r",
                                                                gr_coupling = TRUE,
                                                                coupling_method = "linear",
                                                                vsm_out = vsm_with_best,
                                                                vsm_dormancy = TRUE,
                                                                cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, 
                                                                                      maxit=50, scale_factor=10))

plot_calibration(rings3_cali_cmaes_mxd_l_coupling_vsm_dorm)

rings3_cali_cmaes_mxd_h1_coupling<- rings3_calibration(clim = vsm_clim,
                                                      parameters = rings3_param_cmaes,
                                                      method = "cmaes",
                                                      tr_obs = mxd_obs,
                                                      tr_ind = "mxd",
                                                      nbest = 100,
                                                      stat = "r",
                                                      gr_coupling = TRUE,
                                                      coupling_method = "hybrid1",
                                                      vsm_out = vsm_with_best,
                                                      vsm_dormancy = FALSE,
                                                      cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, 
                                                                            maxit=50, scale_factor=10))

plot_calibration(rings3_cali_cmaes_mxd_h1_coupling)

rings3_cali_cmaes_mxd_h1_coupling_vsm_dorm <- rings3_calibration(clim = vsm_clim,
                                                                parameters = rings3_param_cmaes,
                                                                method = "cmaes",
                                                                tr_obs = mxd_obs,
                                                                tr_ind = "mxd",
                                                                nbest = 100,
                                                                stat = "r",
                                                                gr_coupling = TRUE,
                                                                coupling_method = "h1",
                                                                vsm_out = vsm_with_best,
                                                                vsm_dormancy = TRUE,
                                                                cmaes_controls = list(sigma=2, mu=NULL, lambda=NULL, 
                                                                                      maxit=50, scale_factor=10))

plot_calibration(rings3_cali_cmaes_mxd_h1_coupling_vsm_dorm)

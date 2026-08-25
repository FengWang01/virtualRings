#' Climate Data for Tornestrask
#'
#' Daily climate records (temperature, precipitation) and latitude for Tornestrask
#' used in calibrating/validating the RINGS3 model.
#'
#' @format A listing with three elements:
#' \describe{
#'   \item{Temp}{Numeric matrix. Daily temperature (°C)}
#'   \item{Prec}{Numeric matrix. Daily precipitation (mm).}
#'   \item{phi}{Numeric. Latitude of the site (decimal degrees).}
#' }
#' @source Climate were extracted from Era5-land dataset by Munoz-Sabater et al. 2021.
"tornclim"

#' Tornestrask Tree-Ring Chronology for RINGS3 Calibration
#'
#' Standardized tree-ring data for Tornestrask.
#'
#' @format A data frame with N rows and M variables:
#' \describe{
#'   \item{Year}{Numeric. Calendar year.}
#'   \item{trw}{Numeric. Standardized ring-width index.}
#'   \item{mxd}{Numeric. Standardized maximum latewood density}
#' }
#' @source This data came from Grudd (2008).
"torncrn"

#' Tornestrask VSM Output
#'
#' Optimal VSM output for Tornestrask based on optimal calibrated data.
#'
#' @format A list with N rows and M variables:
#' \describe{
#'   \item{startYear}{Start year of simulation.}
#'   \item{endYear}{End year of simulation.}
#'   \item{trw}{Normalized ring width (number of xylem cells divided by mean xylem cells).}
#'   \item{trws}{Normalized ring width ('cell size' divided by the average 'cell size').}
#'   \item{nXylem}{Simulated number of xylem cells.}
#'   \item{cellCount}{Cell count per day.}
#'   \item{Gr}{Overall growth rate (unitless, 366 x number of years).}
#'   \item{GrT}{Temperature-related growth rate (unitless, 366 x number of years).}
#'   \item{GrW}{Moisture-related growth rate (unitless, 366 x number of years).}
#'   \item{GrE}{Energy-related growth rate (unitless, 366 days).}
#'   \item{fday}{First day of tree growth.}
#'   \item{startDay}{Day of the first differentiation.}
#'   \item{ndDay}{Day of the last differentiation.}
#'   \item{parameters}{A list of parameters used for VSM.}
#' }
"tornvsm"

#' The White Mountains Tree-Ring Chronology for VSM calibration
#'
#' Standardized tree-ring data for the White Mountains.
#'
#' @format A data frame with 22 rows and 2 variables.
#' \describe{
#'   \item{Year}{Numeric. Calendar year.}
#'   \item{trw}{Numeric. Standardized ring-width index}
#' }
#'
#' @source This data came from Salzer (2009).
"wmcrn"

#' Climate Data for the White Mountains site
#'
#' Daily climate records (temperature, precipitation) and latitude for the 
#' White Mountains site used in calibrating/validating the VSM model.
#'
#' @format A data frame with 1 row and 3 variables:
#' \describe{
#'   \item{Temp}{Numeric matrix. Daily temperature (°C)}
#'   \item{Prec}{Numeric matrix. Daily precipitation (mm).}
#'   \item{phi}{Numeric. Latitude of the site (decimal degrees).}
#' }
#'
#' @source Climate were extracted from Era5-land dataset by Munoz-Sabater et al. 2021.
"wmclim"


#' Parameter set for the Vaganov-Shashkin model 
#'
#' Parameter set used for VSM model calibration and optimization
#'
#' @format A data frame with 50 obs. of  6 variables:
#' \describe{
#'   \item{parameters}{Model specific parameter names}
#'   \item{lower_bnd}{Lower bound range of parameter}
#'   \item{upper_bnd}{Upper bound range of parameter}
#'   \item{default_value}{Default, starting parameter value}
#'   \item{data_type}{Data format (i.e., decimal, integer, NA)}
#'   \item{note}{Detailed explanation of parameter}
#' }
#'
#' @source Example data set
"vsm_param"

#' Parameter set for the RINGS3 model 
#'
#' Parameter set used for RINGS3 model calibration and optimization
#'
#' @format A data frame with 29 obs. of  6 variables:
#' \describe{
#'   \item{parameters}{Model specific parameter names}
#'   \item{lower_bnd}{Lower bound range of parameter}
#'   \item{upper_bnd}{Upper bound range of parameter}
#'   \item{default_value}{Default, starting parameter value}
#'   \item{data_type}{Data format (i.e., decimal, integer, NA)}
#'   \item{note}{Detailed explanation of parameter}
#' }
#'
#' @source Example data set
"rings3_param"

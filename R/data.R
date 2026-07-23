#' Torngat Climate Data
#'
#' Daily climate records (temperature, precipitation) for the 
#' Torngat Mountains site used in
#' calibrating/validating the RINGS3 and VSM models.
#'
#' @format A data frame with N rows and M variables:
#' \describe{
#'   \item{Temp}{Numeric. Dailt temperature (C)}
#'   \item{Prec}{Numeric. Daily precipitation (mm).}
#'   \item{phi}{Numeric. Latitude of the site (deg).}
#' }
#' @source Where this data came from (e.g., a station, agency, or citation).
"tornclim"

#' Torngat Tree-Ring Chronology
#'
#' Description of this dataset.
#'
#' @format A data frame with N rows and M variables:
#' \describe{
#'   \item{Year}{Numeric. Calendar year.}
#'   \item{trw}{Numeric. Standardized ring-width index.}
#'   \item{mxd}{Numeric. Maximum latewood density}
#' }
#' @source Where this data came from.
"torncrn"

#' Torngat VSM Output
#'
#' Description of this dataset.
#'
#' @format A list/data frame with N rows and M variables:
#' \describe{
#'   \item{startYear}{Numeric. xxxx}
#'   \item{endYear}{Numeric. xxxx}
#'   \item{trw}{Numeric. Standardized ring-width index}
#'   \item{trws}{Numeric. xxxx}
#'   \item{nXylem}{Numeric. xxxx}
#'   \item{cellCount}{Numeric. xxxx}
#'   \item{Gr}{Numeric. xxxx}
#'   \item{GrT}{Numeric. xxxx}
#'   \item{Gr}{Numeric. xxxx}
#'   \item{GrT}{Numeric. xxxx}
#'   \item{GrW}{Numeric. xxxx}
#'   \item{GrE}{Numeric. xxxx}
#'   \item{fday}{Numeric. xxxx}
#'   \item{startDay}{Numeric. xxxx}
#'   \item{endDay}{Numeric. xxxx}
#' }
#' @source Where this data came from.
"tornvsm"

#' Example tree-ring chronology data at the White Mountain site
#'
#' Example tree-ring chronology used for VSM calibration.
#'
#' @format A data frame with 22 rows and 2 variables.
#' \describe{
#'   \item{Year}{Numeric. Calendar year.}
#'   \item{trw}{Numeric. Standardized ring-width index}
#' }
#'
#' @source Example dataset
"wmcrn"

#' Example climate dataset for White Mountain site
#'
#' Climate data used for VSM simulations including temperature,
#' precipitation, and latitude.
#'
#' @format A data frame with 1 row and 3 variables:
#' \describe{
#'   \item{Temp}{Daily temperature (C)}
#'   \item{Prec}{Daily precipitation (mm)}
#'   \item{Phi}{Latitude of the site (deg)}
#' }
#'
#' @source Example dataset
"wmclim"
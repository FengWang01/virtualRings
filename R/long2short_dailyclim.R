#' Convert Daily Climate Data from Long Format to Short Format
#'
#' Converts daily climate data from long format to a 366-by-year matrix.
#' If data for day 366 are not available for a leap year, data from day 365
#' are used to fill the missing value.
#'
#' @param clim_df A data frame containing three columns. The first two columns
#'   should contain year (\code{year}) and day of year (\code{doy}), and the
#'   third column should contain daily climate data.
#'
#' @return A numeric matrix (366 x number of years) of daily climate data.
#'
#' @export
#' @importFrom magrittr %>%

long2short_dailyclim <- function(clim_df){
  
  # Error checks
  if (!all(c("year", "doy", "clim") %in% names(clim_df))) {
    stop("Column names must follow: 'year', 'doy', and 'clim'.")
  }
  
  # The input data frame must have complete (at least) 365 rows
  # Check year counts
  year_counts <- clim_df %>%
    dplyr::group_by(year) %>%
    dplyr::summarise(n_days = n(), .groups = "drop")
  # Find imcomplete years...
  incomplete_years <- year_counts %>%
    dplyr::filter(n_days < 365) %>%
    dplyr::pull(year)
  
  if (length(incomplete_years) > 0) {
    stop("Following years have fewer than 365 entries: ", paste(incomplete_years, collapse = ", "))
  }
  
  # Check data on day 366 for leap years
  years <- unique(clim_df$year)
  
  for (yr in years) {
    if (lubridate::leap_year(yr)) {
      data366 <- any(clim_df$year == yr & clim_df$doy == 366)
      
      if (!data366) {
        # Get doy 365 value
        data365 <- clim_df %>%
          dplyr::filter(year == yr & doy == 365) %>%
          dplyr::pull(clim)
        
        # Add new row with DOY 366 = value of DOY 365
        clim_df <- dplyr::bind_rows(clim_df,
          data.frame(year = yr, doy = 366, clim = data365)
        )
      } 
    }
  }
  
  # Make a complete dataframe having 366 days per year
  complete_df <- clim_df %>%
    tidyr::complete(doy = 1:366, year)

  clim_mat <- complete_df %>%
    tidyr::pivot_wider(names_from = year, values_from = clim) %>%
    dplyr::arrange(doy) %>%
    dplyr::select(-doy) %>%
    as.matrix()
  
  return(clim_mat)
}

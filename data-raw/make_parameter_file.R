## code to prepare `make_parameter_file` dataset goes here

#usethis::use_data(make_parameter_file, overwrite = TRUE)



# read in data from the inst/ext folder so these are available to 
# users
vsm_param <- read.csv("./inst/extdata/VSM_parameter_sheet.csv")  

usethis::use_data(vsm_param, overwrite = TRUE)




# RINGS3

# read in data from the inst/ext folder so these are available to 
# users
rings3_param <- read.csv("./inst/extdata/RINGS3_parameter_sheet.csv")  

usethis::use_data(rings3_param, overwrite = TRUE)
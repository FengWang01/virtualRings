# Precompute the vignettes of virtualRings
#
# The vignettes run many model simulations and calibrations, which take too
# long for CRAN. They are therefore knitted locally from the *.Rmd.orig files
# into *.Rmd files that contain the results and figures (PNG files in this
# folder). R CMD build/check then only converts the *.Rmd files to HTML,
# without running any model.
#
# Usage, after any change to the package or the vignettes:
#   1. Edit vignettes/*.Rmd.orig (never the generated *.Rmd).
#   2. In RStudio, open the package project and run:
#        source("vignettes/precompile.R")
#   3. Commit the *.Rmd.orig, the generated *.Rmd, and the PNG files.

# Install the current version of the package so that library(virtualRings)
# in the vignettes uses it
devtools::install(upgrade = "never", build_vignettes = FALSE, quiet = TRUE)

precompile_vignettes <- function() {
  old_wd <- setwd("vignettes")
  on.exit(setwd(old_wd), add = TRUE)

  # Remove figures from previous runs
  unlink(list.files(pattern = "^(vsm|rings3)-.*\\.png$"))

  for (v in c("virtualRings_VSM", "virtualRings_RINGS3")) {
    message("Knitting ", v, " ...")
    t0 <- Sys.time()
    knitr::knit(paste0(v, ".Rmd.orig"), paste0(v, ".Rmd"), quiet = TRUE,
                envir = new.env())
    message(v, " done in ",
            round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  }
}

precompile_vignettes()

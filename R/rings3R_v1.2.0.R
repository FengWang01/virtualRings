#' Run RINGS3 Wood Formation Model
#' 
#' Runs the RINGS3 wood formation model originally described by Friend et al. (2022).
#' The model can also be coupled with growth rates and cambial dormancy derived
#' from calibrated VSM output. 
#' 
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. The 366th row should be 
#'  \code{NA} for non-leap years.
#' @param phi Numeric. Latitude of the site (decimal degrees).
#' @param syear Integer. Start year of simulation.
#' @param eyear Integer. End year of simulation.
#' @param parameters A list containing a single set of model parameters returned
#'  from \code{\link{build_parameter}} using \code{method = "mc"}.
#' @param growth_rate A list containing radial growth rates and cell wall 
#'  thickening rates. The list can be returned from
#'  \code{growth_rate_rings3}, following the temperature-dependent
#'  growth formulation of the original RINGS3 model, or from
#'  \code{\link{vsm2rings3_growth_rate}}. If \code{NULL}, growth rates are
#'  calculated based only on temperature.
#' @param full_rate Logical. Whether to fully couple VSM growth rates. If
#'   \code{TRUE}, the model uses VSM-simulated radial growth rate to drive 
#'   both radial growth and cell wall thickening in RINGS3. 
#'   If \code{FALSE}, the model uses only the VSM-simulated radial growth rate 
#'   while retaining the temperature-dependent cell wall thickening rate from 
#'   the original RINGS3 model.
#' @param dormancy_matrix A logical matrix (366 x number of years) indicating
#'   cambial dormancy, returned from \code{\link{vsm_calc_dormancy}}.
#' @param control A list of control parameters to be passed to the RINGS3 model.
#'
#' @return A list containing the RINGS3 simulation output:
#' \itemize{
#'   \item{\code{startYear}: Start year of simulation.}
#'   \item{\code{endYear}: End year of simulation.}
#'   \item{\code{simulationLength}: Length of simulation. }
#'   \item{\code{latitude}: Latitude of the site. }
#'   \item{\code{trw}: Simulated total ring width in mm.}
#'   \item{\code{mxd}: Simulated maximum density in g cm-3.}
#'   \item{\code{mnd}: Simulated minimum density in g cm-3.}
#'   \item{\code{meanden}: Simulated mean tree-ring density in g cm-3.}
#'   \item{\code{wmass}: Simulated mean wood mass in g cm-3.}
#'   \item{\code{nXylem}: Simulated number of xylem cells.}
#'   \item{\code{den_profile}: Simulated density profile in each year with 
#'   a spatial resolution of 1 mm. 
#'   Returned when density diagnostics are enabled in \code{control}.}
#'   \item{\code{startDay}: The first day of differentiation. }
#'   \item{\code{endDay}: The last day of the differentiation. }
#'   \item{\code{parameters}: A list of parameters used for RINGS3.}
#' }
#'
#' @references 
#' \insertRef{friend2022}{virtualRings}
#' 
#' @examples
#' # Read the standard RINGS3 parameter file in CSV format
#' file_path <- system.file("extdata", "RINGS3_parameter_sheet.csv", package = "virtualRings")
#' rings3_param <- read.csv(file_path)
#' 
#' # Build default parameter input for a single run
#' param_input_single <- build_parameter(rings3_param, method = "mc", n_sets = 1)
#' 
#' # Load the Tornetrask daily climate data
#' data(tornclim)
#' 
#' \donttest{
#' set.seed(123)
#' ## Run the original RINGS3 model using a single set of parameters
#' rings3_single_out <- rings3R(Temp = tornclim$Temp,
#'                       phi = tornclim$phi,
#'                       syear = 1950,
#'                       eyear = 2004,
#'                       parameters = param_input_single[[1]],
#'                       control = list(nfi = 1))
#'                       
#' # Visualization
#' data(torncrn)
#' plot(1950:2004, scale(rings3_single_out$mxd),
#'      type = "l", lwd = 2, ylab = "MXD (Z-scores)", xlab = "Year", ylim = c(-3.5,3.5))
#' lines(1950:2004, scale(torncrn$mxd), col = 2, lwd = 2)
#' legend("topright", legend = c("Simulated", "Observed"),
#'        col = c("black", "red"), lwd = 2, bty = "n")
#' 
#' ## Run the RINGS3 model coupled with VSM output using a single set of parameters
#' # Load VSM output
#' data(tornvsm)
#' 
#' # Convert VSM growth rates to physical units using the nonlinear method
#' vsm_rate <- vsm2rings3_growth_rate(Temp = tornclim$Temp,
#'                                    vsm_out = tornvsm,
#'                                    rings3_gr_param = param_input_single[[1]],
#'                                    method = "nonlinear",
#'                                    make_plot = FALSE)
#'
#' # Run the coupled framework with VSM growth rates
#' rings3_coupled_out <- rings3R(Temp = tornclim$Temp,
#'                       phi = tornclim$phi,
#'                       syear = 1950,
#'                       eyear = 2004,
#'                       parameters = param_input_single[[1]],
#'                       growth_rate = vsm_rate,
#'                       full_rate = TRUE,
#'                       control = list(nfi = 1))
#'
#' # Cambial dormancy simulated by VSM can also be used, although with the
#' # default parameters this configuration may fail to reach carbon equilibrium:
#' # vsm_dormancy <- vsm_calc_dormancy(tornvsm, use = "sday")
#' # rings3_coupled_out <- rings3R(Temp = tornclim$Temp,
#' #                       phi = tornclim$phi,
#' #                       syear = 1950,
#' #                       eyear = 2004,
#' #                       parameters = param_input_single[[1]],
#' #                       growth_rate = vsm_rate,
#' #                       full_rate = TRUE,
#' #                       dormancy_matrix = vsm_dormancy,
#' #                       control = list(nfi = 1))
#' }
#' 
#' @export

rings3R <- function(Temp, phi, syear, eyear, parameters, growth_rate = NULL, 
                    full_rate = TRUE, dormancy_matrix = NULL,
                    control = list(nfi = 1, lmax = 1e+05, TOL = 0.001, itermax = 100, 
                                   density_diagnostic = FALSE)){
  
  # Error checks + extract first and the last day
  if (!is.numeric(phi)) {stop("Latitude (phi) must be numeric.")}
  if (syear > eyear) {stop("The start year must not be later than the end year.")}
  if (ncol(Temp) != (eyear-syear+1)) {stop("Simulation period must match with climate length.")}
  
  ## Parameters
  list2env(parameters, envir = environment())
  
  controlParam <- function(name, default) {
    v <- control[[name]]
    if (is.null(v)) 
      return(default)
    else return(v)
  }
  
  ## Control parameters
  nfi <- controlParam("nfi", 1)
  lmax <- controlParam("lmax", 1e+05)
  TOL <- controlParam("TOL", 0.001)
  itermax <- controlParam("itermax", 100)
  density_diagnostic <- controlParam("density_diagnostic", FALSE)
  
  #################################
  ## DAYLENGTH CALCULATION
  dlength_hour <- day_length(phi, method = 'rings3')
  
  #################################
  ## DETERMINATION OF CAMBIAL RELEASE
  tfc <- tf - 273.15                             # Tfc freezing temperature in degree C
  
  if (!is.null(dormancy_matrix)) {
    if (nrow(Temp) != nrow(dormancy_matrix) | ncol(Temp) != ncol(dormancy_matrix)) {
      stop("Domancy matrix must have the same dimension as for the Temp matrix.")
    }
  } else {
    # dormancy_matrix <- rings3_calc_dormancy(Temp = Temp, tfc = tfc, dd_a = dd_a, 
    #                                         dd_b = dd_b, dd_k = dd_k, syear = syear)
    dormancy_matrix <- rings3_calc_dormancy(Temp = Temp, tfc = tfc, dd_a = parameters$dd_a, 
                                            dd_b = parameters$dd_b, dd_k = parameters$dd_k, syear = syear)
  }
  
  # If there are many years during which the tree has no cambial activity, it is most likely that 
  # the parameters to determine the cambial dormancy is not correct
  if (length(which(apply(dormancy_matrix, 2, sum) == 366)) > 0) {
    stop("No cambial activity for some of the years, use a different dd_a value!")
  }
  
  # start and end days
  sday <- as.numeric(apply(dormancy_matrix, 2, function(x) which(!x)[1]))
  eday <- as.numeric(apply(dormancy_matrix, 2, function(x) tail(which(!x), 1)))+1
  
  #################################
  ## MODEL INITIALIZATION
  # Initialize radial files, dormancy state, and phenology signals.
  eday0 <- eday[1]                             # The first day of cambium re-dormancy
  pz_min <- pz_a + pz_b * dlength_hour[eday0,1]   # Minimum distance of proliferation zone edge from phloem (um)
  pz_1 <- pz_a + pz_b * dlength_hour[1,1]        # Distance of cell center from phloem on DOY=1 (um)
  pz <- max(pz_min, pz_1)                        # Distance of proliferation zone
  
  ncells_max = 500                               # Maximumm number of cells in each radial file
  ncells = rep(ncells_max, nfi)                  # A lot of cells to start with...
  
  # Error catching: in case any of these distances are negative...
  if(pz < 0){
    stop("pz < 0, use another set of parameters!")
  }
  
  # Initialize cells, each row is a tracheidgram
  # M: Wall mass
  # rasym: Dependence of rate of enlargement on relative birth size
  # I: Radial length at division (um)
  # L: Radial length (um)
  # D: Distance of each cell center from phloem on DOY=1 (um)
  M <- rasym <- I <- L <- D <- matrix(NA, nrow = nfi, ncol = ncells_max)
  
  # Loop over radial files
  for (fi in 1:nfi) {
    for (ic in 1:ncells[fi]) {
      # Vc[fi,ic] 
      # Gaussian noise on cell radial length at birth
      # −0.49 ≤Za≤ 0.49 for numerical stability?
      Za <- rnorm(1, mean = 0, sd = sigma_a)
      
      # Radial lengths of two sister daughters - This is just initial settings
      L1 <- mu_b * (1 + Za)  # Mean cell radial length at birth + noise
      L2 <- 2 * mu_b - L1    # The second sister
      
      # Birth asymmetry, Eq4
      ab <- (L1 - L2) / (L1 + L2)
      
      # Dependence of rate of enlargement on relative birth size, Eq3
      rasym[fi,ic] <- 1 - gasym * ab
      
      # Gaussian noise on cell radial length at division
      Z <- rnorm(1, mean = 0, sd = sigma)
      
      # Radial length at division: fd is the mode of cell-size regulation
      # Mimic Eq7 in Friend et al., 2022
      I[fi,ic] <- max(0.01, fd * L1 + mu_b * (2 - fd + Z))
      
      # Assign the radial length at birth to L matrix
      L[fi,ic] <- L1
      
      # Calculate cell volumes
      # Vc: Volume of cell (ml)
      # Vl : Volume of lumen (ml)
      # Vw: Volume of cell wall (ml)
      Vc <- tal * ttl * L[fi, ic] / 1e12
      Vl <- (tal - 2 * t_pw) * (ttl - 2 * t_pw) * (L[fi,ic] - 2 * t_pw) / 1e12
      Vw <- Vc - Vl
      
      # Wall mass
      M[fi,ic] <- rho_w * Vw  # Assuming density in ug/cell
    }
  }
  
  # Initialize Phenology variables
  #dorm <- TRUE                                   # The cambium is dormant initially
  #cd <- 0                                        # Chill-day sum from DOY 306
  #dd <- 0                                        # Degree-day sum from DOY 32
  
  # Create some matrices
  dL <- matrix(0, nrow = nfi, ncol = ncells_max)
  dM_max <- matrix(0, nrow = nfi, ncol = ncells_max)
  SUC <- matrix(0, nrow = nfi, ncol = ncells_max)
  rasymn <- Ln <- Mn <- In <- matrix(NA, nrow = nfi, ncol = ncells_max)
  
  #################################
  ## CALL DIST MODULE
  # Compute distance of each cell center from phloem on DOY=1 (um)
  ##This equals to the rings3's DIST module in FORTRAN
  D <- rings3_dist(D, L, nfi, f_phloem, pz, ncells)
  
  if (max(D) < pz) {
    stop("Initial cell cannot leave the cambial zone, use another set of parameters.")
  }
  
  if (min(D) > pz) {
    stop("No cell in the cambial zone, use another set of parameters.")
  }
  
  # Limit ncells in each radial file to only those in pz
  for (fi in 1:nfi) {
    ic <- 1
    while(D[fi, ic] <= pz){
      ic <- ic + 1
    }
    ncells[fi] <- ic - 1
  }
  
  # Error catching
  if (max(ncells) > 50) {
    stop("Too many cambial cells, use another set of parameters.")
  }
  
  if (max(ncells) < 1) {
    stop("No cambial cell, use another set of parameters.")
  }
  
  #################################
  ## GROWTH RATE LOADING
  # Load growth rates previously calculated either based on vsm or rings3
  # If not provided, call the calculation based on input temperatures.
  if (is.null(growth_rate)) {
    growth_rate <- rings3_growth_rate(Temp = Temp, gr_parameters = parameters)
    
    Gr <- growth_rate[["r_radial"]] # Rate for radial enlargement
    Grw <- growth_rate[["r_wall"]] # Rate for thickening - Note: dMmax = w * Vl * Grw (see Eq9)
    
  } else {
    if (!inherits(growth_rate, "growth_rate")) {
      stop("Input 'growth_rate' must be a 'growth_rate' object.")
    }
    
    # If only partially couple the VSM simulated radial growth rate, the algorithm still uses 
    # rings3 simulated rates for cell wall thickening
    
    if (full_rate) {
      Gr <- growth_rate[["r_radial"]] # Rate for radial enlargement
      Grw <- growth_rate[["r_wall"]] # Rate for thickening - Note: dMmax = w * Vl * Grw (see Eq9)
    } else {
      # If only partially couple the VSM simulated radial growth rate, the algorithm still uses 
      # rings3 simulated rates for cell wall thickening
      Gr <- growth_rate[["r_radial"]] # Rate for radial enlargement
      Grw <- growth_rate[["r_wall_T_r3"]] # Rate for thickening - Note: dMmax = w * Vl * Grw (see Eq9)
    }
    
  }
  
  #################################
  ## LOOP MODEL FOR EACH YEAR
  # Number of years
  iyear <- c(syear:eyear) 
  
  # ndays: number of days in the year
  # fday: first day of cambial release
  # fday <- c()
  ndays <- c()
  #ez_m = pz_m = tz_m <- matrix(nrow = 366, ncol = length(iyear))
  #dormancy_matrix <- matrix(nrow = 366, ncol = iyear)
  trw <- mxd <- mnd <- meanden <- wmass <- nxylem  <- numeric(length(iyear))
  #ncambium <- numeric(length(iyear))
  if(density_diagnostic){
    den_profiles <- matrix(NA, ncol = length(iyear), nrow = lmax)
  }
  
  for (cyear in 1:length(iyear)) { 
    
    if(lubridate::leap_year(iyear[cyear])) {
      ndays[cyear] <- 366
      dlength <- dlength_hour[,2]
    } else {
      ndays[cyear] <- 365
      dlength <- dlength_hour[-366,1]
    }
    
    #print(paste0('Running VSM-Rings3 model for Year: ', iyear[cyear]))
    
    # Temperature in Kelvin, note input is in degree C
    #temp <- Temp[1:ndays[cyear],cyear] + 273.15
    
    for (kday in 1:ndays[cyear]) {
      #kday = 1
      dorm <- dormancy_matrix[kday,cyear]
      
      # Temperature in Celsius Degrees relative to the freezing temperature
      #tC <- temp[kday]-tfc
      
      #if(dorm){
      # Calculate chill-day sum
      #  if((kday >= 306 || kday < 182) && tC <= tfc){
      #    cd <- cd + 1
      #  }
      # Calculate degree-day sum
      #  if (kday > 32 && kday < 182) {
      #    dd <- dd + max(0, tC - tfc)
      #  }
      
      # Required sum of degree-days (°C) from DOY 32 for dormancy release (Eq.18)
      #  dd_req <- dd_a + 4401.8 * exp(-0.042*cd)
      #  if(dd >= dd_req){
      #    dorm <- FALSE
      #    cd <- 0
      #    dd <- 0
      # Save first day (fday) of cambial release
      #    fday[cyear] <- kday
      # print(kday)
      #  }
      #}
      
      #if(kday == eday){
      #  dorm <- TRUE
      #}
      # Save dormancy and active status
      #dormancy_matrix[kday,cyear] <- dorm
      
      #################################
      ## CALL ZONE MODULE
      ## Calculate zone width for pz, ez, and tz based on Fig S2
      # Zone width is defined as: zk = ak + bk*dl in Eq17 (dl is day length)
      if(kday < 185){
        if(dorm){
          pz <- pz_a + pz_b * dlength[kday]
          ez <- pz
        }else{
          pz <- pz_a + pz_b * dlength[185]
          
          # Slope
          b_ez <- ((ez_a + ez_b * dlength[210]) - (ez_a + ez_b * dlength[185])) / (210 - 185 + 1)
          
          # Intercept
          a_ez <- (ez_a + ez_b * dlength[185]) - b_ez * 185
          
          # Enlargement zone width
          ez <- a_ez + b_ez * kday
        }
      }else{ # Greater than DOY 185
        pz <- pz_a + pz_b * dlength[kday]
        ez <- ez_a + ez_b * dlength[kday]
      }
      
      pz <- max(pz_min, pz)
      ez <- max(pz, ez)
      tz <- max(ez, tz_a + tz_b * dlength[kday])
      
      # Save distances of different zones
      #ez_m[kday,cyear] <- ez
      #pz_m[kday,cyear] <- pz
      #tz_m[kday,cyear] <- tz
      
      #################################
      ## CALL GROWTH MODULE
      # Initial settings:
      # dL: Radial increment of the cell (μm day−1)
      # dM_max: Maximum rate of cell-wall growth - this is a global variable
      #dL <- matrix(0, nrow = nfi, ncol = ncells_max)
      #dM_max <- matrix(0, nrow = nfi, ncol = ncells_max)
      dL[,] <- 0
      dM_max[,] <- 0
      # Growth rates have been previously calculated
      r <- Gr[kday,cyear]
      rw <- Grw[kday,cyear]
      
      # Radial length growth requires non-dormancy
      if(!dorm){
        # Loop over cells to compute radial and C-unlimited primary wall growth increments
        for (fi in 1:nfi) {
          for (ic in 1:ncells[fi]) {
            # Check if cell is in enlargement or proliferation zone
            if(D[fi, ic] <= ez){
              # Cell radial length increment (um um-1 day-1), Eq3
              dL[fi, ic] <- L[fi, ic] * (exp(rasym[fi, ic] * r) - 1)
              
              # Total cell volume (ml cell-1), Eq11
              Vc <- tal * ttl * L[fi, ic] / 1e12
              # Lumen volume (ml cell-1), Eq14
              Vl <- (tal - 2 * t_pw) * (ttl - 2 * t_pw) * (L[fi, ic] - 2 * t_pw) / 1e12
              # Potential rate of primary cell-wall growth (mg cell-1 day-1), Eq9
              dMp <- Vl * m0 * rw
              # The maximum possible wall volume based on primary wall thickness (mg cell-1), Eq10
              Vw <- Vc - Vl
              # Restrict wall mass growth with unlimiting carbohydrates to value obtained at the primary wall thickness (mg cell-1 day-1.
              # Eq13
              # This ensures that dM_max is greater than 0
              dM_max[fi, ic] <- min(dMp, rho_w * Vw - M[fi, ic])
              dM_max[fi, ic] <- max(0, dM_max[fi, ic])
            }
          }
        }
      }
      
      # Loop over cells to compute potential secondary wall growth
      # Wall thickening zone
      for (fi in 1:nfi) {
        for (ic in 1:ncells[fi]) {
          # Check cell is in wall thickening zone
          if((D[fi,ic] > ez) && (D[fi,ic] <= tz)){
            # Total cell volume (ml cell-1)
            Vc <- tal * ttl * L[fi,ic] / 1e12
            # Wall volume (ml cell-1), Eq12
            Vw <- M[fi,ic] / rho_w
            # Lumen volume (ml), Eq10
            Vl <- Vc - Vw
            # Wall mass growth with unlimiting carbohydrates (mg cell-1 day-1)
            dM_max[fi,ic] <- Vl * m0 * rw
          }
        }
      }
      
      ## Carbohydrate equilibrium
      #SUC <- matrix(0, nrow = nfi, ncol = ncells_max)
      SUC[,] <- 0
      
      out <- tryCatch({solve_carb_distribution(nfi, ncells, ncells_max, SUC, D, tz, Cbase, 
                                               dM_max, Km, res, TOL=TOL, ITMAX=itermax)},
                      error = function(e) { stop(sprintf("ERROR in solve_carb_distribution at year %d, day %d:\n%s", iyear[cyear], kday, e$message)) })
      
      dM <- out$dM
      SUC <- out$SUC
      
      ## Here, M is updated based on dM that is determined based on carbohydrate equilibrium
      # Increment cell radial length and wall masses
      for (fi in 1:nfi) {
        for (ic in 1:ncells[fi]) {
          L[fi,ic] <- L[fi,ic] + dL[fi,ic]
          M[fi,ic] <- M[fi,ic] + dM[fi,ic]
        }
      }
      
      # Recalculate cell positions
      D <- rings3_dist(D, L, nfi, f_phloem, pz, ncells)
      
      ## Proliferate cells
      #rasymn <- Ln <- Mn <- In <- matrix(NA, nrow = nfi, ncol = ncells_max)
      rasymn[,] <- NA_real_
      Ln[,] <- NA_real_
      Mn[,] <- NA_real_
      In[,] <- NA_real_
      
      if(!dorm){
        #################################
        ## CALL DIVIDE MODULE
        for (fi in 1:nfi) {
          # Initialize number of new cells
          nm <- 0
          # Loop over cells in initial file
          for (ic in 1:ncells[fi]) {
            # Cell in pz?
            if((D[fi,ic] <= pz)){
              # Critical radial length for division (µm)
              L_crit <- I[fi,ic]
              # Reached radial length for division?
              if (L[fi,ic] >= L_crit){
                # First cell in radial file is initial
                if(ic == 1){
                  ran <- runif(1)
                  # Xylem mother?
                  if(ran >= f_phloem){
                    xylem <- TRUE
                  }else{
                    xylem <- FALSE
                  }
                }
                
                # Za is noise on division
                Za <- rnorm(1, mean = 0, sd = sigma_a)
                Za <- min( 0.49, Za)
                Za <- max(-0.49, Za)
                
                # Sizes of daughter cells (µm)
                L1 <- L[fi,ic] * (0.5 - Za)
                L2 <- L[fi,ic] * (0.5 + Za)
                
                # Masses of daughter cells (mg cell-1)
                M1 <- M[fi,ic] * (0.5 - Za)
                M2 <- M[fi,ic] * (0.5 + Za)
                
                # Daughter size asymmetry relative to cell L1 (-)
                ab <- (L1 - L2) / (L1 + L2)
                
                # Dependence of rate of enlargement on relative birth size (scalar)
                rasymn[fi,ic+nm] <- 1.0 - gasym * ab
                
                # Assign new length and mass to new radial file
                Ln[fi,ic+nm] <- L1
                Mn[fi,ic+nm] <- M1
                
                # Noise on radial length at division
                Z <- rnorm(1, mean = 0, sd = sigma)
                
                # Radial length at division of cell L1 (µm)
                In[fi,ic+nm] <- fd * L1 + mu_b * (2 - fd + Z)
                In[fi,ic+nm] <- max(0.01, In[fi,ic+nm])
                
                # If cell L1 is a xylem mother and not the initial allocate cell L2 to new radial file
                if((ic > 1) || xylem){
                  # Increase number of new cells
                  nm <- nm + 1
                  # Dependence of rate of enlargement on relative birth size (scalar)
                  rasymn[fi,ic+nm] <- 1 + gasym * ab
                  # Length and mass of daughter cell L2
                  Ln[fi,ic+nm] <- L2
                  Mn[fi,ic+nm] <- M2
                  # Noise on radial length at division
                  Z <- rnorm(1, mean = 0, sd = sigma)
                  # Radial length at division of cell L2 (µm)
                  In[fi,ic+nm] <- fd * L2 + mu_b * (2 - fd + Z)
                  In[fi,ic+nm] <- max(0.01, In[fi,ic+nm])
                }
              }else{
                Ln[fi,ic+nm] <- L[fi, ic]
                Mn[fi,ic+nm] <- M[fi, ic]
                In[fi,ic+nm] <- I[fi, ic]
                rasymn[fi,ic+nm] <- rasym[fi, ic]
              }
            }else{
              Ln[fi,ic+nm] <- L[fi, ic]
              Mn[fi,ic+nm] <- M[fi, ic]
              In[fi,ic+nm] <- I[fi, ic]
              rasymn[fi,ic+nm] <- rasym[fi, ic]
            }
          }
          
          # Assign new number of cells in file
          ncells[fi] <- min(ncells[fi] + nm, ncells_max/2)
          
          # Assign cells in new file to cells in old file
          for (ic in 1:ncells[fi]) {
            L[fi, ic] <- Ln[fi, ic]
            M[fi, ic] <- Mn[fi, ic]
            I[fi, ic] <- In[fi, ic]
            rasym[fi, ic] <- rasymn[fi, ic]
          }
        }
      }
      
      # Recalculate cell positions
      D <- rings3_dist(D, L, nfi, f_phloem, pz, ncells)
      
    }
    
    #################################
    # End of year error catching
    if (max(D) < pz) {
      stop("Cells cannot leave the cambial zone, use another set of parameters.")
    }
    
    if (min(D) > pz) {
      stop("No cell in the cambial zone, use another set of parameters.")
    }
    
    ## END OF YEAR SUMMARY
    # Ring width and other density parameters
    # Ring width here is in um
    
    # The original script in Friend et al., (2022) does not seem to exclude cambial cells
    #  when calculating TRW...
    
    #for (fi in 1:nfi) {
    #  trw[cyear] <- trw[cyear] + sum(L[fi, 1:ncells[fi]])
    #}
    
    # In this R version we first exclude cambial cells before calculating TRW.
    # A. Friend. suggested using the equation: D[ncells[fi]] + L[ncells[nfi]]/2 -pz to determine the 
    # total width of each ring.
    # My inclination is that pz width may not always match with the summation of cell radial size within the cambial zone.
    # So in this version, we first determine whether is cell is the cambial or xylem cell.
    # Then, we calculate the sum of radial size for xylem cells.
    
    for (fi in 1:nfi) {
      last_pz_cell <- max(which(D[fi, ] <= pz))
      trw[cyear] <- trw[cyear] + sum(L[fi, (last_pz_cell+1):ncells[fi]])
    }
    
    ## This is the original code...
    # Work up profile as sum across files of 1um length
    #tM_mean <- 0
    #N_mean <- 0
    #profile <- numeric(lmax)
    
    #for (fi in 1:nfi) {
    #  N_mean <- N_mean + ncells[fi]
    #  for (ic in 1:ncells[fi]) {
    #    ia <- round(D[fi, ic]- L[fi, ic]/2)
    #    ib <- round(D[fi, ic]+ L[fi, ic]/2) - 1
    #    dens <- 1e-3 * M[fi, ic] / (tal * ttl * L[fi, ic] / 1e12)
    #    profile[ia:ib] <- profile[ia:ib] + dens
    #    tM_mean <- tM_mean + 1e3 * M[fi, ic]
    #  }
    #}
    
    # Updated code to average density profile for each radial file...
    profile_sum <- numeric(lmax)
    profile_count <- numeric(lmax)
    
    for (fi in 1:nfi) {
      nxylem[cyear] <- nxylem[cyear] + ncells[fi]
      for (ic in 1:ncells[fi]) {
        ia <- round(D[fi, ic] - L[fi, ic]/2)
        ib <- round(D[fi, ic] + L[fi, ic]/2) - 1
        dens <- 1e-3 * M[fi, ic] / (tal * ttl * L[fi, ic] / 1e12)
        profile_sum[ia:ib] <- profile_sum[ia:ib] + dens
        profile_count[ia:ib] <- profile_count[ia:ib] + 1
        wmass[cyear] <- wmass[cyear] + 1e3 * M[fi, ic] # total wood mass in grams
      }
    }
    
    profile <- ifelse(profile_count > 0, profile_sum / profile_count, NA)
    profile <- profile[!is.na(profile)]
    
    # This is mean density profile in 1 um
    # profile <- profile / nfi
    # Remove 0 values
    profile <- profile[profile > 0]
    # Remove profiles in pz zone
    profile <- profile[-c(1:(ceiling(pz)))]
    
    if(density_diagnostic){
      den_profiles[length(profile):1, cyear] <- profile
    }
    
    #tM_mean <- tM_mean / nfi
    #N_mean <- N_mean / nfi
    
    if (all(is.na(profile))) {
      mxd[cyear] <- NA_real_
      mnd[cyear] <- NA_real_
      meanden[cyear] <- NA_real_
    } else {
      mxd[cyear] <- max(profile, na.rm = TRUE)
      mnd[cyear] <- min(profile, na.rm = TRUE)
      meanden[cyear] <-  mean(profile, na.rm = TRUE)
    }
    #mxd[cyear] <- max(profile)
    #mnd[cyear] <- min(profile)
    #meanden[cyear] <-  mean(profile)
    trw[cyear] <- trw[cyear] / (nfi*1000)
    wmass[cyear] <- wmass[cyear] / nfi
    nxylem[cyear] <- round(nxylem[cyear] / nfi)
    
    ###############################
    ## Before beginning of following year, remove all non-pz cells
    for (fi in 1: nfi) {
      ic = 1
      while (D[fi, ic] <= pz) {
        ic = ic + 1
      }
      ncells[fi] = ic -1
    }
    
    # Error catching
    if (max(ncells) > 50) {
      stop("Too many cambial cells, use another set of parameters.")
    }
    
    if (max(ncells) < 1) {
      stop("No cambial cell, use another set of parameters.")
    }
    #ncambium[cyear] <- round(sum(ncells) / nfi)
  }
  
  #################################
  ## Export Output
  mxd[is.infinite(mxd)] <- NA
  mnd[is.infinite(mnd)] <- NA
  meanden[is.infinite(meanden)] <- NA
  
  #
  output = list()
  # Write output data to a single structure
  output$startYear <- syear
  output$endYear <- eyear
  output$simulationLength <- (eyear - syear + 1)
  output$latitude <- phi
  output$trw <- trw
  output$mxd <- mxd
  output$mnd <- mnd
  output$meanden <- meanden
  output$wmass <- wmass
  output$nXylem <- nxylem
  #output$nCambium <- ncambium
  if(density_diagnostic){
    output$den_profile <- den_profiles[!apply(den_profiles, 1, function(x) all(is.na(x))), ]
  }
  output$startDay <- sday
  output$endDay <- eday
  output$parameters <- parameters
  
  class(output) <- "rings3_out"
  return(output)
}

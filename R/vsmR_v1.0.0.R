#' Run Vaganov-Shashkin Cambial Growth Model (VSM)
#' 
#' Runs VSM using a single set of parameters.
#' This function is a port of the MATLAB implementation by Anchukaitis et al. (2020).
#' It therefore includes the ENVIRONMENT and CAMBIUM blocks of the original VSM described 
#' by Vaganov et al. (2006).
#' 
#' @param Temp A numeric matrix (366 x number of years) of daily temperature (°C).
#'  Data for day 366 must be provided for leap years. The 366th row should be 
#'  \code{NA} for non-leap years.
#' @param Prec A numeric matrix (366 x number of years) of daily precipitation (mm).
#'  Data for day 366 must be provided for leap years. The 366th row should be 
#'  \code{NA} for non-leap years.
#' @param phi Numeric. Latitude of the site (decimal degrees).
#' @param syear Integer. Start year of simulation.
#' @param eyear Integer. End year of simulation.
#' @param parameters A list containing a single set of model parameters returned
#'  from \code{\link{build_parameter}} using \code{method = "mc"}.
#'  The initial soil moisture \code{Wo} (v/v) is limited to the range between
#'  \code{Wmin} and \code{Wmax}; the value used is returned in
#'  \code{parameters}.
#'
#' @return A 'vsm_out' object containing the VSM simulation output:
#' \itemize{
#'   \item \code{startYear}: Start year of simulation.
#'   \item \code{endYear}: End year of simulation.
#'   \item \code{simulationLength}: Length of simulation.
#'   \item \code{latitude}: Latitude of the site.
#'   \item \code{trw}: Normalized ring width (number of xylem cells divided by mean xylem cells).
#'   \item \code{trws}: Normalized ring width ('cell size' divided by the average 'cell size').
#'   \item \code{nXylem}: Simulated number of xylem cells.
#'   \item \code{nCambium}: Simulated number of cambial cells.
#'   \item \code{Gr}: Overall growth rate (unitless, 366 x number of years).
#'   \item \code{GrT}: Temperature-related growth rate (unitless, 366 x number of years).
#'   \item \code{GrW}: Moisture-related growth rate (unitless, 366 x number of years).
#'   \item \code{GrE}: Energy-related growth rate (unitless, 366 days).
#'   \item \code{transpiration}: Transpiration (366 x number of years).
#'   \item \code{sm}: Soil moisture (366 x number of years).
#'   \item \code{snowdepth}: Snow depth (366 x number of years).
#'   \item \code{snowmelt}: Snowmelt (366 x number of years).
#'   \item \code{soilDepth}: Soil depth (366 x number of years).
#'   \item \code{fday}: First day of tree growth.
#'   \item \code{startDay}: Day of the first differentiation.
#'   \item \code{endDay}: Day of the last differentiation.
#'   \item \code{parameters}: A list of parameters used for VSM.
#'   \item \code{cellCount}: Cell count per day.
#' }
#'   
#' @references 
#' \insertRef{anchukaitis2020}{virtualRings}
#' 
#' \insertRef{vaganov2006}{virtualRings}
#' 
#' @examples
#' # Read the standard VSM parameter file in CSV format
#' file_path <- system.file("extdata", "VSM_parameter_sheet.csv", package = "virtualRings")
#' vsm_param <- read.csv(file_path)
#' 
#' # Build default parameter input for a single run
#' param_input_single <- build_parameter(vsm_param, method = "mc", n_sets = 1)
#' 
#' # Load the White Mountains daily climate data
#' data(wmclim)
#' 
#' # Run the VSM using a single set of parameters
#' vsm_single_out <- vsmR(Temp = wmclim$Temp, 
#'                 Prec = wmclim$Prec, 
#'                 phi = wmclim$phi, 
#'                 syear = 1956, 
#'                 eyear = 1977, 
#'                 parameters = param_input_single[[1]])
#' 
#' # Visualization
#' data(wmcrn)
#' plot(1956:1977, vsm_single_out$trw, type = "l", ylim = c(0, 1.5), 
#'      xlab = "Year",ylab = "Normalized TRW")
#' lines(1956:1977, wmcrn$trw, col = 2, lwd = 2)
#' legend("topright", legend = c("Simulated", "Observed"),
#'        col = c("black", "red"), lwd = 2, bty = "n")
#' 
#' @importFrom Rdpack reprompt
#' @export

vsmR <- function(Temp, Prec, phi, syear, eyear, parameters) {
  
  #################################
  # Check if input variables are there
    #=== Input checks ===
    if (missing(Temp)) stop("Temp is required.")
    if (missing(Prec)) stop("Prec is required.")
    if (missing(phi)) stop("phi is required.")
    if (missing(syear)) stop("syear is required.")
    if (missing(eyear)) stop("eyear is required.")
    if (missing(parameters)) stop("parameters is required.")
    
    if (!is.matrix(Temp) || !is.matrix(Prec)) {
      stop("Temp and Prec must be matrices.")
    }
    
    if (is.null(Temp) || is.null(Prec) || length(Temp) == 0 || length(Prec) == 0) {
      stop("Temp and Prec cannot be NULL or empty.")
    }
    
    if (!is.numeric(phi) || length(phi) != 1) {
      stop("phi must be a single numeric value.")
    }
    
    if (!is.numeric(syear) || !is.numeric(eyear) ||
        length(syear) != 1 || length(eyear) != 1) {
      stop("syear and eyear must be single numeric values.")
    }
    
    if (eyear < syear) {
      stop("eyear must be >= syear.")
    }
    
    if (!is.list(parameters)) {
      stop("parameters must be a list.")
    }
    
  # existing checks continue...
  ## INITIALIZATION AND ERROR CATCHING
  # Unlist parameters to working environment
  list2env(parameters, envir = environment())

  # Initial soil moisture must lie between the wilting point and field capacity
  if (Wo < Wmin || Wo > Wmax) {
    Wo <- min(max(Wo, Wmin), Wmax)
    parameters$Wo <- Wo
  }
  
  # Declare variables to satisfy R CMD check
  # These are extracted from the parameters list via list2env() above
  # I am not quite sure if the below scripts really work - FW
  #  b10 <- b1 <- b11 <- b14 <- b15 <- rootd <- Wo <- SNo <- Tg <- K9 <- 
  #  Tm <- K10 <- K1 <- a1 <- a2 <- Tf1 <- Tf2 <- Tf3 <- Tf4 <- 
  #  Wf1 <- Wf2 <- Wf3 <- Wf4 <- b9 <- b8 <- b5 <- b6 <- b7 <- b4 <- 
  #  k2 <- k3 <- K4 <- SNmt <- SNr <- k1 <- Pmax <- rated <- Wmin <- Wmax <- NULL

  #cat("Vaganov-Shashkin Cambial Growth Model [vsmR] [version 1.0]")
  
  #=== Input checks ===
  # This should have been done 
  # Temp and Prec matrices must have the same structure
  if(nrow(Temp) != 366 || nrow(Prec) != 366){
    stop("Temp and Prec must have 366 rows (days).")
  }
  
  if(ncol(Temp) != ncol(Prec)){
    stop("Temp and Prec must have same length.")
  }
  # Must have a starting year
  
  # The number of columns must correspond to the time period defined
  if(ncol(Temp) != (eyear-syear+1)){
    stop("Simulation period must match with climate length.")
  }
  
    # Change matrix creation below
  # Define each variable as a matrix explicitly
  n_days <- 366
  n_years <- (eyear - syear + 1)
  
  GrT <- matrix(NA, nrow = n_days, ncol = n_years)        # Relative growth rates for temperature
  GrW <- matrix(NA, nrow = n_days, ncol = n_years)        # Relative growth rates for moisture
  sm <- matrix(NA, nrow = n_days, ncol = n_years)         # Soil moisture
  snow <- matrix(NA, nrow = n_days, ncol = n_years)       # Snow depth
  dep <- matrix(NA, nrow = n_days, ncol = n_years)        # Rooting depth
  Gr <- matrix(NA, nrow = n_days, ncol = n_years)         # Overall daily growth rate
  stm <- matrix(NA, nrow = n_days, ncol = n_years)        # Soil depth modifier
  GrTrans <- matrix(NA, nrow = n_days, ncol = n_years)    # Growth rate used for transpiration
  trans <- matrix(NA, nrow = n_days, ncol = n_years)      # Transpiration
  xmelt <- matrix(NA, nrow = n_days, ncol = n_years)      # Snow melt
  cellCount <- matrix(NA, nrow = n_days, ncol = n_years)  # Cell count per day
  

  # # Daily growth/environment variables
  # # GrT: relative growth rates for temperature
  # # GrW: relative growth rates for moisture
  # # sm: soil moisture
  # # snow: snow depth
  # # dep: rooting depth?
  # # Gr: overall daily growth rate
  # # stm:?
  # # GrTrans: growth rate used for transpiration
  # # trans: transpiration
  # # xmelt: snow melt
  # # cellCount
  # GrT <- GrW <- sm <- snow <- dep <- Gr <- stm <- 
  #   GrTrans <- trans <- xmelt <- cellCount <- matrix(NA, nrow = 366, ncol = (eyear - syear + 1))
  
  # Cell array variables
  # )
  SI  <- matrix(NA, nrow = 200, ncol = (eyear - syear + 1)) # SI: Soil moisture index (or stress index
  RT  <- matrix(NA, nrow = 200, ncol = (eyear - syear + 1)) # RT: Radial growth rate (or temperature growth response)
  AT  <- matrix(NA, nrow = 200, ncol = (eyear - syear + 1)) # AT: Age or accumulated temperature (thermal sum)
  KP  <- matrix(NA, nrow = 200, ncol = (eyear - syear + 1)) # KP: Growth rate coefficient (often used in Vaganov–Shashkin models)
  DIV <- matrix(NA, nrow = 200, ncol = (eyear - syear + 1)) # DIV: Cell division count (number of cambial cells produced)

  # # SI:
  # # RI:
  # # AT:
  # # DIV:
  # # Allow a maximum number of 200 cells produced per year
  # SI <- RT <- AT <- KP <- DIV <- matrix(NA, nrow = 200, ncol = (eyear - syear + 1))

  # Parse operating variables from parameter and climate data
  # Parameter renaming isn"t really necessary but is done to follow the original FORTRAN
  Vm <- b10     # Fixed growth rate in S, G2, and M phases of mitosis
  Vs <- b1      # Minimum critical growth, parameterized, otherwise dormancy
  SIG1 <- b11   # Maximum size of cell in G1 phase
  SIM <- b14    # Maximum cell size before mitosis occurs
  tc <- b15     # This is the time step in the cambial model
  tn0 <- 1/tc     # ... which determines the cambial model iterations per model day
  
  # set the initial soil depth to the rooting depth from the parameters
  dep[1,1] <- rootd
  
  #################################
  ## SOLAR RADIATION
  # Calculate two insolation vectors, one for normal and one for leap year
  # Call the vectors as needed within the year loop depending on value of ydays
  # Preallocate for speed and use the original FORTRAN formulation
  
  ndl <- day_length(phi, method = "vsm")
  
  #################################
  ## GROWTH MODELING MODULE
  # iyear = is the calendar year the model is currently working on (e.g. 1977, 1978, 1979 ...)
  # cyear = is the integer number of simulation year (e.g. 1st, 2nd, 3rd ...)
  
  iyear <- c(syear:eyear) 
  # Begin cycling over years
  
  # Some empty vectors to be filled in the loop
  ndays <- ncambium <- nring <- fday <- stday <- sday <- eday <- nxylem <- numeric()
  
  for (cyear in 1:length(iyear)) { 
    #cyear <- 7
    #cat("Modeling", iyear[cyear], "...", "\n")
    if(lubridate::leap_year(iyear[cyear])){
      ndays[cyear] <- 366
    }else{
      ndays[cyear] <- 365
    }
    
    #################################
    ## INITIALIZE CAMBIUM
    # Set the initial state of the cambium and a few other things if this the first simulation year
    # ndc <- 0    # define as empty prior to loop. # feng annotated this because it is a parameter input
    
    if(iyear[cyear] == syear || ndc == 0){ 
      # If this is the first year of the simulation, create a generic cambium
      ncambium[cyear] <- 1                 # Create a single cambial cell ...
      SI[1,cyear] <- SIM/2                 # Start it at half the size it needs to achieve mitosis
      DIV[1,cyear] <- 1                    # Make it capable of division
      nring[cyear] <- ncambium[cyear]      # Number of cells in the file, calculated as nring = all tracheids + all cambial cells
      RT[1,cyear] <- 0                     # Initialize the characteristics of that first cambial cell for the first year
      AT[1,cyear] <- 0                     # Initialize the characteristics of that first cambial cell for the first year
      KP[1,cyear] <- 0                     # Initialize the characteristics of that first cambial cell for the first year
      sm[1,1] <- Wo                        # Initialize soil moisture from the parameter file for the first day of the simulation
      snow[1,1] <- SNo                     # Initialize snow depth from the parameter file for the first day of the simulation
      ndiv <- 0                            # Number of divisions
    }else{
      # Otherwise, this information is taken from end of previous growth season"s cambium
      ncambium[cyear] <- ncambium[cyear-1] # New cambium is the cambium from the end of the previous year
      nring[cyear] <- ncambium[cyear]      # The number of total cells is equal to the number of cambials cells, to start
      SI[1:ncambium[cyear],cyear] <- SI[1:ncambium[cyear],cyear - 1]
      DIV[1:ncambium[cyear],cyear] <- DIV[1:ncambium[cyear],cyear - 1]
      RT[1:ncambium[cyear],cyear] <- 0
      KP[1:ncambium[cyear],cyear] <- 0
      AT[1:ncambium[cyear],cyear] <- 0
      ndiv <- 0                            # Reset the number of divisions that have occurred
    }  
    
    #################################
    ## INITIATE GROWTH
    # Calculate growing degree days; When it is time to start growth?
    sum_temperature <- -Inf # (Re)initialize sum-of-temperature variable
    tt <- 1 # Begin on the first day of the year (day counter)

    while(sum_temperature < Tg && tt <= ndays[cyear]){ # Should be <=?
      # As long as sum-of-temperatures has not crossed threshold to begin growth ...
      # Used sum (for Octave) over the period set in the parameter K(9)
      #if(tt+K9 <= 366){    <- jeff made this change to what is below and it may prevent indexing out of bounds
       if(tt+K9 <= nrow(Temp)){
        sum_temperature <- sum(Temp[tt:(tt+K9),cyear]) 
        fday[cyear] <- tt+K9 # Set the first day to begin growth to the current day (in case we cross the threshold)
      }else{
        fday[cyear] <- tt # Set the first day to begin growth to the current day (in case we cross the threshold)
      }
      tt <- tt + 1                      # Increment the day counter
    }
    # Once growing degree days have crossed threshold, cambial activity can begin
    
    #################################
    ## SOIL THAWING
    # Calculate growing degree days; When is it time to start soil thaw?
    sum_st_temperature <- -Inf # (Re)initialize sum-of-temperature variable
    st <- 1 
    
    while(sum_st_temperature < Tm && st < ndays[cyear]-K10){
      # As long as sum-of-temperatures has not crossed threshold to begin thaw ...
      # Sum (for Octave), over the period set in the parameter K(10)
      sum_st_temperature <- sum(Temp[st:(st+K10),cyear])
      stday[cyear] <- st + K10
      st <- st + 1
      
      if (st == ndays[cyear] - (K10 + 1)) {
        stday[cyear] <- ndays[cyear]
      }  # Condition where soil thaw never begins (uncommon at best)
    }

    # Calculate soil thaw and rooting depth for every day of the year, 
    # which modifies soil moisture availability and other parameters
    if(K1 == 0){ # If soil thaw is turned "off" ...
      dep[1:ndays[cyear],cyear] <- rootd  # Rooting depth is just a constant based on the parameters
    }else{
      dep[1:ndays[cyear],cyear] <- 0  # The original defaults to refreezing the soil at the beginning of each year
      for (i in (stday[cyear]+1):ndays[cyear]){
        dep[i,cyear] <- dep[i-1,cyear] + a1 * Temp[i-1,cyear] * exp(-a2 * dep[i-1,cyear])
        if(dep[i,cyear] < 0){ # Error catching, has to be a minimum root depth, of course
          dep[i,cyear] <- 0
        }
        if(is.na(dep[i,cyear])){ # Error catching
          dep[i,cyear] <- dep[i-1,cyear]
          if(is.na(dep[i,cyear])){
            dep[i,cyear] <- rootd
          }
        }
      }
    }
    
    #################################
    ## -- day cycle -- ##
    # Begin cycling over days in a year, starting with the first day (fday) calculated above
    for (t in 1:ndays[cyear]) {
      #t=1
      tn <- tn0 # Number of times the cambium simulation will run per day
      
      ## CALCULATE EXTERNAL GROWTH RATES, GrT(t) and GrW(t) based on the piece-wise linear growth function
      ## We"ll do this twice, once for "Temp"erature, once for soil moisture ("W"ater)
      
      ## This procedure is simplified because I define a function to do it.
      # First, temperature
      x <- Temp[t,cyear]
      GrT[t,cyear] <- piece_wise_growth_rate(x = x, para = c(Tf1, Tf2, Tf3, Tf4))
 
      x <- sm[t,cyear]
      GrW[t,cyear] <- piece_wise_growth_rate(x = x, para = c(Wf1, Wf2, Wf3, Wf4))
      
      # Are we in a leap year?
      if(ndays[cyear]==366){
        GrE <- ndl[,2]
      }else{
        GrE <- ndl[,1]
      }
      
      #% modifier for growth rate based on depth, but only if the thaw depth is less than the root depth
      if(dep[t,cyear] < rootd){
        stm[t,cyear] <- dep[t,cyear]/rootd
      }else{
        stm[t,cyear] <- 1
      }
     
      #################################
      # CAMBIAL MODEL
      # Daily growth rate calculation
      Gr[t,cyear] <- GrE[t] * min(GrT[t,cyear],GrW[t,cyear]*stm[t,cyear])
      
      # Start growth?
      # Only enter the growth and cambial blocks if it"s time to start growth, otherwise, skip to end of the day cycle
      if(t >= fday[cyear]){
        
        #################################
        ## -- cambial (c) cycle -- ##
        # Begin cambial model cycle (c cycle), at fraction-of-a-day steps (e.g. 5 times per day)
        
        for(c in 1:tn){
          # Begin with the first cell in the file, working from the cambial initial outward
          
          #################################
          ## -- j cycle -- ##
          # While there are still cells in the file to be operated on ...
          # Vmin: Minimum growth rate
          # Vo: Position specific modifier for Gr(t)
          # V: Position specific growth rate
          j <- 1
          
          Vmin = Vo = V <- c()
          while(j <= nring[cyear]){
            #j=1
            # Minimum growth rate for position in the cell file
            Vmin[j] <- b9 * (exp((b8 + j*b5)*0.4) - 5)
            # Position specific modifier for Gr(t)
            Vo[j] <- (b6 * j * b5) + b7      
            # Position specific growth rate
            V[j] <- Vo[j] * Gr[t,cyear] * b4
            
            # Proceed through the j-cycle decision tree
            if(DIV[j,cyear] != 0){ # If the cell hasn"t differentiated yet ...
              if(SI[j,cyear] <= SIG1){ # If the cell in position j is not yet large enough to divide ...
                if(V[j] < Vs){ # Check if the cell enters dormancy
                  j <- j + 1
                }else{
                  if(V[j] < Vmin[j]){ # Check if the cell is growing too slowly, if it is ...
                    DIV[j,cyear] <- 0 # The cell can no longer divide
                    RT[j,cyear] <- t+(c*tc) # The time it exited the cambium (differentiated) is recorded
                    j = j + 1
                  }else{ # If the cell is growing fast enough ...
                    SI[j,cyear] <- SI[j,cyear] + (V[j]*tc) # Increment cell size as a function of growth rate
                    AT[j,cyear] <- AT[j,cyear] + tc # Increment time in cambium by cambium time step (fraction of a day)
                    j = j + 1
                  }
                }
              }else{ 
                # If the cell size is larger than the maximum for phase G1, start mitotic cycle (S, G2, and M phases)
                SI[j,cyear] <- SI[j,cyear] + (Vm*tc) # Increment the time spent in the cambium
                AT[j,cyear] <- AT[j,cyear] + tc # While in the mitotic cycle (~S,G2) grow at constant rate
                
                if(SI[j,cyear] <= SIM){ # Is the cell big enough to divide yet?
                  j = j + 1 # If not, go to the next cell in the file and work on it
                }else{ # If it is, it"s time to divide
                  ndiv <- ndiv + 1 # Log this division
                  nring[cyear] <- nring[cyear] + 1 # Cell Divides! now, increase the number of cells in the ring by one ...
                  SI[(j+2):nrow(SI),cyear] <- SI[(j+1):(nrow(SI)-1),cyear]  # and move everything in the file to account for the "new" cell
                  AT[(j+2):nrow(AT),cyear] <- AT[(j+1):(nrow(AT)-1),cyear]  # daughter cells are rows above mother cell
                  RT[(j+2):nrow(RT),cyear] <- RT[(j+1):(nrow(RT)-1),cyear]
                  KP[(j+2):nrow(KP),cyear] <- KP[(j+1):(nrow(KP)-1),cyear]
                  DIV[(j+2):nrow(DIV),cyear] <- DIV[(j+1):(nrow(DIV)-1),cyear]
                  
                  # The "new" cell, in position j
                  RT[j,cyear] <- 0 # New cell hasn"t yet differentiated ...
                  SI[j,cyear] <- SI[j,cyear]/2 # New cell is half the size of the mother cell ...
                  KP[j,cyear] <- KP[j,cyear] + 1 # Increment the number of times the cell has divided by one
                  DIV[j,cyear] <- DIV[j,cyear] # New cell is capable of division
                  AT[j,cyear] <- AT[j,cyear]
                  
                  # The new cell, in position j+1
                  j <- j + 1
                  SI[j,cyear] <- SI[j - 1,cyear] # New cell is half the size of the mother cell ...
                  AT[j,cyear] <- AT[j - 1,cyear]
                  RT[j,cyear] <- RT[j - 1,cyear]
                  KP[j,cyear] <- KP[j - 1,cyear]
                  DIV[j,cyear] <- 1 # New cell is capable of division
                  j <- j + 1
                }
              }# finished with current position j, ready to go to the next
            }else{
              j <- j + 1
            }
          } # End j cycle
          # Before the beginning of the next cambial (c) cycle, account for state of the cellular file in a multidimensional array
          # not currently operational for speed purposes, since not yet used elsewhere
          # ccells(t,c,cyear) = nring(cyear);                            % number of total cells
          # ccambium(t,c,cyear) = sum(~isnan(DIV(:,cyear)));             % number of those cells which can divide (e.g. are still in the cambium)
          # cxylem(t,c,cyear) = ccells(t,c,cyear) - ccambium(t,c,cyear); % number of differentiated cells
        } # End c-cycle
      } # End of day (t-cycle) here; soil moisture, transpiration, snow melt, soil thaw
      
      #If growth wasn"t started yet, but we still need to calculate snow melt, changes in soil moisture, etc., the day cycle jumps to here
      
      #################################
      ## CALCULATE ENVIRONMENTAL VARIABLES
      # Calculate growth rate to use for the transpiration calculation (modified by rooting depth)
      if(t < fday[cyear]){
        GrTrans[t,cyear] <- 0 # no transpiration if no growth
      }else{
        GrTrans[t,cyear] <- Gr[t,cyear]
      }
      
      # Transpiration
      trt <- k2 * exp(Temp[t,cyear] * k3)
      trans[t,cyear] <- trt * GrTrans[t,cyear]
      
      # Calculate snow melting and modified precipitation
      # First, did it snow or rain? How much? Is there still snow, and did it melt?
      if(K4 == 0) {
        snow[t,cyear] <- 0 # Snow?
        prsnow = 0 # Precipitation in form of snow
        xmelt[t,cyear] <- 0 # Melted snow
        prrain <- Prec[t,cyear] # Precipitation in form of rain
      }else if(Temp[t,cyear] <= SNmt){
        prsnow = Prec[t,cyear]
        prrain <- 0 # No rain
        xmelt[t,cyear] <- 0
      }else{
        prrain <- Prec[t,cyear]
        prsnow <- 0
        xmelt[t,cyear] <- SNr * (Temp[t,cyear] - SNmt) # Snow melts, if there is any.
        if(is.na(xmelt[t,cyear])){
          xmelt[t,cyear] <- 0}
        if((snow[t,cyear] - xmelt[t,cyear]) < 0){
          xmelt[t,cyear] <- snow[t,cyear]}
        if(xmelt[t,cyear] < 0){
          xmelt[t,cyear] <- 0}
      }
      
      # Next, we"ll figure out how much snow there will be for the next day
      if(t < ndays[cyear]){
        snow[t+1,cyear] <- snow[t,cyear] - xmelt[t,cyear] + prsnow # Snow for the next day is a function of melt and new snowfall
        if(snow[t+1, cyear] < 0){
          snow[t+1,cyear] <- 0 # Make sure we don"t have negative snow depths
        }
      }else if(t == ndays[cyear] && iyear[cyear] != eyear){
        # The last day of year
        snow[1,cyear+1] <- snow[t,cyear] - xmelt[t,cyear] + prsnow # Snow for the next day is a function of melt and new snowfall
        if(snow[1,cyear+1] < 0){
          snow[1,cyear+1] <- 0 # Make sure we don"t have negative snow depths
        }
      }
        
      # Calculate soil moisture for the next day
      K6 <- min(k1 * prrain, Pmax) # Soil moisture recharge cannot exceed maximum daily infiltration
      xm <- min(xmelt[t,cyear],Pmax) # Soil moisture recharge from snow melt cannot exceed maximum daily infiltration
      w <- sm[t,cyear] * dep[t,cyear] * (1 - rated) + K6 - trans[t,cyear] + xm # Available water used for soil moisture calculation
        
      #if(is.na(w) | w <=0){w=0} # Error catching, available snow can"t be less than zero
      # jeff changed to below
      if(is.na(w) || w <= 0){w <- 0}
      
      if(t < ndays[cyear]){
        if(dep[t+1,cyear] > 0){#... as long as soil isn"t completely frozen ... 
          sm[t+1,cyear] <- w/dep[t+1,cyear]
          if(sm[t+1,cyear] <= Wmin){ # Error catching
            sm[t+1,cyear] <- Wmin}
          if(sm[t+1,cyear] >= Wmax){ # Error catching
            sm[t+1,cyear] <- Wmax}
          if(is.na(sm[t+1,cyear])){
            sm[t+1,cyear] <- Wmin}
          }else{
            sm[t+1,cyear] <- sm[t,cyear]}
        # Check for soil moisture above Wmax or below Wmin
        # This is the last day of the year, so sm data for next day needs to be saved in sm[1,cyear+1]
        }else if(t == ndays[cyear] && iyear[cyear] != eyear){ 
          if(dep[t,cyear] > 0){
            sm[1,cyear+1] <- w/dep[t,cyear]
          }else{
            sm[1,cyear+1] <- Wmin}
          if(sm[1,cyear+1] <= Wmin){ # Error catching
            sm[1,cyear+1] <- Wmin}
          if(sm[1,cyear+1] >= Wmax){ # Error catching
            sm[1,cyear+1] <- Wmax}
          if(is.na(sm[1,cyear+1])){
            sm[1,cyear+1] <- Wmin}
        } 
      cellCount[t,cyear] <- nring[cyear]
    } # End day (t) cycle
  
  # Cambial state
  # Accounting for the state of the cambium and other annually resolved variables
  i <- which(!is.na(DIV[,cyear]))
  ncambium[cyear] <- sum(DIV[i,cyear]) # Number of cells in the cambium for the start of the next year
    
  ii <- intersect(which(RT[, cyear] > 0), which(!is.na(RT[, cyear]))) # Look for non-NaN and non-zero values within RT
  if(length(ii) > 0){ # Not empty
    # Record start of growth (sday) as time of first differentiation
    sday[cyear] <- RT[ii[length(ii)],cyear] 
    # Record end of growth (eday) as time of last differentiation
    eday[cyear] <- RT[ii[1],cyear] 
  }else{
    sday[cyear] = eday[cyear] <- NA
  }
    
  # Number of xylem (non cambium) cells
  nxylem[cyear] <- nring[cyear] - ncambium[cyear] # Number of tracheid cells in the ring for the year
  } # End of year cycle
  
 ## CELL SIZE MODULE
 #if(cellsize){}
  
 ## FINAL ACCOUNTING AND OUTPUTS
 # Create two kinds of normalized ring width chronology using number of rings
 trw <- nxylem/mean(nxylem, na.rm = T) # calculate tree-ring width by cell number (good approximation)
 trws <- colSums(SI, na.rm = T)/mean(colSums(SI, na.rm = T)) # calculate tree-ring width by cell "size" (ring width as an of integration of Gr as filtered through the cambial model)

 output = list()
 # Write output data to a single structure
 output$startYear <- syear
 output$endYear <- eyear
 output$simulationLength <- (eyear - syear + 1)
 output$latitude <- phi
 output$trw <- trw
 output$trws <- trws
 output$nXylem <- nxylem
 output$nCambium <- ncambium
 output$Gr <- Gr
 output$GrT <- GrT
 output$GrW <- GrW
 output$GrE <- GrE
 output$transpiration <- trans
 output$sm <- sm
 output$snowdepth <- snow
 output$snowmelt <- xmelt
 output$soilDepth <- dep
 output$fday <- fday
 output$startDay <- floor(sday)
 output$endDay <- floor(eday)
 output$parameters <- parameters
 output$cellCount <- cellCount

 class(output) <- "vsm_out"
 return(output)
}

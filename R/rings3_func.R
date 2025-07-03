############################################################################################
# VSM Vaganov-Shashkin Cambial Growth Model coupled with Rings3 model.                     #
# version v1.0, by Feng Wang, January 2025.                                                #
# some functions in Fortran
# Citation:
############################################################################################
# Inputs:
sign_R <- function(a, b){
  if(b >= 0){
    return(abs(a))
  }else{
    return(-abs(a))
  }
}

# Helper function to calculate FS (equivalent to FUNC subroutine)
calculate_FS <- function(fi, SG, ncells_alive, SUC, dM, dM_max, Km, res, Sp) {
  ic <- ncells_alive
  
  # Prescribed carbohydrate concentration in last cell
  S1 <- SG
  SUC[fi, ic] <- SG
  
  # Calculate wall growth for last cell
  dM[fi, ic] <- dM_max[fi, ic] * S1 / (S1 + Km)
  tmp <- dM[fi, ic]
  
  # Process remaining cells in reverse order
  for(ic in seq(ncells_alive - 1, 1, by = -1)){
    SUC[fi, ic] <- SUC[fi, ic + 1] + res * tmp
    dM[fi, ic] <- dM_max[fi, ic] * SUC[fi, ic] / (SUC[fi, ic] + Km)
    tmp <- tmp + dM[fi, ic]
  }
  
  # Calculate S2
  S2 <- 0
  for(ic in 1:ncells_alive){
    for(jc in ic:ncells_alive){
      S2 <- S2 + res * dM[fi, jc]
    }
  }
  S2 <- Sp - S2
  
  return(list(
    FS = S1 - S2,
    SUC = SUC,
    dM = dM
  ))
}

# Brent's method for root finding (equivalent to ZBRENT subroutine)
find_root_zbrent <- function(fi, Sp, ncells_alive, SUC, dM, dM_max, Km, res, 
                             TOL = TOL, EPS, ITMAX) {
  # Initialize bounds
  x1 <- 0
  x2 <- Sp
  a <- x1
  b <- x2
  
  # First function evaluation at a
  result <- calculate_FS(fi, a, ncells_alive, SUC, dM, dM_max, Km, res, Sp)
  fa <- result$FS
  SUC <- result$SUC
  dM <- result$dM
  
  # Second function evaluation at b
  result <- calculate_FS(fi, b, ncells_alive, SUC, dM, dM_max, Km, res, Sp)
  fb <- result$FS
  SUC <- result$SUC
  dM <- result$dM
  
  # Check if root is bracketed
  if (fb * fa > 0) {
    stop(sprintf("Root must be bracketed for ZBRENT: fa=%f, fb=%f", fa, fb))
  }
  
  c <- b
  fc <- fb
  
  for (iter in 1:ITMAX) {
    if (fb * fc > 0) {
      c <- a
      fc <- fa
      dz <- b - a
      e <- dz
    }
    
    if (abs(fc) < abs(fb)) {
      a <- b
      b <- c
      c <- a
      fa <- fb
      fb <- fc
      fc <- fa
    }
    
    # Convergence check
    tol1 <- 2 * EPS * abs(b) + 0.5 * TOL
    xm <- 0.5 * (c - b)
    
    if (abs(xm) <= tol1 || fb == 0) {
      zbrent_out <- b
      break  # Exit loop but continue to final return
    }
    
    # Try interpolation
    if (abs(e) >= tol1 && abs(fa) > abs(fb)) {
      s <- fb / fa
      if (a == c) {
        p <- 2 * xm * s
        q <- 1 - s
      } else {
        q <- fa / fb
        rz <- fb / fc
        p <- s * (2 * xm * q * (q - rz) - (b - a) * (rz - 1))
        q <- (q - 1) * (rz - 1) * (s - 1)
      }
      
      if (p > 0) {
        q <- -q
      }
      p <- abs(p)
      
      if (2 * p < min(3 * xm * q - abs(tol1 * q), abs(e * q))) {
        e <- dz
        dz <- p / q
      } else {
        dz <- xm
        e <- dz
      }
    } else {
      dz <- xm
      e <- dz
    }
    
    # Update a and evaluate new point
    a <- b
    fa <- fb
    
    if (abs(dz) > tol1) {
      b <- b + dz
    } else {
      b <- b + sign_R(tol1, xm)
    }
    
    # Evaluate function at new point
    result <- calculate_FS(fi, b, ncells_alive, SUC, dM, dM_max, Km, res, Sp)
    fb <- result$FS
    SUC <- result$SUC
    dM <- result$dM
  }
  
  if (iter >= ITMAX) {
    stop("ZBRENT exceeded maximum iterations")
  }
  
  # Return final values, matching Fortran's unconditional zbrent_out = b
  return(list(
    zbrent_out = b,
    SUC = SUC,
    dM = dM
  ))
}

# Main carbohydrate distribution function (equivalent to CARB subroutine)
solve_carb_distribution <- function(nfi, ncells, ncells_max, SUC, D, tz, Cbase, 
                                  dM_max, Km, res, TOL=TOL, ITMAX=itermax){
  EPS <- .Machine$double.eps
  # Initialize dM matrix
  dM <- matrix(0, nrow = nfi, ncol = ncells_max)

  # Process each radial file
  for(fi in 1:nfi){
    # Count living cells
    ncells_alive <- sum(D[fi, 1:ncells[fi]] <= tz)
    
    # Skip if no living cells
    if(ncells_alive == 0) next
    
    # Set phloem carbohydrate concentration
    Sp <- Cbase
    
    # Find equilibrium using Brent's method - explicitly pass parameters
    result <- find_root_zbrent(fi, Sp, ncells_alive, SUC, dM, dM_max, Km, res,
                             TOL=TOL, EPS=EPS, ITMAX)
    
    # Get the equilibrium SG value
    SG <- result$zbrent_out
    SUC <- result$SUC
    
    # Make one final call to FUNC to ensure dM are at final equilibrium values
    final_result <- calculate_FS(fi, SG, ncells_alive, SUC, dM, dM_max, Km, res, Sp)
    SUC <- final_result$SUC
    dM <- final_result$dM
  }
  
  # Return the final matrices
  return(list(
    dM = dM,
    SUC = SUC
  ))
}

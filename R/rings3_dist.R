#' Computes Distance of Each Cell Center from Phloem in um (Internal).
#' 
#' @param D Numeric matrix. Distance of each cell center from phloem on DOY=1 (um).
#' @param L Numeric matrix. Radial length at birth (um).
#' @param nfi Integer (>= 1). Number of radial files to simulate.
#' @param f_phloem Numeric. Probability of initial dividing to phloem mother.
#' @param pz Numeric. Distance of proliferation (cambial) zone (um).
#' @param ncells Numeric vector. Maximum number of cells for each radial file.
#' 
#' @return A matrix of cell center from phloem.
#' @keywords internal

rings3_dist = function(D, L, nfi, f_phloem, pz, ncells) {
  for (fi in 1:nfi) {
    z_phloem = f_phloem * pz
    for (ic in 1:ncells[fi]) {
      if(ic == 1){
        D[fi, 1] = z_phloem + L[fi,1] / 2
      }else{
        D[fi,ic] = D[fi,ic-1] + L[fi,ic-1] / 2 + L[fi,ic] / 2
      }
    }
  }
  return(D)
}

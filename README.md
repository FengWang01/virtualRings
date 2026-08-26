# virtualRings

[![DOI]]

virtualRings is an R package that implements two process-based wood formation models: the Vaganov-Shashkin model (VSM; Vaganov et al. 2006; Anchukaitis et al. 2020) and the RINGS3 model (Friend et al.2022). VSM is a widely used model to simulate climate-driven radial tree growth while RINGS3 simulates both radial growth and wood density. virtualRings provides a unified framework for model simulation, calibration (parameter optimization) using bootstrap and CMA-ES approaches (Covariance Matrix Adaptation Evolution Strategy; Hansen and Ostermeier 2001), as well as parameter sensitivity analysis.

## Installation

To install version 1.2.0

```         
install_packages("virtualRings")

```

To install the development version

``` 
devtools::install_github("FengWang01/virtualRings")

```

## Usage 

Detailed examples and demonstrations of package usage are available in the vignettes.

## Authors

Feng Wang (University of Iowa); Jeff W. Atkins (Virginia Commonwealth University)

&nbsp; 
&nbsp;
&nbsp; 

## References:

Anchukaitis KJ, Evans MN, Hughes MK, Vaganov EA (2020). “An interpreted language implementation of the Vaganov–Shashkin tree-ring proxy system model.” Dendrochronologia, 60, 125677. doi:10.1016/j.dendro.2020.125677.

Vaganov EA, Hughes MK, Shashkin AV (2006). Growth dynamics of conifer tree rings: images of past and future environments, volume 183 of Ecological studies. Springer, Berlin. ISBN 978-3-540-26086-8.

Friend AD, Eckes-Shephard AH, Tupker Q (2022). “Wood structure explained by complex spatial source-sink interactions.” Nature Communications, 13(1), 7824. doi:10.1038/s41467-022-35451-7.

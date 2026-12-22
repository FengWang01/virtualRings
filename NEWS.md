# virtualRings 2.0.0

## Breaking changes

* "Bootstrap" calibration is renamed to Monte Carlo (MC) random sampling:
  * `build_parameter(method = "boot", nboot = )` is now
    `build_parameter(method = "mc", n_sets = )`; the returned class is
    `"mc_par_input"`.
  * `run_vsm_boot()` and `run_rings3_boot()` are renamed to `run_vsm_batch()`
    and `run_rings3_batch()`.
  * `method = "boot"` in `vsm_calibration()` and `rings3_calibration()` is now
    `method = "mc"`.
* The one-at-a-time sensitivity test is renamed from `method = "stest"` to
  `method = "oat"` in `build_parameter()`; the returned class is
  `"oat_par_input"`.

## New features

* Morris elementary-effects screening: `build_parameter(method = "morris")`,
  used by `vsm_sens_test()` and `rings3_sens_test()`. RINGS3 Morris metrics
  are computed from simulated medians, so `tr_obs` is optional there.
  `plot_sens_test()` shows a bootstrap interval of mu*.
* `plot_vsm_growth()` plots VSM daily growth-rate dynamics.
* `tr_obs` may contain `NA` in calibration.
* Vignettes are precomputed and include OAT, Morris and growth-rate examples.

## Bug fixes and minor changes

* VSM initial soil moisture `Wo` is now kept between `Wmin` and `Wmax`.
  When not fixed (`lower_bnd` != `upper_bnd`), `Wo` is sampled between
  `Wmin` and `Wmax` of the same parameter set in all `build_parameter()`
  methods and in CMA-ES calibration; the bound values themselves are not used.
  `default_value` is the initial soil moisture (v/v), used when `Wo` is fixed,
  for the default parameter set and as the CMA-ES start. `vsmR()` limits `Wo`
  to `Wmin`-`Wmax`.
* `run_vsm_batch(return_all = TRUE)` now returns every element of `vsmR()`
  output with the same names (previously `nCambium` was returned as `NA`, and
  `snowdepth` and `snowmelt` were dropped).
* `vsmR()` output has class `"vsm_out"`; its documentation now lists
  `snowdepth` and `snowmelt`.
* Updated VSM and RINGS3 parameter sheets (cambial parameters fixed at
  defaults, revised ranges).

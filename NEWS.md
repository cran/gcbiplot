# gcbiplot 0.3.0

* Package renamed from `canbiplotME` to `gcbiplot` (Gravity Canonical
  Biplot); functions renamed accordingly (`gcb()`, `gcb_data()`,
  `gcb_test()`, ...).
* The parametric bootstrap now follows the code of the final version of the
  thesis (`rev_funciones.R`): Cholesky factor of T + 1e-10 I,
  deviations drawn individual by individual, errors group by group, and
  replicate `b` generated after `set.seed(seed + b)`. With the seeds of the
  thesis the replicates are those of the thesis.
* New `boot_pvalue()`: (1 + #{t* >= t}) / (1 + R), with R the
  number of finite reference values (no tolerance).
* Failed bootstrap replicates are dropped when the deviation matrices are
  built, and one valid replicate suffices for a coefficient.
* `support_counts()` counts value zero with `== 0`; `identify_d6()` no longer
  applies the share-of-valid-replicates filter unless `valid` is given.
* The sign of the canonical axes is fixed only for the first `dim` axes.
* New `replicate_array()` and `select_components()`.
* New dataset `gcb_trade` (115 exporters, six regimes) and vignette
  `tesis`, which reproduces the main contrast of the thesis.

# gcbiplot 0.2.0

* New `gcb_permutation_test()`: permutation comparator of `gcb_test()`
  (section 3.6.1); it is expected to be liberal when the error distribution
  differs between groups, which the simulation study confirms.
* `gcb_reml()` documented as the metafor-based comparator; the Python port
  reproduces it to 1e-6.
* Simulation study (`inst/simulation/`) under a design calibrated to the
  thesis (6 blocs, 5 frictions, identification counts of Table 4.4): size of
  G0, G0 with independent errors and permutation; size under under-declared
  error (kappa = 2); power; family-wise error of the Holm pairs; coverage of
  R1-R4; bias of the moment estimator of T.

# gcbiplot 0.1.0

* First version: second stage (`gcb()`), null-hypothesis parametric bootstrap
  (`gcb_test()`), regions R1-R4, jackknife influence, size/power/coverage
  simulation, first stage for gravity data with pairs bootstrap and rule D6,
  dynamic extension and REML comparator.
* The second stage reproduces the reference implementation of the thesis
  (`funciones.R`) to 1e-10 (see `tests/testthat/test-reference.R`).

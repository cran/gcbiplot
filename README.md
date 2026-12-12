# gcbiplot

**Gravity Canonical Biplot (GCB) for grouped estimates measured with error** ·
*Biplot Canónico de coeficientes gravitacionales*

`gcbiplot` implements the procedure of the doctoral thesis
*Biplot canónico y modelo gravitacional de comercio: regímenes comerciales y
exportadores medidos con error* (Freire-Cadme, 2026). The individuals of a
canonical (MANOVA) biplot are **estimated coefficient vectors**, each with its
own measurement-error covariance, possibly correlated within groups and with
components that are not defined for every individual.

## Installation

```r
# from the source tarball delivered with the thesis
install.packages("gcbiplot_0.3.0.tar.gz", repos = NULL, type = "source")
# once on CRAN
install.packages("gcbiplot")
```

The first stage needs `fixest`; the REML comparator needs `metafor`.

## Reproducing the thesis

`data(gcb_trade)` holds the second-stage data of the thesis (115 exporters,
six regimes, five frictions, bootstrap replicates). `vignette("tesis",
package = "gcbiplot")` reproduces the main contrast: trace 18.579 with
p = 0.096 (1999 replicates of generator G0 with the seeds of the thesis) and
two of fifteen pairs different after Holm (EU-AfCFTA and EU-EMERGE).

## Minimal example

```r
library(gcbiplot)
data(gcb_sim)
fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))   # second stage
gcb_test(fit, B = 1999)                       # G0 bootstrap: trace, largest root, pairs (Holm), S
rg  <- gcb_regions(fit)                       # regions R1-R4
plot(fit, rg, region = "R3")
gcb_influence(fit)                            # jackknife + reference
gcb_simulate_tests(fit, nsim = 1000, B = 199) # validate the size in your design
```

From trade flows:

```r
s1  <- gravity_by_individual(data, "flow", "orig", "dest", "year",
                             frictions = c("ldist", "lang", "colony", "relig", "fta"),
                             group = "regime", controls = "contig")
bt  <- pairs_bootstrap(s1, data, R = 199)
cnt <- support_counts(data, "orig", "dest", binary = c("lang", "colony", "fta"))
idn <- identify_d6(s1$beta, bt$V, cnt, binary = c("lang", "colony", "fta"))
fit <- gcb(as_gcb_data(s1, bt, idn), S_vars = c("ldist", "lang"))
```

## Validation

`tests/testthat/test-thesis.R` checks that `gcb_trade` gives the trace, the
largest root and the fifteen pairwise distances of the thesis to 1e-10, and
that the seeds of the thesis give its bootstrap replicates.
`tests/testthat/test-reference.R` checks that the second stage reproduces the
reference implementation used in the thesis (`funciones.R`) to a tolerance of
1e-10 (heterogeneity, group means and their covariance, metric, eigenvalues,
markers, structure correlations and regions R1-R3). Other tests check
\(V'WV = I\), the scalar-product property, the unbiasedness of the moment
estimator, the equivalence with classical CVA (`MASS::lda`) without
measurement error and the size of the trace test under the null.

## Español

Paquete de R con el dispositivo de la tesis: primera etapa PPML con
coeficientes por exportador y bootstrap de pares, regla D6, modelo de dos
niveles, biplot canónico con exportadores medidos con error, bootstrap
paramétrico bajo H0 (G0), comparación por pares con Holm, estadístico S,
jackknife, regiones R1-R4, validación del tamaño, extensión dinámica y REML.
Ver `vignette("gcbiplot")` y, para reproducir el contraste principal de la
tesis, `vignette("tesis", package = "gcbiplot")`.

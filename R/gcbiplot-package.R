#' gcbiplot: canonical biplot for grouped estimates measured with error
#'
#' The package implements the procedure developed in the doctoral thesis
#' *Biplot canónico y modelo gravitacional de comercio: regímenes comerciales
#' y exportadores medidos con error* (Freire-Cadme, 2026). The individuals of
#' a canonical (MANOVA) biplot are estimated coefficient vectors, each with
#' its own measurement-error covariance, and the errors of the individuals of
#' a group may be correlated. Main functions:
#' \itemize{
#'   \item [gcb_data()]: input data (estimates, error covariances, groups,
#'     optional bootstrap replicates).
#'   \item [gcb()]: second stage (heterogeneity, group means, metric,
#'     canonical solution, markers).
#'   \item [gcb_test()]: null-hypothesis parametric bootstrap tests.
#'   \item [gcb_regions()], [gcb_influence()]: regions R1-R4 and jackknife.
#'   \item [gcb_simulate_tests()], [gcb_coverage()]: size, power and
#'     coverage by simulation.
#'   \item [gravity_by_individual()], [pairs_bootstrap()], [identify_d6()],
#'     [as_gcb_data()]: first stage for gravity data (requires \pkg{fixest}).
#'   \item [gravity_dynamic()], [dynamic_test()], [gcb_trajectory()]:
#'     dynamic extension.
#'   \item [gcb_reml()]: REML comparator (requires \pkg{metafor}).
#' }
#' @keywords internal
"_PACKAGE"

#' Size and power of the bootstrap tests by simulation
#'
#' Generates `nsim` datasets from the fitted two-level model and tests each
#' one with its own parametric bootstrap of `B` replicates, re-estimating the
#' common mean, the heterogeneity and the metric (section 4.6.1). With
#' `scale = 0` the data satisfy the null hypothesis and the rejection rates
#' estimate the size; with `scale > 0` the group means are the estimated ones
#' with their deviations from the common mean multiplied by `scale`, and the
#' rates estimate the power.
#'
#' The validation of the thesis uses two generators: the generator of the test
#' itself (`generator = "model"`) and a different, non-normal one
#' (`generator = "t4-replicate"`: Student t deviations with 4 degrees of
#' freedom and errors taken from a random bootstrap replicate).
#'
#' @param fit A [gcb()] fit.
#' @param nsim Number of simulated datasets (1000 in the thesis).
#' @param B Bootstrap replicates per dataset (199 in the thesis).
#' @param scale Multiplier of the group deviations (0 = null hypothesis).
#' @param generator `"model"` or `"t4-replicate"`.
#' @param errors Errors of the test generator (`"joint"` or `"independent"`).
#' @param level Nominal level.
#' @param seed Optional seed.
#' @param parallel Use `future.apply` over datasets.
#' @return A list with the rejection rates (`rates`), the 99% Monte Carlo
#'   interval around the nominal size and the per-dataset results.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' gcb_simulate_tests(fit, nsim = 3, B = 19, seed = 1)   # use nsim = 1000, B = 199
#' @export
gcb_simulate_tests <- function(fit, nsim = 1000, B = 199, scale = 0,
                                generator = c("model", "t4-replicate"),
                                errors = c("joint", "independent"), level = 0.95,
                                seed = NULL, parallel = FALSE) {
  generator <- match.arg(generator); errors <- match.arg(errors)
  if (!is.null(seed)) set.seed(seed)
  fit <- prepare_generator(fit)
  alpha <- 1 - level
  res <- run_reps(nsim, function(s) {
    b <- if (generator == "model")
      simulate_coefs(fit, if (scale == 0) "common" else "group", errors, scale = scale)
    else simulate_coefs(fit, if (scale == 0) "common" else "group", "replicate", "t4", scale = scale)
    core <- refit(fit, b)
    if (is.null(core)) return(NULL)
    fs <- fit; fs[names(core)] <- core; fs$data$beta <- b
    tt <- gcb_test(fs, B = B, errors = errors, keep = FALSE)
    c(trace = tt$global[["trace"]] < alpha, lambda1 = tt$global[["lambda1"]] < alpha,
      any_pair = any(tt$pairs$p_holm < alpha), mean_pair = mean(tt$pairs$p < alpha),
      n_pairs = sum(tt$pairs$p_holm < alpha),
      composition = if (!is.null(tt$composition)) tt$composition$holds else NA)
  }, parallel)
  res <- do.call(rbind, Filter(Negate(is.null), res))
  rates <- colMeans(res, na.rm = TRUE)
  ns <- nrow(res)
  mc <- alpha + c(-1, 1) * stats::qnorm(0.995) * sqrt(alpha * (1 - alpha) / ns)
  out <- list(rates = rates, mc_interval_99 = mc, nsim_valid = ns, scale = scale,
              generator = generator, B = B, results = res)
  class(out) <- "gcb_sim"
  out
}

#' @export
print.gcb_sim <- function(x, digits = 3, ...) {
  cat(if (x$scale == 0) "Size" else paste0("Power (scale = ", x$scale, ")"),
      " of the bootstrap tests: ", x$nsim_valid, " datasets, B = ", x$B, ", generator ", x$generator, "\n", sep = "")
  print(round(x$rates, digits))
  if (x$scale == 0) cat("99% Monte Carlo interval around the nominal size: [",
                        round(x$mc_interval_99[1], digits), ", ", round(x$mc_interval_99[2], digits), "]\n", sep = "")
  invisible(x)
}

#' Coverage of the confidence regions by simulation
#'
#' Generates datasets with the estimated group means, heterogeneity and
#' errors (section 4.6.4), recomputes the regions and records whether they
#' contain two targets: the projection of the true means on the estimated
#' axes (`"conditional"`) and the population marker aligned by Procrustes
#' (`"aligned"`).
#'
#' @param fit A [gcb()] fit with `dim = 2`.
#' @param nsim Number of datasets (500 in the thesis).
#' @param B_R4 Resamples of individuals for R4 in each dataset (199 in the thesis).
#' @param types Region types.
#' @param level Confidence level.
#' @param seed Optional seed.
#' @param parallel Use `future.apply`.
#' @return A list with two matrices of coverage (groups x region types),
#'   `conditional` and `aligned`, and the number of valid simulations.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' gcb_coverage(fit, nsim = 5, types = c("R1", "R3"), seed = 1)   # use nsim = 500
#' @export
gcb_coverage <- function(fit, nsim = 500, B_R4 = 199, types = c("R1", "R2", "R3", "R4"),
                          level = 0.95, seed = NULL, parallel = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  fit <- prepare_generator(fit)
  types <- match.arg(types, several.ok = TRUE)
  G <- nrow(fit$A); levs <- rownames(fit$A)
  mbar_true <- colSums(fit$mu * fit$n) / sum(fit$n)
  res <- run_reps(nsim, function(s) {
    b <- simulate_coefs(fit, "group")
    core <- refit(fit, b)
    if (is.null(core)) return(NULL)
    fs <- fit; fs[names(core)] <- core; fs$data$beta <- b
    rg <- gcb_regions(fs, types = types, level = level, B = B_R4)
    tc <- sweep(fit$mu, 2, mbar_true) %*% fs$V[, 1:2]
    ta <- procrustes_align(fit$A, fs$A)
    inside <- function(p, r) {
      if (!is.finite(r$q)) return(NA)
      d <- p - r$center
      as.numeric(t(d) %*% solve(r$S, d)) <= r$q
    }
    vapply(types, function(t) vapply(seq_len(G), function(g) {
      r <- rg$regions[[t]][[g]]; r$center <- fs$A[g, ]
      c(inside(tc[g, ], r), inside(ta[g, ], r))
    }, c(0, 0)), matrix(0, 2, G))
  }, parallel)
  res <- Filter(Negate(is.null), res)
  arr <- simplify2array(res)   # 2 x G x types x nsim
  cond <- apply(arr[1, , , , drop = FALSE], c(2, 3), mean, na.rm = TRUE)
  alig <- apply(arr[2, , , , drop = FALSE], c(2, 3), mean, na.rm = TRUE)
  cond <- matrix(cond, G, length(types), dimnames = list(levs, types))
  alig <- matrix(alig, G, length(types), dimnames = list(levs, types))
  list(conditional = cond, aligned = alig, nsim_valid = length(res))
}

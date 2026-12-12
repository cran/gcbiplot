#' Simulate coefficient vectors from a fitted two-level model
#'
#' Generator of the parametric bootstrap (Definition 3.6.1). Each individual
#' receives \eqn{\beta^*_i = \mu + u^*_i + e^*_i} in its identified components,
#' with \eqn{u^*_i \sim N(0, \hat T)} and errors that keep the joint
#' covariance of each group. Under the null hypothesis (`means = "common"`)
#' \eqn{\mu} is the common weighted mean \eqn{\mu_0} (generator G0); with
#' `means = "group"` it is the estimated mean of the group of the individual
#' (used for power, coverage and the reference of the influence diagnostic).
#'
#' @param fit A [gcb()] fit.
#' @param means `"common"` (G0, null hypothesis), `"group"` (estimated group
#'   means) or a `G x K` matrix of means.
#' @param errors `"joint"` (errors correlated within groups, default when
#'   available), `"independent"` (generator G0-ind) or `"replicate"` (errors
#'   taken from one randomly chosen bootstrap replicate of each group;
#'   non-normal, used to validate the size).
#' @param deviations `"normal"` or `"t4"` (Student t with 4 degrees of
#'   freedom scaled to covariance \eqn{\hat T}).
#' @details The random draws follow the order of the code of the thesis
#'   (deviations individual by individual, then the errors block by block in
#'   the order of the levels; the blocks are the groups unless `error_blocks`
#'   was given to [gcb_data()]), so that with the same seed the replicates are
#'   identical to those of the thesis.
#' @param scale Multiplies the deviations of the group means from the common
#'   mean (only with `means = "group"`); 0 gives the null hypothesis.
#' @return A matrix `N x K` with `NA` in the non-identified components.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' head(simulate_coefs(fit))
#' @export
simulate_coefs <- function(fit, means = c("common", "group"), errors = c("joint", "independent", "replicate"),
                           deviations = c("normal", "t4"), scale = 1) {
  x <- fit$data; K <- x$K; N <- x$N
  errors <- match.arg(errors); deviations <- match.arg(deviations)
  if (!has_joint(x) && errors != "independent") errors <- "independent"
  if (errors == "replicate" && is.null(x$D)) stop("errors = 'replicate' needs bootstrap replicates.")
  if (is.matrix(means)) M <- means[as.character(x$group), , drop = FALSE] else {
    means <- match.arg(means)
    M <- if (means == "common") matrix(fit$mu0, N, K, byrow = TRUE) else {
      mg <- sweep(fit$mu, 2, fit$mu0)
      sweep(scale * mg, 2, fit$mu0, "+")[as.character(x$group), , drop = FALSE]
    }
  }
  # deviations u* = L z with T + 1e-10 I = L L' (Cholesky); the normal draws are
  # taken individual by individual (a K x N matrix filled by columns), exactly as
  # the thesis code (rev_funciones.R::generar), so that a given seed gives the
  # same replicate
  Lt <- t(chol(fit$T + diag(1e-10, K)))
  Z <- if (deviations == "normal") matrix(stats::rnorm(N * K), K) else matrix(stats::rt(N * K, 4) / sqrt(2), K)
  U <- t(Lt %*% Z)
  # errors e*, block by block (the groups unless error blocks were given) in
  # the order of the levels
  E <- matrix(0, N, K)
  ok <- is.finite(x$beta)
  blk <- error_block(x)
  for (g in levels(blk)) {
    idx <- which(blk == g); if (!length(idx)) next
    if (errors == "independent") {
      for (i in idx) {
        k <- which(ok[i, ]); if (!length(k)) next
        S <- as.matrix(x$V[i, k, k, drop = FALSE][1, , ])
        ev <- eigen(S, symmetric = TRUE)
        E[i, k] <- ev$vectors %*% (sqrt(pmax(ev$values, 0)) * stats::rnorm(length(k)))
      }
    } else if (!is.null(x$D)) {
      D <- x$D[[g]]; R <- nrow(D)
      if (!any(ok[idx, ])) next
      e <- if (errors == "replicate") D[sample.int(R, 1), ] * sqrt(R / (R - 1)) else
        as.vector(crossprod(D, stats::rnorm(R))) / sqrt(R - 1)
      E[idx, ] <- matrix(e, length(idx), K, byrow = TRUE)
    } else {
      e <- as.vector(fit$cache$Omega_sqrt[[g]] %*% stats::rnorm(ncol(x$Omega[[g]])))
      E[idx, ] <- matrix(e, length(idx), K, byrow = TRUE)
    }
  }
  B <- M + U + E
  B[!ok] <- NA
  dimnames(B) <- dimnames(x$beta)
  B
}

sqrt_psd <- function(S) {
  S <- as.matrix(S)
  e <- eigen((S + t(S)) / 2, symmetric = TRUE)
  e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(S))
}

refit <- function(fit, beta, rows = seq_len(fit$data$N), fill_missing = TRUE) {
  tryCatch(fit_core(fit$data, beta, rows, fit$settings, fit$cache, fill_missing),
           error = function(e) NULL)
}

run_reps <- function(B, FUN, parallel = FALSE) {
  if (parallel && requireNamespace("future.apply", quietly = TRUE))
    future.apply::future_lapply(seq_len(B), FUN, future.seed = TRUE)
  else lapply(seq_len(B), FUN)
}

#' Hypothesis tests by null-hypothesis parametric bootstrap
#'
#' Tests the equality of the group means (trace and largest root of the
#' canonical analysis), every pair of groups (Mahalanobis distance
#' \eqn{D^2_{gh}} with the covariances of Definition 3.3.2, Holm correction)
#' and the composition of the first dimension (statistic \eqn{S}), with
#' reference distributions generated by [simulate_coefs()] under the null
#' hypothesis; the whole second stage is re-estimated in every replicate
#' (sections 3.6.2 to 3.6.5).
#'
#' @param fit A [gcb()] fit.
#' @param B Number of bootstrap replicates (the thesis uses 1999).
#' @param errors Errors of the generator: `"joint"` (G0) or `"independent"` (G0-ind).
#' @param S_min Minimum value of \eqn{S} required by the composition rule
#'   (0.5 in the thesis); `NA` to ignore it.
#' @param level Nominal level of the decisions.
#' @param seed Optional integer. Replicate `b` is generated after
#'   `set.seed(seed + b)` with the default generators of R (Mersenne-Twister,
#'   Inversion), as in the code of the thesis, so the result does not depend
#'   on `parallel` or on the order in which the replicates are computed. The
#'   kind of generator in use is restored on exit.
#' @param parallel Use `future.apply` (respecting the current `future::plan()`).
#' @param keep Keep the replicated statistics in the result.
#' @return An object of class `gcb_test`.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' gcb_test(fit, B = 99, seed = 1)
#' @export
gcb_test <- function(fit, B = 1999, errors = c("joint", "independent"), S_min = 0.5,
                     level = 0.95, seed = NULL, parallel = FALSE, keep = TRUE) {
  errors <- match.arg(errors)
  if (!is.null(seed)) {
    old <- RNGkind(); on.exit(RNGkind(old[1], old[2], old[3]), add = TRUE)
  }
  fit <- prepare_generator(fit)
  reps <- run_reps(B, function(b) {
    if (!is.null(seed)) set.seed(seed + b, kind = "Mersenne-Twister", normal.kind = "Inversion",
                                 sample.kind = "Rejection")
    f <- refit(fit, simulate_coefs(fit, "common", errors))
    if (is.null(f)) NULL else list(stats = f$stats, D2 = f$D2)
  }, parallel)
  ok <- !vapply(reps, is.null, TRUE)
  reps <- reps[ok]; Bv <- length(reps)
  S_star <- do.call(rbind, lapply(reps, `[[`, "stats"))
  D_star <- do.call(rbind, lapply(reps, `[[`, "D2"))
  glob <- c(trace = boot_pvalue(fit$stats["trace"], S_star[, "trace"]),
            lambda1 = boot_pvalue(fit$stats["lambda1"], S_star[, "lambda1"]))
  p_pair <- vapply(seq_along(fit$D2), function(j) boot_pvalue(fit$D2[j], D_star[, j]), 0)
  ci <- t(vapply(seq_along(fit$D2), function(j) {
    r <- D_star[, j]; n <- sum(is.finite(r)); cn <- sum(r >= fit$D2[j], na.rm = TRUE)
    (1 + stats::binom.test(cn, n, conf.level = 0.95)$conf.int * n) / (1 + n)
  }, c(0, 0)))
  dfk <- vapply(seq_along(fit$D2), function(j) sum(is.finite(diag(fit$mu_cov[1, , ]))), 0)
  pairs <- data.frame(pair = names(fit$D2), D2 = unname(fit$D2), p = p_pair,
                      p_mc_low = ci[, 1], p_mc_high = ci[, 2],
                      p_holm = stats::p.adjust(p_pair, "holm"),
                      p_chisq = stats::pchisq(fit$D2, dfk, lower.tail = FALSE))
  pairs$different <- pairs$p_holm < 1 - level
  comp <- NULL
  if ("S" %in% names(fit$stats)) {
    qS <- stats::quantile(S_star[, "S"], level, names = FALSE, na.rm = TRUE)
    comp <- list(S = unname(fit$stats["S"]), S_plane = unname(fit$stats["S_plane"]),
                 q_S = qS, p_S = boot_pvalue(fit$stats["S"], S_star[, "S"]),
                 holds = unname(fit$stats["S"] > qS && (is.na(S_min) || fit$stats["S"] >= S_min)))
  }
  out <- list(global = glob, pairs = pairs, composition = comp, B = B, B_valid = Bv,
              failed = B - Bv, errors = errors, level = level, observed = fit$stats, seed = seed,
              reference = if (keep) list(stats = S_star, D2 = D_star) else NULL)
  class(out) <- "gcb_test"
  out
}

#' Bootstrap p-value
#'
#' \eqn{(1 + \#\{r : t^*_r \ge t\}) / (1 + R)}, where \eqn{R} is the number of
#' finite reference values (section 3.6.2).
#' @param obs Observed statistic.
#' @param ref Reference values (non-finite values are ignored).
#' @return The p-value.
#' @examples
#' boot_pvalue(2, c(0.5, 1.2, 2.5, NA))
#' @export
boot_pvalue <- function(obs, ref) {
  (1 + sum(ref >= obs, na.rm = TRUE)) / (1 + sum(is.finite(ref)))
}

prepare_generator <- function(fit) {
  x <- fit$data
  if (is.null(x$D) && !is.null(x$Omega) && is.null(fit$cache$Omega_sqrt))
    fit$cache$Omega_sqrt <- lapply(x$Omega, sqrt_psd)
  fit
}

#' @export
print.gcb_test <- function(x, digits = 4, ...) {
  cat("Null-hypothesis parametric bootstrap (generator ", if (x$errors == "joint") "G0" else "G0-ind",
      "), ", x$B_valid, " valid replicates", if (x$failed) paste0(" (", x$failed, " failed)") else "", "\n\n", sep = "")
  cat("Equality of group means\n")
  print(data.frame(statistic = c("trace", "largest root"),
                   observed = round(x$observed[c("trace", "lambda1")], digits),
                   p = round(x$global, digits)), row.names = FALSE)
  cat("\nPairwise comparisons (Holm)\n")
  pp <- x$pairs; num <- vapply(pp, is.numeric, TRUE); pp[num] <- lapply(pp[num], round, digits)
  print(pp, row.names = FALSE)
  cat("\n", sum(x$pairs$different), " of ", nrow(x$pairs), " pairs differ\n", sep = "")
  if (!is.null(x$composition)) {
    cc <- x$composition
    cat("\nComposition of the first dimension: S = ", round(cc$S, digits), " (95th percentile under H0 ",
        round(cc$q_S, digits), ", p = ", round(cc$p_S, digits), "); S_plane = ", round(cc$S_plane, digits),
        "; rule holds: ", cc$holds, "\n", sep = "")
  }
  invisible(x)
}

#' Orthogonal Procrustes alignment
#' @param X Configuration to rotate.
#' @param Y Target configuration.
#' @return `X` rotated to best match `Y` (no translation or scaling).
#' @examples
#' X <- matrix(c(1, 0, 0, 1, -1, 0), 3, byrow = TRUE)
#' R <- matrix(c(0, -1, 1, 0), 2)
#' procrustes_align(X %*% R, X)
#' @export
procrustes_align <- function(X, Y) {
  s <- svd(crossprod(X, Y))
  X %*% (s$u %*% t(s$v))
}

#' Influence of each individual (jackknife)
#'
#' Repeats the second stage leaving out each individual, aligns the group
#' markers with the complete solution by Procrustes and measures the change
#' \eqn{\rho_{(i)}} (section 3.6.6). The reference distribution of
#' \eqn{\rho_{max}} is obtained from datasets generated with the estimated
#' means, heterogeneity and errors, in each of which the jackknife is repeated.
#'
#' @param fit A [gcb()] fit.
#' @param B_ref Number of reference datasets (0 to skip; 200 in the thesis).
#' @param level Percentile of the reference used in the decision.
#' @param seed Optional seed.
#' @param parallel Use `future.apply`.
#' @return An object of class `gcb_influence`.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' gcb_influence(fit, B_ref = 5, seed = 1)   # use B_ref = 200
#' @export
gcb_influence <- function(fit, B_ref = 200, level = 0.95, seed = NULL, parallel = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  fit <- prepare_generator(fit)
  rho <- jack_rho(fit, fit$data$beta)
  ref <- NULL
  if (B_ref > 0) {
    ref <- unlist(run_reps(B_ref, function(b) {
      bs <- simulate_coefs(fit, "group")
      f0 <- refit(fit, bs)
      if (is.null(f0)) return(NA)
      fit2 <- fit; fit2[names(f0)] <- f0
      max(jack_rho(fit2, bs), na.rm = TRUE)
    }, parallel))
  }
  rmax <- max(rho, na.rm = TRUE)
  out <- list(rho = data.frame(id = fit$data$id, group = fit$data$group, rho = rho)[order(-rho), ],
              rho_max = rmax, reference = ref,
              q = if (!is.null(ref)) stats::quantile(ref, level, na.rm = TRUE, names = FALSE) else NA,
              p = if (!is.null(ref)) (1 + sum(ref >= rmax, na.rm = TRUE)) / (1 + sum(is.finite(ref))) else NA)
  out$excessive <- isTRUE(out$rho_max > out$q)
  class(out) <- "gcb_influence"
  out
}

jack_rho <- function(fit, beta) {
  N <- nrow(beta); A <- fit$A
  vapply(seq_len(N), function(i) {
    f <- refit(fit, beta[-i, , drop = FALSE], rows = seq_len(N)[-i])
    if (is.null(f) || any(f$n == 0)) return(NA_real_)
    sqrt(sum((f$A - procrustes_align(A, f$A))^2)) / sqrt(sum(A^2))
  }, 0)
}

#' @export
print.gcb_influence <- function(x, digits = 3, ...) {
  cat("Jackknife influence: rho_max = ", round(x$rho_max, digits), sep = "")
  if (is.finite(x$q)) cat(" (reference percentile ", round(x$q, digits), ", p = ", round(x$p, digits),
                          "); excessive influence: ", x$excessive, sep = "")
  cat("\n\nMost influential individuals:\n")
  print(utils::head(x$rho, 8), row.names = FALSE, digits = digits)
  invisible(x)
}

#' Permutation test of the equality of group means
#'
#' Permutes the group labels among the individuals and re-estimates the whole
#' second stage in each permutation (section 3.6.1). The permutation is exact
#' only if the estimated vectors are exchangeable; when the distribution of the
#' measurement error differs between groups it is not, and the test can be
#' liberal. It is provided as a comparator of [gcb_test()].
#'
#' @param fit A [gcb()] fit.
#' @param B Number of permutations.
#' @param seed Optional seed.
#' @return A named vector of p-values for the trace and the largest root.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' gcb_permutation_test(fit, B = 49, seed = 1)
#' @export
gcb_permutation_test <- function(fit, B = 999, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  x <- fit$data
  set <- fit$settings
  set$T_errors <- "independent"; set$mean_errors <- "independent"
  xp <- x; xp$D <- NULL; xp$Omega <- NULL
  cache <- list(pos = fit$cache$pos, Omega = NULL)
  ref <- t(vapply(seq_len(B), function(b) {
    xp$group <- factor(sample(as.character(x$group)), levels = levels(x$group))
    f <- tryCatch(fit_core(xp, x$beta, seq_len(x$N), set, cache), error = function(e) NULL)
    if (is.null(f)) c(NA_real_, NA_real_) else c(f$stats[["trace"]], f$stats[["lambda1"]])
  }, c(0, 0)))
  ref <- ref[stats::complete.cases(ref), , drop = FALSE]
  obs <- c(fit$stats[["trace"]], fit$stats[["lambda1"]])
  c(trace = (1 + sum(ref[, 1] >= obs[1] - 1e-12)) / (1 + nrow(ref)),
    lambda1 = (1 + sum(ref[, 2] >= obs[2] - 1e-12)) / (1 + nrow(ref)))
}

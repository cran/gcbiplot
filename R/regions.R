#' Confidence regions for the group markers
#'
#' Four regions for the marker of each group in the plane of the first two
#' canonical dimensions (section 3.5):
#' \describe{
#'   \item{R1}{circle of radius \eqn{\sqrt{\chi^2_{2;level}/n_g}}: common covariance and fixed axes.}
#'   \item{R2}{ellipse with the variability of the axes (Krzanowski, 1989), with
#'     \eqn{\theta_l = 1 + \lambda_l} as in Amaro et al. (2008).}
#'   \item{R3}{Hotelling type region with the covariance of the group mean of
#'     Definition 3.3.2 (heterogeneity and measurement error), quantile
#'     \eqn{2(n_g-1)/(n_g-2) F_{2, n_g-2}}.}
#'   \item{R4}{ellipse from the covariance of the markers obtained by
#'     resampling individuals within groups, aligned by Procrustes.}
#' }
#' The regions describe the uncertainty of each marker; the decisions about
#' the equality of groups are taken with [gcb_test()].
#'
#' @param fit A [gcb()] fit with `dim = 2`.
#' @param types Regions to compute.
#' @param level Confidence level.
#' @param B Bootstrap resamples of individuals for R4 (999 in the thesis).
#' @param npoints Vertices of each polygon.
#' @param seed Optional seed.
#' @return An object of class `gcb_regions`: a list with, for each region
#'   type, the 2 x 2 covariance (`S`), the quantile (`q`), the polygon and the
#'   area of every group.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' rg <- gcb_regions(fit, types = c("R1", "R2", "R3"))
#' rg
#' @export
gcb_regions <- function(fit, types = c("R1", "R2", "R3", "R4"), level = 0.95, B = 999,
                         npoints = 100, seed = NULL) {
  if (ncol(fit$A) != 2) stop("Regions are defined for the plane (dim = 2).")
  types <- match.arg(types, several.ok = TRUE)
  if (!is.null(seed)) set.seed(seed)
  G <- nrow(fit$A); K <- ncol(fit$W); N <- sum(fit$n); levs <- rownames(fit$A)
  q2 <- stats::qchisq(level, 2)
  out <- list()
  if ("R1" %in% types) out$R1 <- lapply(seq_len(G), function(g)
    list(S = diag(1 / fit$n[g], 2), q = q2))
  if ("R2" %in% types) {
    kk <- G - 1; s <- min(kk, K); gam <- kk / (N - G); th <- 1 + fit$lambda[seq_len(s)]
    xi <- fit$Afull[, seq_len(s), drop = FALSE]
    out$R2 <- lapply(seq_len(G), function(g) {
      v <- vapply(1:2, function(l) {
        ex <- sum(vapply(setdiff(seq_len(s), l), function(j)
          th[l] * (th[j] + gam * th[l]) / (gam * (th[j] - th[l])^2) * xi[g, j]^2, 0))
        1 / fit$n[g] + (0.5 * xi[g, l]^2 + ex) / (N - G)
      }, 0)
      cc <- -th[1] * th[2] * (1 + gam) / ((N - G) * gam * (th[1] - th[2])^2) * xi[g, 1] * xi[g, 2]
      list(S = matrix(c(v[1], cc, cc, v[2]), 2), q = q2)
    })
  }
  if ("R3" %in% types) out$R3 <- lapply(seq_len(G), function(g) {
    V2 <- fit$V[, 1:2]
    n <- fit$n[g]
    list(S = t(V2) %*% fit$mu_cov[g, , ] %*% V2,
         q = if (n > 2) 2 * (n - 1) / (n - 2) * stats::qf(level, 2, n - 2) else NA)
  })
  if ("R4" %in% types) {
    x <- fit$data
    reps <- lapply(seq_len(B), function(b) {
      idx <- unlist(lapply(levels(x$group), function(g) {
        i <- which(x$group == g); i[sample.int(length(i), length(i), TRUE)]
      }))
      f <- refit(fit, x$beta[idx, , drop = FALSE], rows = idx)
      if (is.null(f)) NULL else procrustes_align(f$A, fit$A)
    })
    reps <- Filter(Negate(is.null), reps)
    out$R4 <- lapply(seq_len(G), function(g)
      list(S = stats::cov(t(vapply(reps, function(a) a[g, ], c(0, 0)))), q = q2))
    attr(out$R4, "B_valid") <- length(reps)
  }
  for (t in names(out)) {
    out[[t]] <- lapply(seq_len(G), function(g) {
      r <- out[[t]][[g]]
      r$polygon <- if (is.finite(r$q)) ellipse_polygon(fit$A[g, ], r$S, r$q, npoints) else NULL
      r$area <- if (is.null(r$polygon)) NA else polygon_area(r$polygon)
      r
    })
    names(out[[t]]) <- levs
  }
  structure(list(regions = out, level = level, A = fit$A), class = "gcb_regions")
}

ellipse_polygon <- function(center, S, q, n = 100) {
  th <- seq(0, 2 * pi, length.out = n)
  e <- eigen(S, symmetric = TRUE)
  P <- cbind(cos(th), sin(th)) %*% t(e$vectors %*% diag(sqrt(pmax(e$values, 0) * q)))
  sweep(P, 2, center, "+")
}

polygon_area <- function(P) {
  x <- P[, 1]; y <- P[, 2]
  abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y)) / 2
}

#' @export
print.gcb_regions <- function(x, digits = 4, ...) {
  cat("Confidence regions (level ", x$level, ") for the group markers\nAreas:\n", sep = "")
  ar <- vapply(x$regions, function(r) vapply(r, `[[`, 0, "area"), numeric(nrow(x$A)))
  print(round(ar, digits))
  invisible(x)
}

#' Choose one region per group by simulated coverage
#'
#' Rule of section 3.5.5: the region whose simulated coverage is closest to
#' the nominal level without falling below `min_cov`; if none reaches it, the
#' region with the largest area.
#' @param regions A [gcb_regions()] object.
#' @param coverage Matrix of simulated coverages (groups in rows, region types
#'   in columns), for example from [gcb_coverage()].
#' @param min_cov Minimum acceptable coverage.
#' @return A named character vector with the chosen region of each group.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' rg <- gcb_regions(fit, types = c("R1", "R3"))
#' cv <- gcb_coverage(fit, nsim = 5, types = c("R1", "R3"), seed = 1)
#' choose_region(rg, cv$aligned)
#' @export
choose_region <- function(regions, coverage, min_cov = 0.90) {
  ar <- vapply(regions$regions, function(r) vapply(r, `[[`, 0, "area"), numeric(nrow(regions$A)))
  vapply(rownames(regions$A), function(g) {
    ok <- which(coverage[g, ] >= min_cov)
    if (length(ok)) colnames(coverage)[ok][which.min(abs(coverage[g, ok] - regions$level))]
    else colnames(ar)[which.max(ar[g, ])]
  }, "")
}

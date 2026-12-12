#' Canonical biplot of estimates measured with error
#'
#' Second stage of the procedure (chapter 3 of the thesis). Estimates the
#' heterogeneity matrix \eqn{T} by moments (Definition 3.3.1) and projects it
#' onto the positive semidefinite cone, computes the precision-weighted group
#' means and their covariance (Definition 3.3.2), the within metric
#' \eqn{W = T + \bar V}, the between matrix \eqn{H} and the canonical
#' solution \eqn{H v = \lambda W v} with \eqn{v' W v = 1}, and returns the group,
#' component and individual markers with their qualities of representation.
#'
#' @param x An [gcb_data()] object.
#' @param dim Number of dimensions of the biplot (default 2).
#' @param T_errors How the measurement-error term of the moment estimator of
#'   \eqn{T} treats the errors: `"independent"` (the form used in the main
#'   analysis of the thesis) or `"joint"` (uses \eqn{\Omega_g}, general form of
#'   Definition 3.3.1).
#' @param mean_errors Errors used in the covariance of the group means:
#'   `"joint"` (default when the joint covariance is available) or
#'   `"independent"`.
#' @param eps Threshold of the eigenvalue truncation of \eqn{T} (default 1e-6).
#' @param metric Average error in the metric: `"mean"` (default), `"median"`
#'   or `"group"` (mean of the per-group averages, equal weight to groups).
#' @param weights Weights of the groups in \eqn{H}: `"n"` (number of
#'   individuals, default) or `"equal"`.
#' @param S_vars Components whose share of the first canonical dimension
#'   defines the statistic \eqn{S} (names or positions). Optional.
#' @param T_fixed Optional heterogeneity matrix to use instead of estimating it
#'   (for example the REML estimate).
#'
#' @return An object of class `gcb` with elements `T`, `T_raw` (before the
#'   projection), `T_eigen_raw`, `mu`, `mu_cov`, `mu0`, `n`, `W`, `H`, `lambda`,
#'   `V` (canonical directions), `A` (group markers), `Afull`, `C` (component
#'   markers), `cos2` (squared structure correlations), `quality`, `ind`
#'   (coordinates of the individuals with every component identified),
#'   `stats` (trace, largest root, \eqn{\Pi_2}, \eqn{S}, \eqn{S_{plane}}) and
#'   `D2` (pairwise Mahalanobis distances).
#' @references Freire-Cadme, C. (2026). Biplot canónico y modelo gravitacional
#'   de comercio: regímenes comerciales y exportadores medidos con error
#'   (Tesis doctoral). Amaro, I. R., Vicente-Villardón, J. L. y
#'   Galindo-Villardón, M. P. (2004). Interciencia, 29(1), 26-32.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' fit
#' plot(fit)
#' @export
gcb <- function(x, dim = 2, T_errors = c("independent", "joint"),
                 mean_errors = c("joint", "independent"), eps = 1e-6,
                 metric = c("mean", "median", "group"), weights = c("n", "equal"),
                 S_vars = NULL, T_fixed = NULL) {
  stopifnot(inherits(x, "gcb_data"))
  set <- list(dim = dim, T_errors = match.arg(T_errors), mean_errors = match.arg(mean_errors),
              eps = eps, metric = match.arg(metric), weights = match.arg(weights),
              S_vars = S_vars, T_fixed = T_fixed)
  if (!has_joint(x)) { set$T_errors <- "independent"; set$mean_errors <- "independent" }
  if (!is.null(S_vars)) {
    set$S_idx <- if (is.character(S_vars)) match(S_vars, colnames(x$beta)) else S_vars
    if (anyNA(set$S_idx)) stop("Unknown components in `S_vars`.")
  }
  cache <- make_cache(x)
  fit <- fit_core(x, x$beta, seq_len(x$N), set, cache)
  fit$call <- match.call()
  fit$settings <- set
  fit$data <- x
  fit$cache <- cache
  class(fit) <- "gcb"
  fit
}

# cache: joint covariance per group and position of each individual in its group
make_cache <- function(x) {
  pos <- integer(x$N)
  for (g in levels(x$group)) { idx <- which(x$group == g); pos[idx] <- seq_along(idx) }
  Om <- if (has_joint(x)) lapply(stats::setNames(nm = levels(x$group)), function(g) group_Omega(x, g)) else NULL
  out <- list(pos = pos, Omega = Om)
  if (!is.null(x$block) && has_joint(x)) {
    # errors correlated across groups: joint covariance of each block and
    # position of each individual in its block
    bpos <- integer(x$N)
    for (b in levels(x$block)) { idx <- which(x$block == b); bpos[idx] <- seq_along(idx) }
    out$bpos <- bpos
    out$OmB <- lapply(stats::setNames(nm = levels(x$block)), function(b) block_Omega(x, b))
  }
  out
}

# Covariance between the errors of rows `r1` and rows `r2` (same block)
omega_cross <- function(x, cache, r1, r2) {
  b <- as.character(x$block[r1[1]]); K <- x$K
  c1 <- as.vector(t(outer((cache$bpos[r1] - 1) * K, seq_len(K), "+")))
  c2 <- as.vector(t(outer((cache$bpos[r2] - 1) * K, seq_len(K), "+")))
  cache$OmB[[b]][c1, c2, drop = FALSE]
}

# Joint covariance of the errors of a set of rows `rows` (indices into x) of the same group,
# individual-major ordering. Repeated rows give perfectly correlated duplicates.
omega_rows <- function(x, cache, rows) {
  g <- as.character(x$group[rows[1]])
  K <- x$K
  cols <- as.vector(t(outer((cache$pos[rows] - 1) * K, seq_len(K), "+")))
  cache$Omega[[g]][cols, cols, drop = FALSE]
}

# Core of the second stage. `rows` maps the rows of `beta` to individuals of `x`
# (it can contain repeats: bootstrap of individuals). Returns a plain list.
fit_core <- function(x, beta, rows, set, cache, fill_missing = TRUE) {
  K <- x$K
  grp <- x$group[rows]
  levs <- levels(x$group)
  Va <- x$V[rows, , , drop = FALSE]
  ok <- is.finite(beta)
  joint_T <- set$T_errors == "joint"
  joint_m <- set$mean_errors == "joint"
  Om <- NULL
  if (joint_T || joint_m) {
    Om <- lapply(stats::setNames(nm = levs), function(g) {
      r <- which(grp == g)
      if (length(r)) omega_rows(x, cache, rows[r]) else NULL
    })
  }
  # ---- heterogeneity (Definition 3.3.1) ----
  if (is.null(set$T_fixed)) {
    Traw <- matrix(0, K, K)
    for (k in seq_len(K)) for (l in k:K) {
      S <- 0; E <- 0; den <- 0
      for (g in levs) {
        r <- which(grp == g & ok[, k] & ok[, l]); m <- length(r)
        if (m < 2) next
        dk <- beta[r, k] - mean(beta[r, k]); dl <- beta[r, l] - mean(beta[r, l])
        S <- S + sum(dk * dl)
        if (joint_T) {
          rg <- which(grp == g)
          j <- match(r, rg)
          Okl <- Om[[g]][(j - 1) * K + k, (j - 1) * K + l, drop = FALSE]
          Okl[!is.finite(Okl)] <- 0
          E <- E + sum(diag(Okl)) - sum(Okl) / m
        } else {
          E <- E + (1 - 1 / m) * sum(Va[r, k, l])
        }
        den <- den + m - 1
      }
      Traw[k, l] <- Traw[l, k] <- if (den > 0) (S - E) / den else 0
    }
    e <- eigen(Traw, symmetric = TRUE)
    T <- e$vectors %*% diag(pmax(e$values, set$eps), K) %*% t(e$vectors)
    T_eig <- e$values
  } else {
    T <- Traw <- set$T_fixed; T_eig <- eigen(T, symmetric = TRUE, only.values = TRUE)$values
  }
  dimnames(T) <- dimnames(Traw) <- list(colnames(beta), colnames(beta))
  # ---- weights and means (Definition 3.3.2) ----
  w <- matrix(0, length(rows), K)
  for (k in seq_len(K)) w[ok[, k], k] <- 1 / (T[k, k] + Va[ok[, k], k, k])
  bz <- beta; bz[!ok] <- 0
  mu0 <- colSums(w * bz) / colSums(w)
  G <- length(levs)
  mu <- matrix(NA_real_, G, K, dimnames = list(levs, colnames(beta)))
  cv <- array(0, c(G, K, K), dimnames = list(levs, colnames(beta), colnames(beta)))
  n <- as.vector(table(factor(grp, levels = levs)))
  for (gi in seq_len(G)) {
    g <- levs[gi]; r <- which(grp == g)
    if (!length(r)) next
    wg <- w[r, , drop = FALSE]; sw <- colSums(wg)
    mu[gi, ] <- ifelse(sw > 0, colSums(wg * bz[r, , drop = FALSE]) / sw, NA)
    for (k in seq_len(K)) for (l in k:K) {
      if (sw[k] == 0 || sw[l] == 0) { cv[gi, k, l] <- cv[gi, l, k] <- NA; next }
      num <- T[k, l] * sum(wg[, k] * wg[, l])
      if (joint_m) {
        Okl <- Om[[g]][(seq_along(r) - 1) * K + k, (seq_along(r) - 1) * K + l, drop = FALSE]
        Okl[!is.finite(Okl)] <- 0
        num <- num + as.numeric(t(wg[, k]) %*% Okl %*% wg[, l])
      } else {
        vv <- Va[r, k, l]; vv[!is.finite(vv)] <- 0
        num <- num + sum(wg[, k] * wg[, l] * vv)
      }
      cv[gi, k, l] <- cv[gi, l, k] <- num / (sw[k] * sw[l])
    }
  }
  # covariance between the means of two groups of the same error block
  cx <- NULL
  if (joint_m && !is.null(cache$OmB)) {
    cx <- array(0, c(G, G, K, K), dimnames = list(levs, levs, colnames(beta), colnames(beta)))
    blk_g <- vapply(levs, function(g) { b <- x$block[rows][grp == g]; if (length(b)) as.character(b[1]) else NA_character_ }, "")
    for (gi in seq_len(G - 1)) for (hi in (gi + 1):G) {
      if (is.na(blk_g[gi]) || is.na(blk_g[hi]) || blk_g[gi] != blk_g[hi]) next
      rg <- which(grp == levs[gi]); rh <- which(grp == levs[hi])
      Ogh <- omega_cross(x, cache, rows[rg], rows[rh]); Ogh[!is.finite(Ogh)] <- 0
      wg <- w[rg, , drop = FALSE]; wh <- w[rh, , drop = FALSE]
      sg <- colSums(wg); sh <- colSums(wh)
      for (k in seq_len(K)) for (l in seq_len(K)) {
        if (sg[k] == 0 || sh[l] == 0) { cx[gi, hi, k, l] <- NA; next }
        cx[gi, hi, k, l] <- as.numeric(t(wg[, k]) %*% Ogh[(seq_along(rg) - 1) * K + k, (seq_along(rh) - 1) * K + l, drop = FALSE] %*%
                                         wh[, l]) / (sg[k] * sh[l])
      }
      cx[hi, gi, , ] <- t(cx[gi, hi, , ])
    }
  }
  missing_comp <- is.na(mu)
  if (fill_missing && any(missing_comp)) {
    # a component without individuals in a group takes the common mean (section 3.6.6)
    for (gi in which(rowSums(missing_comp) > 0)) {
      mk <- which(missing_comp[gi, ])
      mu[gi, mk] <- mu0[mk]
      for (k in mk) { cv[gi, k, ] <- 0; cv[gi, , k] <- 0; cv[gi, k, k] <- T[k, k] }
    }
  }
  # ---- metric ----
  Vbar <- matrix(0, K, K)
  for (k in seq_len(K)) for (l in seq_len(K)) {
    r <- which(ok[, k] & ok[, l])
    v <- Va[r, k, l]
    Vbar[k, l] <- switch(set$metric,
      mean = mean(v),
      median = stats::median(v),
      group = mean(vapply(levs, function(g) { s <- v[grp[r] == g]; if (length(s)) mean(s) else NA }, 0), na.rm = TRUE))
  }
  Vbar <- (Vbar + t(Vbar)) / 2
  W <- T + Vbar
  # ---- between matrix and canonical solution ----
  nw <- if (set$weights == "n") n else rep(sum(n) / G, G)
  keep <- n > 0
  mbar <- colSums(mu[keep, , drop = FALSE] * nw[keep]) / sum(nw[keep])
  Dm <- sweep(mu, 2, mbar)
  Dm[!keep, ] <- 0
  H <- crossprod(Dm * sqrt(nw)) / (sum(keep) - 1)
  L <- t(chol(W)); Li <- solve(L)
  e <- eigen(Li %*% H %*% t(Li), symmetric = TRUE)
  Vc <- t(Li) %*% e$vectors
  # sign of the first `dim` axes: largest absolute loading positive (as in the thesis)
  s <- apply(Vc, 2, function(v) sign(v[which.max(abs(v))])); s[s == 0] <- 1
  s[-seq_len(min(set$dim, K))] <- 1
  Vc <- sweep(Vc, 2, s, "*")
  dimnames(Vc) <- list(colnames(beta), paste0("Dim", seq_len(K)))
  lambda <- pmax(e$values, 0)
  d <- set$dim
  Afull <- Dm %*% Vc
  A <- Afull[, seq_len(d), drop = FALSE]
  WV <- W %*% Vc
  C <- WV[, seq_len(d), drop = FALSE]
  cos2 <- sweep(WV^2, 1, diag(W), "/")
  quality <- rowSums(A^2) / rowSums(Afull^2)
  comp <- which(rowSums(ok) == K)
  ind <- sweep(beta[comp, , drop = FALSE], 2, mbar) %*% Vc[, seq_len(d), drop = FALSE]
  # ---- statistics ----
  st <- c(trace = sum(lambda), lambda1 = lambda[1], Pi2 = sum(lambda[1:min(2, K)]) / sum(lambda))
  if (!is.null(set$S_idx)) {
    p <- cos2[, 1] / sum(cos2[, 1])
    c2 <- cos2[, seq_len(min(2, K)), drop = FALSE]
    st <- c(st, S = sum(p[set$S_idx]), S_plane = sum(c2[set$S_idx, ]) / sum(c2))
  }
  D2 <- pairwise_D2(mu, cv, cx)
  list(T = T, T_raw = Traw, T_eigen_raw = T_eig, mu = mu, mu_cov = cv, mu_cross = cx, mu0 = mu0,
       missing_components = missing_comp, n = n, W = W, Vbar = Vbar, H = H,
       mbar = mbar, lambda = lambda, V = Vc, A = A, Afull = Afull, C = C,
       cos2 = cos2, quality = quality, ind = ind, stats = st, D2 = D2,
       weights_means = w)
}

pairwise_D2 <- function(mu, cv, cx = NULL) {
  G <- nrow(mu); levs <- rownames(mu)
  pr <- utils::combn(G, 2)
  out <- apply(pr, 2, function(p) {
    d <- mu[p[1], ] - mu[p[2], ]
    S <- cv[p[1], , ] + cv[p[2], , ]
    if (!is.null(cx)) { C <- cx[p[1], p[2], , ]; C[!is.finite(C)] <- 0; S <- S - C - t(C) }
    ok <- is.finite(d) & is.finite(diag(S))
    as.numeric(t(d[ok]) %*% solve(S[ok, ok, drop = FALSE], d[ok]))
  })
  names(out) <- paste(levs[pr[1, ]], levs[pr[2, ]], sep = "-")
  out
}

#' @export
print.gcb <- function(x, digits = 3, ...) {
  cat("Canonical biplot of estimates measured with error\n")
  cat(sum(x$n), " individuals, ", length(x$n), " groups, ", ncol(x$W), " components\n\n", sep = "")
  lam <- x$lambda[seq_len(min(length(x$n) - 1, ncol(x$W)))]
  cat("Eigenvalues:\n")
  print(round(rbind(lambda = lam, cumulative = cumsum(lam) / sum(lam)), digits))
  cat("\nStatistics:\n"); print(round(x$stats, digits))
  cat("\nGroup markers:\n"); print(round(cbind(x$A, quality = x$quality), digits))
  cat("\nComponent markers:\n"); print(round(x$C, digits))
  invisible(x)
}

#' Summary of a `gcb` fit
#' @param object A `gcb` object.
#' @param ... Not used.
#' @return An object of class `summary.gcb`: a list with the canonical
#'   eigenvalues and their cumulative inertia, the heterogeneity by component,
#'   the condition number of the metric, the group means and their standard
#'   errors, the structure (squared cosines), the pairwise distances and the
#'   statistics of the fit.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' summary(fit)
#' @export
summary.gcb <- function(object, ...) {
  out <- list(
    eigen = data.frame(dim = seq_along(object$lambda), lambda = object$lambda,
                       inertia = cumsum(object$lambda) / sum(object$lambda)),
    heterogeneity = data.frame(component = colnames(object$T), T = diag(object$T),
                               T_raw = diag(object$T_raw), Vbar = diag(object$Vbar)),
    T_eigen_raw = object$T_eigen_raw,
    condition_W = kappa(object$W, exact = TRUE),
    means = object$mu,
    se_means = sqrt(t(apply(object$mu_cov, 1, diag))),
    structure = object$cos2[, seq_len(ncol(object$A)), drop = FALSE],
    D2 = object$D2, stats = object$stats)
  class(out) <- "summary.gcb"
  out
}

#' @export
print.summary.gcb <- function(x, digits = 3, ...) {
  cat("Eigenvalues and cumulative inertia\n"); print(x$eigen, digits = digits, row.names = FALSE)
  cat("\nHeterogeneity (diagonal)\n"); print(x$heterogeneity, digits = digits, row.names = FALSE)
  cat("\nEigenvalues of T before projection: ", paste(round(x$T_eigen_raw, digits), collapse = ", "), "\n", sep = "")
  cat("Condition number of W: ", round(x$condition_W, 1), "\n", sep = "")
  cat("\nGroup means\n"); print(round(x$means, digits))
  cat("\nStandard errors of the group means\n"); print(round(x$se_means, digits))
  cat("\nSquared structure correlations\n"); print(round(x$structure, digits))
  cat("\nPairwise Mahalanobis distances D2\n"); print(round(x$D2, digits))
  invisible(x)
}

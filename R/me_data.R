#' Grouped estimates measured with error
#'
#' Builds the input object of the second stage: one estimated coefficient
#' vector per individual (rows), the covariance of its estimation error and
#' the group of each individual. Components that are not identified for an
#' individual are coded as `NA` and are excluded from every computation that
#' involves them (decision D3 of the thesis).
#'
#' @param beta Numeric matrix `N x K` of estimated coefficients (individuals
#'   in rows, components in columns). `NA` marks a component that is not
#'   identified for that individual.
#' @param V Measurement-error covariances. Either an array `N x K x K`, or a
#'   list of `N` matrices `K x K`. Elements involving non-identified components
#'   are ignored. May be `NULL` when `replicates` is given; it is then derived
#'   from the joint covariance.
#' @param group Factor (or vector coercible to factor) of length `N` with the
#'   group of each individual.
#' @param replicates Optional named list, one element per group, with the
#'   replicate coefficients of the individuals of that group, as returned by
#'   [pairs_bootstrap()]: an array `R x n_g x K` (replicate, individual,
#'   component). It is used to build the joint error covariance of the group,
#'   \eqn{\Omega_g}, and to generate correlated errors in the parametric
#'   bootstrap without forming \eqn{\Omega_g}.
#' @param Omega Optional named list of joint error covariance matrices, one per
#'   group, of dimension `(n_g K) x (n_g K)` ordered component-major within
#'   individual (individual 1 components 1..K, individual 2 components 1..K,
#'   ...). Ignored when `replicates` is given.
#' @param id Optional character vector of individual labels.
#' @param error_blocks Optional factor of length `N` that defines the blocks
#'   of individuals whose errors are correlated, when they are not the groups:
#'   for example a single block when the first stage is estimated with fixed
#'   effects common to all the individuals. Each group must lie in one block.
#'   `replicates` and `Omega` are then given per block, and the pairwise
#'   comparisons include the covariance between the means of groups of the
#'   same block. By default the blocks are the groups.
#'
#' @return An object of class `gcb_data`.
#' @examples
#' data(gcb_sim)
#' gcb_sim
#' @export
gcb_data <- function(beta, V = NULL, group, replicates = NULL, Omega = NULL, id = NULL,
                     error_blocks = NULL) {
  beta <- as.matrix(beta)
  storage.mode(beta) <- "double"
  N <- nrow(beta); K <- ncol(beta)
  if (is.null(colnames(beta))) colnames(beta) <- paste0("z", seq_len(K))
  if (is.null(id)) id <- if (!is.null(rownames(beta))) rownames(beta) else paste0("i", seq_len(N))
  rownames(beta) <- id
  group <- factor(group)
  group <- droplevels(group)
  if (length(group) != N) stop("`group` must have one element per row of `beta`.")
  if (any(table(group) < 2)) warning("Some groups have fewer than two individuals.")
  block <- NULL
  if (!is.null(error_blocks)) {
    block <- droplevels(factor(error_blocks))
    if (length(block) != N) stop("`error_blocks` must have one element per row of `beta`.")
    if (any(rowSums(table(group, block) > 0) > 1)) stop("Each group must lie in a single error block.")
  }
  blk <- if (is.null(block)) group else block
  # replicate deviations (D_b) per error block (by default, per group)
  D <- NULL
  if (!is.null(replicates)) {
    D <- lapply(levels(blk), function(g) {
      r <- replicates[[g]]
      if (is.null(r)) stop("`replicates` has no element for block ", g)
      idx <- which(blk == g)
      if (length(dim(r)) != 3 || dim(r)[2] != length(idx) || dim(r)[3] != K)
        stop("replicates[['", g, "']] must be an array R x n x K.")
      deviation_matrix(r, beta[idx, , drop = FALSE])
    })
    names(D) <- levels(blk)
    if (is.null(V)) V <- V_from_deviations(D, blk, K)
    Omega <- NULL
  }
  if (is.null(V) && !is.null(Omega)) V <- V_from_Omega(Omega, blk, K)
  if (is.null(V)) stop("Provide `V`, `replicates` or `Omega`.")
  if (is.list(V) && !is.array(V)) {
    V <- simplify2array(lapply(V, as.matrix))
    V <- aperm(V, c(3, 1, 2))
  }
  if (!identical(dim(V), c(N, K, K))) stop("`V` must be an array N x K x K.")
  dimnames(V) <- list(id, colnames(beta), colnames(beta))
  if (!is.null(Omega)) {
    Omega <- Omega[levels(blk)]
    for (g in levels(blk)) {
      p <- sum(blk == g) * K
      if (!all(dim(Omega[[g]]) == c(p, p))) stop("Omega[['", g, "']] must be ", p, " x ", p)
    }
  }
  # identified components: beta finite and variance finite and positive
  vd <- t(vapply(seq_len(N), function(i) diag(V[i, , ]), numeric(K)))
  if (K == 1) vd <- t(vd)
  ok <- is.finite(beta) & is.finite(vd) & vd > 0
  beta[!ok] <- NA
  structure(list(beta = beta, V = V, group = group, D = D, Omega = Omega, block = block,
                 id = id, N = N, K = K, G = nlevels(group)),
            class = "gcb_data")
}

#' @export
print.gcb_data <- function(x, ...) {
  cat("<gcb_data> ", x$N, " individuals, ", x$K, " components, ", x$G, " groups\n", sep = "")
  tab <- t(vapply(levels(x$group), function(g) {
    b <- x$beta[x$group == g, , drop = FALSE]
    c(n = nrow(b), colSums(!is.na(b)))
  }, numeric(x$K + 1)))
  colnames(tab) <- c("n", colnames(x$beta))
  cat("Identified components per group:\n")
  print(tab)
  cat("Error correlation within groups: ",
      if (!is.null(x$D)) "joint (bootstrap replicates)" else if (!is.null(x$Omega)) "joint (Omega)" else "independent",
      if (!is.null(x$block) && has_joint(x)) paste0(", in ", nlevels(x$block), " error block(s)") else "",
      "\n", sep = "")
  invisible(x)
}

#' Subset individuals of an `gcb_data` object
#' @param x An `gcb_data` object.
#' @param i Integer or logical index of individuals to keep.
#' @param ... Not used.
#' @return A `gcb_data` object with the selected individuals and the matching
#'   columns of the replicate deviations or of the joint covariances.
#' @examples
#' data(gcb_sim)
#' subset(gcb_sim, 1:20)
#' @export
subset.gcb_data <- function(x, i, ...) {
  if (is.logical(i)) i <- which(i)
  i <- sort(unique(i))
  out <- x
  out$beta <- x$beta[i, , drop = FALSE]
  out$V <- x$V[i, , , drop = FALSE]
  out$group <- x$group[i]          # levels kept on purpose (empty groups allowed)
  out$id <- x$id[i]
  out$N <- length(i)
  blk <- error_block(x)
  cols_of <- function(g) {
    idx_all <- which(blk == g)
    keep <- which(idx_all %in% i)
    sort(as.vector(outer((keep - 1) * x$K, seq_len(x$K), "+")))
  }
  if (!is.null(x$block)) out$block <- x$block[i]
  if (!is.null(x$D)) {
    out$D <- lapply(stats::setNames(nm = levels(blk)), function(g) x$D[[g]][, cols_of(g), drop = FALSE])
  }
  if (!is.null(x$Omega)) {
    out$Omega <- lapply(stats::setNames(nm = levels(blk)), function(g) { cc <- cols_of(g); x$Omega[[g]][cc, cc, drop = FALSE] })
  }
  out
}

# ---------------------------------------------------------------------------
# internal helpers for replicate deviations
# ---------------------------------------------------------------------------

# Deviation matrix D_g (R x n_g K), columns individual-major: (i1,k1..kK, i2,k1..kK,...)
# Missing replicates are set to zero and the column is rescaled by sqrt(R / R_valid),
# which keeps its variance and makes D'D/(R-1) positive semidefinite (section 4.4.4).
deviation_matrix <- function(r, beta_g) {
  # failed replicates (every coefficient missing) are dropped, as in the thesis
  # (rev_funciones.R::omega_regimen): R is the number of valid replicates
  keep <- apply(r, 1, function(m) any(is.finite(m)))
  r <- r[keep, , , drop = FALSE]
  R <- dim(r)[1]; n <- dim(r)[2]; K <- dim(r)[3]
  D <- matrix(0, R, n * K)
  for (i in seq_len(n)) for (k in seq_len(K)) {
    col <- (i - 1) * K + k
    x <- r[, i, k]
    ok <- is.finite(x)
    if (!is.finite(beta_g[i, k]) || !any(ok)) next
    d <- x - mean(x[ok]); d[!ok] <- 0
    D[, col] <- d * sqrt(R / sum(ok))
  }
  D
}

V_from_deviations <- function(D, group, K) {
  N <- length(group)
  V <- array(NA_real_, c(N, K, K))
  for (g in names(D)) {
    idx <- which(group == g)
    Om <- crossprod(D[[g]]) / (nrow(D[[g]]) - 1)
    for (j in seq_along(idx)) {
      cols <- (j - 1) * K + seq_len(K)
      V[idx[j], , ] <- Om[cols, cols]
    }
  }
  V
}

V_from_Omega <- function(Omega, group, K) {
  N <- length(group)
  V <- array(NA_real_, c(N, K, K))
  for (g in levels(group)) {
    idx <- which(group == g)
    for (j in seq_along(idx)) {
      cols <- (j - 1) * K + seq_len(K)
      V[idx[j], , ] <- Omega[[g]][cols, cols]
    }
  }
  V
}

# Joint error covariance of a group (n_g K x n_g K)
group_Omega <- function(x, g) {
  if (!is.null(x$block) && has_joint(x)) {
    b <- as.character(x$block[x$group == g][1])
    pos <- match(which(x$group == g), which(x$block == b))
    cols <- as.vector(t(outer((pos - 1) * x$K, seq_len(x$K), "+")))
    return(block_Omega(x, b)[cols, cols, drop = FALSE])
  }
  if (!is.null(x$D)) return(crossprod(x$D[[g]]) / (nrow(x$D[[g]]) - 1))
  if (!is.null(x$Omega)) return(x$Omega[[g]])
  idx <- which(x$group == g); K <- x$K
  O <- matrix(0, length(idx) * K, length(idx) * K)
  for (j in seq_along(idx)) {
    cols <- (j - 1) * K + seq_len(K)
    v <- x$V[idx[j], , ]; v[!is.finite(v)] <- 0
    O[cols, cols] <- v
  }
  O
}

has_joint <- function(x) !is.null(x$D) || !is.null(x$Omega)

# error blocks (the groups unless `error_blocks` was given)
error_block <- function(x) if (is.null(x$block)) x$group else x$block

block_Omega <- function(x, b) {
  if (!is.null(x$D)) crossprod(x$D[[b]]) / (nrow(x$D[[b]]) - 1) else x$Omega[[b]]
}

#' Arrange bootstrap replicates for [gcb_data()]
#'
#' Converts a list of replicate coefficient vectors (for example the
#' coefficients of a model refitted on each bootstrap sample of one group)
#' into the array `R x n_g x K` expected by the argument `replicates` of
#' [gcb_data()]. Failed replicates (`NULL` elements) are dropped.
#'
#' @param reps List of named numeric vectors, one per replicate; `NULL` marks a
#'   failed replicate.
#' @param id Labels of the individuals of the group, in the order of the rows
#'   of `beta` for that group.
#' @param components Names of the components (columns of `beta`).
#' @param name A function of an individual label and a component name that
#'   returns the name of that coefficient in the elements of `reps`.
#' @return An array `R x n_g x K` (missing coefficients as `NA`).
#' @examples
#' reps <- list(c(a_x = 1, a_y = 2, b_x = 3), NULL, c(a_x = 1.5, a_y = 2.5, b_x = 2))
#' replicate_array(reps, c("a", "b"), c("x", "y"))
#' @export
replicate_array <- function(reps, id, components, name = function(i, k) paste0(i, "_", k)) {
  reps <- Filter(Negate(is.null), reps)
  n <- length(id); K <- length(components)
  out <- array(NA_real_, c(length(reps), n, K), dimnames = list(NULL, id, components))
  nm <- outer(id, components, Vectorize(name))
  for (r in seq_along(reps)) out[r, , ] <- unname(reps[[r]][as.vector(nm)])
  out
}

#' Keep some components of a `gcb_data` object
#'
#' Selects columns of `beta` together with the matching blocks of the error
#' covariances and of the replicate deviations, and drops the individuals that
#' are left without identified components (used for the sensitivity analyses
#' with fewer frictions).
#' @param x A [gcb_data()] object.
#' @param components Names or indices of the components to keep.
#' @return A `gcb_data` object.
#' @examples
#' data(gcb_sim)
#' select_components(gcb_sim, c("z1", "z2"))
#' @export
select_components <- function(x, components) {
  j <- if (is.character(components)) match(components, colnames(x$beta)) else as.integer(components)
  if (anyNA(j)) stop("Unknown components.")
  K <- x$K; out <- x
  out$beta <- x$beta[, j, drop = FALSE]
  out$V <- x$V[, j, j, drop = FALSE]
  out$K <- length(j)
  cols <- function(n) as.vector(outer(j, (seq_len(n) - 1) * K, "+"))
  if (!is.null(x$D)) out$D <- lapply(x$D, function(D) D[, cols(ncol(D) / K), drop = FALSE])
  if (!is.null(x$Omega)) out$Omega <- lapply(x$Omega, function(O) { c <- cols(ncol(O) / K); O[c, c, drop = FALSE] })
  keep <- which(rowSums(is.finite(out$beta)) > 0)
  if (length(keep) < out$N) {
    out <- subset(out, keep); out$group <- droplevels(out$group)
    if (!is.null(out$block)) out$block <- droplevels(out$block)
    lb <- levels(error_block(out))
    if (!is.null(out$D)) out$D <- out$D[lb]
    if (!is.null(out$Omega)) out$Omega <- out$Omega[lb]
  }
  out$G <- nlevels(out$group)
  out
}

#' Correlation of the errors within groups
#'
#' For each group and component, the mean correlation between the errors of
#' different individuals and the design effect of the simple mean,
#' \eqn{(\sum \Omega / m^2) / (\bar\omega / m)}: the variance of the mean of
#' the errors of the \eqn{m} individuals relative to its value under
#' independence (1 when the errors are independent).
#' @param x A [gcb_data()] object with replicates or joint covariances.
#' @return A data frame with columns `group`, `component`, `m` (identified
#'   individuals), `rho` (mean correlation) and `deff` (design effect); only
#'   group-component cells with at least two individuals.
#' @examples
#' data(gcb_sim)
#' error_correlation(gcb_sim)
#' @export
error_correlation <- function(x) {
  if (!has_joint(x)) stop("`x` has no joint error covariance.")
  K <- x$K; out <- list()
  for (g in levels(x$group)) {
    O <- group_Omega(x, g); idx <- which(x$group == g)
    for (k in seq_len(K)) {
      j <- which(is.finite(x$beta[idx, k])); m <- length(j)
      if (m < 2) next
      r <- (j - 1) * K + k
      Ok <- O[r, r, drop = FALSE]
      C <- suppressWarnings(stats::cov2cor(Ok))
      out[[length(out) + 1]] <- data.frame(group = g, component = colnames(x$beta)[k], m = m,
        rho = mean(C[upper.tri(C)]), deff = (sum(Ok) / m^2) / (mean(diag(Ok)) / m))
    }
  }
  do.call(rbind, out)
}

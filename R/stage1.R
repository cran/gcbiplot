#' First stage: individual gravity coefficients by PPML
#'
#' For each group, estimates by Poisson pseudo-maximum likelihood
#' \deqn{E[X_{ij,t}] = \exp(z_{ij,t}'\beta_i + \gamma_g c_{ij} + \alpha_{i,t} + \nu_{j,t})}
#' with a coefficient vector of its own for each origin (individual) in the
#' compared frictions, common controls and origin-year and destination-year
#' fixed effects (section 3.2.1). Requires the package \pkg{fixest}.
#'
#' @param data A data frame with one row per origin, destination and year.
#' @param flow Name of the flow variable.
#' @param origin,destination,year Names of the identifiers.
#' @param frictions Names of the compared frictions (the components of
#'   \eqn{\beta_i}).
#' @param group Name of the variable with the group of the origin.
#' @param controls Names of the controls with a common coefficient per group.
#' @param cluster Clustering of the robust covariance: `"pair"` (default),
#'   `"destination"` or `"twoway"`.
#' @param glm.iter Maximum number of iterations.
#' @return An object of class `gravity_stage1` with the coefficient matrix
#'   `beta`, the robust covariances `V`, the group of each origin and the
#'   specification.
#' @examples
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   data(sim_trade)
#'   s1 <- gravity_by_individual(sim_trade, "flow", "orig", "dest", "year",
#'           frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   s1
#' }
#' @export
gravity_by_individual <- function(data, flow, origin, destination, year, frictions, group,
                                  controls = NULL, cluster = c("pair", "destination", "twoway"),
                                  glm.iter = 100) {
  if (!requireNamespace("fixest", quietly = TRUE)) stop("Package 'fixest' is required.")
  cluster <- match.arg(cluster)
  data <- as.data.frame(data)
  data$.pair <- paste(data[[origin]], data[[destination]], sep = "_")
  spec <- list(flow = flow, origin = origin, destination = destination, year = year,
               frictions = frictions, group = group, controls = controls, glm.iter = glm.iter,
               cluster = cluster)
  fml <- stage1_formula(spec)
  cl <- switch(cluster, pair = ~.pair, destination = stats::as.formula(paste0("~", destination)),
               twoway = stats::as.formula(paste0("~", origin, "+", destination)))
  groups <- sort(unique(as.character(data[[group]])))
  K <- length(frictions)
  res <- lapply(groups, function(g) {
    d <- data[data[[group]] == g, , drop = FALSE]
    m <- fixest::fepois(fml, data = d, cluster = cl, glm.iter = glm.iter, notes = FALSE)
    ex <- sort(unique(as.character(d[[origin]])))
    ext <- extract_individual(stats::coef(m), stats::vcov(m), origin, ex, frictions)
    ext$group <- rep(g, length(ex))
    ext
  })
  beta <- do.call(rbind, lapply(res, `[[`, "beta"))
  V <- do.call(abind3, lapply(res, `[[`, "V"))
  dimnames(V) <- list(rownames(beta), frictions, frictions)
  structure(list(beta = beta, V = V, group = unlist(lapply(res, `[[`, "group")),
                 id = rownames(beta), spec = spec),
            class = "gravity_stage1")
}

stage1_formula <- function(spec, dynamic = FALSE, ref_year = NULL) {
  rhs <- paste(sprintf("i(%s, %s)", spec$origin, spec$frictions), collapse = " + ")
  if (dynamic) rhs <- paste(rhs, "+", paste(sprintf("i(%s, %s, ref = %s)", spec$year, spec$frictions, ref_year), collapse = " + "))
  if (length(spec$controls)) rhs <- paste(rhs, "+", paste(spec$controls, collapse = " + "))
  stats::as.formula(paste(spec$flow, "~", rhs, "|", paste0(spec$origin, "^", spec$year), "+",
                          paste0(spec$destination, "^", spec$year)))
}

extract_individual <- function(cf, vc, origin, ex, frictions) {
  K <- length(frictions)
  beta <- matrix(NA_real_, length(ex), K, dimnames = list(ex, frictions))
  V <- array(NA_real_, c(length(ex), K, K))
  for (j in seq_along(ex)) {
    nm <- paste0(origin, "::", ex[j], ":", frictions)
    pres <- nm %in% names(cf)
    beta[j, pres] <- cf[nm[pres]]
    if (!is.null(vc)) V[j, pres, pres] <- vc[nm[pres], nm[pres]]
  }
  list(beta = beta, V = V)
}

abind3 <- function(...) {
  a <- list(...)
  n <- vapply(a, function(x) dim(x)[1], 0)
  K <- dim(a[[1]])[2]
  out <- array(NA_real_, c(sum(n), K, K))
  s <- 0
  for (x in a) { out[s + seq_len(dim(x)[1]), , ] <- x; s <- s + dim(x)[1] }
  out
}

#' @export
print.gravity_stage1 <- function(x, ...) {
  cat("<gravity_stage1> ", nrow(x$beta), " individuals in ", length(unique(x$group)),
      " groups; frictions: ", paste(colnames(x$beta), collapse = ", "), "\n", sep = "")
  cat("Estimated coefficients per friction:\n"); print(colSums(is.finite(x$beta)))
  invisible(x)
}

#' Pairs bootstrap of the first stage
#'
#' Resamples with replacement the origin-destination pairs of each group,
#' each drawn pair entering with all its years as many times as it was
#' drawn, and re-estimates the whole model, fixed effects included, in every
#' replicate (section 4.4.3). The replicates are kept: they give the
#' measurement-error covariance of each individual, \eqn{V_i}, and the joint
#' covariance of the errors of all the individuals of a group,
#' \eqn{\Omega_g} (section 4.4.4).
#'
#' @param s1 A [gravity_by_individual()] fit.
#' @param data The data used in `s1`.
#' @param R Number of replicates (199 in the thesis).
#' @param seed Base seed; replicate `r` of group number `k` uses
#'   `seed + 10000 * k + r`, so each replicate can be reproduced separately.
#' @param min_valid Minimum share of valid replicates for an element of
#'   \eqn{V_i} to be computed (0.8 in the thesis).
#' @param parallel Use `future.apply` (respecting the current `future::plan()`).
#' @return An object of class `pairs_bootstrap` with the replicates (one array
#'   `R x n_g x K` per group), the covariances `V` and the share of valid
#'   replicates of each coefficient.
#' @examples
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   data(sim_trade)
#'   s1 <- gravity_by_individual(sim_trade, "flow", "orig", "dest", "year",
#'           frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   bt <- pairs_bootstrap(s1, sim_trade, R = 5, seed = 1)   # 199 in applications
#'   cnt <- support_counts(sim_trade, "orig", "dest", binary = c("lang", "fta"))
#'   idn <- identify_d6(s1$beta, bt$V, cnt, binary = c("lang", "fta"))
#'   x <- as_gcb_data(s1, bt, idn)
#'   x
#' }
#' @export
pairs_bootstrap <- function(s1, data, R = 199, seed = 20251025, min_valid = 0.8, parallel = FALSE) {
  if (!requireNamespace("fixest", quietly = TRUE)) stop("Package 'fixest' is required.")
  sp <- s1$spec; data <- as.data.frame(data)
  data$.pair <- paste(data[[sp$origin]], data[[sp$destination]], sep = "_")
  fml <- stage1_formula(sp)
  groups <- unique(s1$group); K <- length(sp$frictions)
  reps <- list(); V <- array(NA_real_, dim(s1$V), dimnames(s1$V)); valid <- s1$beta * NA
  for (k in seq_along(groups)) {
    g <- groups[k]
    d <- data[data[[sp$group]] == g, , drop = FALSE]
    pairs <- unique(d$.pair); rows_by_pair <- split(seq_len(nrow(d)), d$.pair)
    ex <- s1$id[s1$group == g]
    one <- function(r) {
      set.seed(seed + 10000 * k + r)
      s <- sample(pairs, length(pairs), replace = TRUE)
      db <- d[unlist(rows_by_pair[s], use.names = FALSE), , drop = FALSE]
      m <- tryCatch(fixest::fepois(fml, data = db, vcov = "iid", glm.iter = sp$glm.iter, notes = FALSE),
                    error = function(e) NULL)
      if (is.null(m)) return(matrix(NA_real_, length(ex), K))
      extract_individual(stats::coef(m), NULL, sp$origin, ex, sp$frictions)$beta
    }
    lst <- if (parallel && requireNamespace("future.apply", quietly = TRUE))
      future.apply::future_lapply(seq_len(R), one, future.seed = TRUE) else lapply(seq_len(R), one)
    arr <- aperm(simplify2array(lst), c(3, 1, 2))          # R x n_g x K
    dimnames(arr) <- list(NULL, ex, sp$frictions)
    reps[[g]] <- arr
    for (j in seq_along(ex)) {
      i <- match(ex[j], s1$id)
      M <- arr[, j, , drop = FALSE][, 1, ]
      if (K == 1) M <- matrix(M, ncol = 1)
      valid[i, ] <- colMeans(is.finite(M))
      for (a in seq_len(K)) for (b in seq_len(K)) {
        ok <- is.finite(M[, a]) & is.finite(M[, b])
        if (sum(ok) >= min_valid * R && sum(ok) > 1) V[i, a, b] <- stats::cov(M[ok, a], M[ok, b])
      }
    }
  }
  structure(list(replicates = reps, V = V, valid = valid, R = R, seed = seed),
            class = "pairs_bootstrap")
}

#' Support of the binary frictions
#'
#' Counts, for each origin, the distinct destinations with value one and with
#' value zero of each binary friction; a destination whose value changes in
#' the period counts once in each category (section 3.2.2).
#' @param data A data frame with one row per origin, destination and year.
#' @param origin,destination Names of the origin and destination identifiers.
#' @param binary Names of the binary frictions.
#' @return A data frame with one row per origin and columns `<friction>_1` and
#'   `<friction>_0`.
#' @examples
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   data(sim_trade)
#'   s1 <- gravity_by_individual(sim_trade, "flow", "orig", "dest", "year",
#'           frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   bt <- pairs_bootstrap(s1, sim_trade, R = 5, seed = 1)   # 199 in applications
#'   cnt <- support_counts(sim_trade, "orig", "dest", binary = c("lang", "fta"))
#'   idn <- identify_d6(s1$beta, bt$V, cnt, binary = c("lang", "fta"))
#'   x <- as_gcb_data(s1, bt, idn)
#'   x
#' }
#' @export
support_counts <- function(data, origin, destination, binary) {
  data <- as.data.frame(data)
  sp <- split(data, data[[origin]])
  out <- do.call(rbind, lapply(names(sp), function(o) {
    d <- sp[[o]]
    v <- unlist(lapply(binary, function(b) c(
      length(unique(d[[destination]][d[[b]] > 0])),
      length(unique(d[[destination]][d[[b]] == 0])))))
    as.data.frame(as.list(stats::setNames(v, as.vector(rbind(paste0(binary, "_1"), paste0(binary, "_0"))))))
  }))
  cbind(origin = names(sp), out)
}

#' Identification rule D6
#'
#' A coefficient is identified when (i) it was estimated, (ii) its standard
#' error is below `se_max` and (iii) for binary frictions the individual has
#' at least `min_dest` distinct destinations with value one and `min_dest`
#' with value zero (section 3.2.2). Optionally (not part of the rule of the
#' thesis), coefficients with a share of valid bootstrap replicates below
#' `min_valid` can also be excluded by giving `valid`.
#'
#' @param beta Matrix of coefficients (`N x K`).
#' @param V Array of covariances (`N x K x K`), usually the bootstrap ones.
#' @param counts Output of [support_counts()] (optional).
#' @param binary Names of the binary frictions.
#' @param se_max Maximum standard error (2 in the thesis).
#' @param min_dest Minimum number of destinations in each category (5).
#' @param valid Optional matrix with the share of valid replicates (`NULL`,
#'   the default, applies the rule of the thesis).
#' @param min_valid Minimum share of valid replicates.
#' @return A logical matrix `N x K` (`TRUE` = identified).
#' @examples
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   data(sim_trade)
#'   s1 <- gravity_by_individual(sim_trade, "flow", "orig", "dest", "year",
#'           frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   bt <- pairs_bootstrap(s1, sim_trade, R = 5, seed = 1)   # 199 in applications
#'   cnt <- support_counts(sim_trade, "orig", "dest", binary = c("lang", "fta"))
#'   idn <- identify_d6(s1$beta, bt$V, cnt, binary = c("lang", "fta"))
#'   x <- as_gcb_data(s1, bt, idn)
#'   x
#' }
#' @export
identify_d6 <- function(beta, V, counts = NULL, binary = character(), se_max = 2, min_dest = 5,
                        valid = NULL, min_valid = 0.8) {
  N <- nrow(beta); K <- ncol(beta)
  se <- sqrt(t(vapply(seq_len(N), function(i) pmax(diag(as.matrix(V[i, , ])), 0), numeric(K))))
  if (K == 1) se <- t(se)
  ok <- is.finite(beta) & is.finite(se) & se < se_max
  if (!is.null(valid)) ok <- ok & is.finite(valid) & valid >= min_valid
  if (length(binary) && !is.null(counts)) {
    cs <- counts[match(rownames(beta), counts$origin), , drop = FALSE]
    for (b in binary) {
      j <- match(b, colnames(beta))
      ok[, j] <- ok[, j] & !is.na(cs[[paste0(b, "_1")]]) & cs[[paste0(b, "_1")]] >= min_dest &
        cs[[paste0(b, "_0")]] >= min_dest
    }
  }
  dimnames(ok) <- dimnames(beta)
  ok
}

#' Build the second-stage data from the first stage
#'
#' @param s1 A [gravity_by_individual()] fit.
#' @param boot A [pairs_bootstrap()] result (optional). When given, its
#'   covariances replace the robust ones and its replicates provide the joint
#'   error covariance of each group.
#' @param identified Logical matrix from [identify_d6()] (optional).
#' @return An [gcb_data()] object.
#' @examples
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   data(sim_trade)
#'   s1 <- gravity_by_individual(sim_trade, "flow", "orig", "dest", "year",
#'           frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   bt <- pairs_bootstrap(s1, sim_trade, R = 5, seed = 1)   # 199 in applications
#'   cnt <- support_counts(sim_trade, "orig", "dest", binary = c("lang", "fta"))
#'   idn <- identify_d6(s1$beta, bt$V, cnt, binary = c("lang", "fta"))
#'   x <- as_gcb_data(s1, bt, idn)
#'   x
#' }
#' @export
as_gcb_data <- function(s1, boot = NULL, identified = NULL) {
  beta <- s1$beta
  if (!is.null(identified)) beta[!identified] <- NA
  grp <- factor(s1$group)
  if (is.null(boot)) return(gcb_data(beta, s1$V, grp, id = s1$id))
  reps <- lapply(levels(grp), function(g) boot$replicates[[g]][, s1$id[s1$group == g], , drop = FALSE])
  names(reps) <- levels(grp)
  # gcb_data needs the rows ordered as in the replicates (within group): keep s1 order
  gcb_data(beta, boot$V, grp, replicates = reps, id = s1$id)
}

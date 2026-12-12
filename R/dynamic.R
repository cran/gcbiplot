#' Dynamic extension of the first stage
#'
#' Adds to the first stage a yearly deviation common to the individuals of
#' each group, \eqn{\beta_{i,t} = \beta_i + \delta_{g,t}} with
#' \eqn{\delta_{g,t_0} = 0} (section 3.7.1).
#'
#' @inheritParams gravity_by_individual
#' @return An object of class `gravity_dynamic`: for each group the matrix of
#'   yearly deviations `delta` (years x frictions, first year = 0), its robust
#'   covariance and the specification.
#' @examples
#' \donttest{
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   data(sim_trade)
#'   dyn <- gravity_dynamic(sim_trade, "flow", "orig", "dest", "year",
#'            frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   dynamic_test(dyn, sim_trade, R = 9, seed = 1)
#'   s1 <- gravity_by_individual(sim_trade, "flow", "orig", "dest", "year",
#'           frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   fit <- gcb(as_gcb_data(s1))
#'   gcb_trajectory(fit, dyn)
#' }
#' }
#' @export
gravity_dynamic <- function(data, flow, origin, destination, year, frictions, group,
                            controls = NULL, glm.iter = 100) {
  if (!requireNamespace("fixest", quietly = TRUE)) stop("Package 'fixest' is required.")
  data <- as.data.frame(data)
  data$.pair <- paste(data[[origin]], data[[destination]], sep = "_")
  yrs <- sort(unique(data[[year]])); ref <- yrs[1]
  spec <- list(flow = flow, origin = origin, destination = destination, year = year,
               frictions = frictions, group = group, controls = controls, glm.iter = glm.iter,
               years = yrs)
  fml <- stage1_formula(spec, dynamic = TRUE, ref_year = ref)
  groups <- sort(unique(as.character(data[[group]])))
  out <- lapply(groups, function(g) {
    d <- data[data[[group]] == g, , drop = FALSE]
    m <- fixest::fepois(fml, data = d, cluster = ~.pair, glm.iter = glm.iter, notes = FALSE)
    delta_from_model(stats::coef(m), stats::vcov(m), spec)
  })
  names(out) <- groups
  structure(list(groups = out, spec = spec), class = "gravity_dynamic")
}

delta_from_model <- function(cf, vc, spec) {
  yrs <- spec$years; K <- length(spec$frictions)
  nm <- as.vector(outer(yrs[-1], spec$frictions, function(t, f) paste0(spec$year, "::", t, ":", f)))
  delta <- matrix(0, length(yrs), K, dimnames = list(yrs, spec$frictions))
  pres <- nm %in% names(cf)
  vals <- rep(NA_real_, length(nm)); vals[pres] <- cf[nm[pres]]
  delta[-1, ] <- matrix(vals, length(yrs) - 1, K)
  V <- if (!is.null(vc)) vc[nm[pres], nm[pres], drop = FALSE] else NULL
  list(delta = delta, coef = vals[pres], V = V, names = nm[pres])
}

#' Test of temporal change by centred pairs bootstrap
#'
#' For each group tests \eqn{\delta_{g,t} = 0} for every year with the Wald
#' statistic calibrated by a centred pairs bootstrap: in each replicate the
#' pairs of the group are resampled, the dynamic model is re-estimated and
#' \eqn{W^* = (\hat\delta^* - \hat\delta)' \hat V^{*-1} (\hat\delta^* - \hat\delta)}
#' is computed with the clustered covariance of the replicate (section 3.7.3).
#' The p-values of the groups are corrected by Holm.
#'
#' @param dyn A [gravity_dynamic()] fit.
#' @param data The data used in `dyn`.
#' @param R Number of replicates.
#' @param seed Base seed.
#' @return A data frame with the Wald statistic, its bootstrap p-value and the
#'   Holm-corrected p-value of each group.
#' @examples
#' \donttest{
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   data(sim_trade)
#'   dyn <- gravity_dynamic(sim_trade, "flow", "orig", "dest", "year",
#'            frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   dynamic_test(dyn, sim_trade, R = 9, seed = 1)
#'   s1 <- gravity_by_individual(sim_trade, "flow", "orig", "dest", "year",
#'           frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   fit <- gcb(as_gcb_data(s1))
#'   gcb_trajectory(fit, dyn)
#' }
#' }
#' @export
dynamic_test <- function(dyn, data, R = 199, seed = 20251025) {
  sp <- dyn$spec; data <- as.data.frame(data)
  data$.pair <- paste(data[[sp$origin]], data[[sp$destination]], sep = "_")
  fml <- stage1_formula(sp, dynamic = TRUE, ref_year = sp$years[1])
  res <- lapply(seq_along(dyn$groups), function(k) {
    g <- names(dyn$groups)[k]; e <- dyn$groups[[g]]
    W_obs <- wald(e$coef, e$V)
    d <- data[data[[sp$group]] == g, , drop = FALSE]
    pairs <- unique(d$.pair); rows_by_pair <- split(seq_len(nrow(d)), d$.pair)
    Ws <- vapply(seq_len(R), function(r) {
      set.seed(seed + 10000 * k + r)
      s <- sample(pairs, length(pairs), replace = TRUE)
      db <- d[unlist(rows_by_pair[s], use.names = FALSE), , drop = FALSE]
      db$.pair <- paste0(db$.pair, "_", rep(seq_along(s), lengths(rows_by_pair[s])))
      m <- tryCatch(fixest::fepois(fml, data = db, cluster = ~.pair, glm.iter = sp$glm.iter, notes = FALSE),
                    error = function(err) NULL)
      if (is.null(m)) return(NA_real_)
      eb <- delta_from_model(stats::coef(m), stats::vcov(m), sp)
      common <- intersect(eb$names, e$names)
      if (!length(common)) return(NA_real_)
      wald(eb$coef[match(common, eb$names)] - e$coef[match(common, e$names)],
           eb$V[common, common, drop = FALSE])
    }, 0)
    data.frame(group = g, W = W_obs, df = length(e$coef),
               p = (1 + sum(Ws >= W_obs, na.rm = TRUE)) / (1 + sum(is.finite(Ws))),
               R_valid = sum(is.finite(Ws)))
  })
  out <- do.call(rbind, res)
  out$p_holm <- stats::p.adjust(out$p, "holm")
  out
}

wald <- function(b, V) {
  ok <- is.finite(b)
  as.numeric(t(b[ok]) %*% solve(V[ok, ok, drop = FALSE], b[ok]))
}

#' Trajectories of the groups in the reference canonical plane
#'
#' Projects the yearly group means \eqn{\hat\mu_g(t) = \hat\mu_g + \hat\delta_{g,t} -
#' \bar{\hat\delta}_g} onto the plane of the full-period solution with the
#' canonical coordinate \eqn{a_g(t) = V_2'(\hat\mu_g(t) - \bar\mu)}
#' (Definition 3.7.1; see Observation 3.7.1 for why the least-squares
#' projection is not used).
#'
#' @param fit A [gcb()] fit of the full period.
#' @param dyn A [gravity_dynamic()] fit, or a named list of `delta` matrices.
#' @return A list with the coordinates of each group per year, the
#'   displacement between the first and the last year and the path length.
#' @examples
#' \donttest{
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   data(sim_trade)
#'   dyn <- gravity_dynamic(sim_trade, "flow", "orig", "dest", "year",
#'            frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   dynamic_test(dyn, sim_trade, R = 9, seed = 1)
#'   s1 <- gravity_by_individual(sim_trade, "flow", "orig", "dest", "year",
#'           frictions = c("ldist", "lang", "fta"), group = "regime", controls = "contig")
#'   fit <- gcb(as_gcb_data(s1))
#'   gcb_trajectory(fit, dyn)
#' }
#' }
#' @export
gcb_trajectory <- function(fit, dyn) {
  deltas <- if (inherits(dyn, "gravity_dynamic")) lapply(dyn$groups, `[[`, "delta") else dyn
  V2 <- fit$V[, seq_len(ncol(fit$A)), drop = FALSE]
  coords <- lapply(rownames(fit$mu), function(g) {
    d <- deltas[[g]]
    d[!is.finite(d)] <- 0
    mt <- sweep(sweep(d, 2, colMeans(d)), 2, fit$mu[g, ], "+")
    sweep(mt, 2, fit$mbar) %*% V2
  })
  names(coords) <- rownames(fit$mu)
  disp <- vapply(coords, function(a) sqrt(sum((a[nrow(a), ] - a[1, ])^2)), 0)
  path <- vapply(coords, function(a) sum(sqrt(rowSums(diff(a)^2))), 0)
  list(coords = coords, displacement = disp, path_length = path)
}

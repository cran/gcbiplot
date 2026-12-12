#' REML estimation of the two-level model (comparator)
#'
#' Fits the two-level model by restricted maximum likelihood with
#' `metafor::rma.mv()` (section 4.8): each identified coefficient is an
#' observation, the sampling covariance is block diagonal by individual
#' (`errors = "independent"`) or by group with the joint covariance
#' (`errors = "joint"`), the fixed effects are the means of every component
#' in every group and the random effect of the individual has an unstructured
#' covariance across components, which is the REML estimate of \eqn{T}. The
#' equality of the groups is contrasted with a likelihood ratio test between
#' ML fits with group-specific and common means. The size of that test is not
#' validated; it is reported as a reference.
#'
#' @param x An [gcb_data()] object.
#' @param errors `"independent"` or `"joint"`.
#' @param ... Further arguments passed to `metafor::rma.mv()`.
#' @return A list with `T` (REML), `means` (group x component), the
#'   likelihood ratio test and the fitted models.
#' @examples
#' \donttest{
#' if (requireNamespace("metafor", quietly = TRUE)) {
#'   data(gcb_sim)
#'   gcb_reml(gcb_sim)
#' }
#' }
#' @export
gcb_reml <- function(x, errors = c("independent", "joint"), ...) {
  if (!requireNamespace("metafor", quietly = TRUE)) stop("Package 'metafor' is required.")
  errors <- match.arg(errors)
  if (errors == "joint" && !has_joint(x)) errors <- "independent"
  K <- x$K; ok <- is.finite(x$beta)
  rows <- which(t(ok), arr.ind = TRUE)            # col = individual, row = component
  dat <- data.frame(id = factor(x$id[rows[, 2]], levels = x$id),
                    comp = factor(colnames(x$beta)[rows[, 1]], levels = colnames(x$beta)),
                    group = x$group[rows[, 2]],
                    yi = x$beta[cbind(rows[, 2], rows[, 1])])
  dat$gc <- interaction(dat$group, dat$comp, drop = TRUE, sep = ":")
  n <- nrow(dat); Vm <- matrix(0, n, n)
  if (errors == "independent") {
    for (i in unique(rows[, 2])) {
      r <- which(rows[, 2] == i); k <- rows[r, 1]
      Vm[r, r] <- x$V[i, k, k]
    }
  } else {
    cache <- make_cache(x)
    for (g in levels(x$group)) {
      r <- which(dat$group == g)
      ind <- rows[r, 2]; k <- rows[r, 1]
      Om <- cache$Omega[[g]]
      pos <- cache$pos[ind]
      cols <- (pos - 1) * K + k
      Vm[r, r] <- Om[cols, cols]
    }
  }
  f_reml <- metafor::rma.mv(dat$yi, Vm, mods = ~ 0 + gc, random = ~ comp | id, struct = "UN",
                            data = dat, method = "REML", ...)
  f1 <- metafor::rma.mv(dat$yi, Vm, mods = ~ 0 + gc, random = ~ comp | id, struct = "UN",
                        data = dat, method = "ML", ...)
  f0 <- metafor::rma.mv(dat$yi, Vm, mods = ~ 0 + comp, random = ~ comp | id, struct = "UN",
                        data = dat, method = "ML", ...)
  lrt <- metafor::anova.rma(f1, f0)
  Tm <- f_reml$G; dimnames(Tm) <- list(levels(dat$comp), levels(dat$comp))
  b <- stats::coef(f_reml)
  means <- matrix(NA_real_, x$G, K, dimnames = list(levels(x$group), colnames(x$beta)))
  for (nm in names(b)) {
    p <- strsplit(sub("^gc", "", nm), ":", fixed = TRUE)[[1]]
    means[p[1], p[2]] <- b[[nm]]
  }
  list(T = Tm, means = means,
       lrt = data.frame(LRT = lrt$LRT, df = lrt$parms.f - lrt$parms.r, p = lrt$pval),
       model = f_reml, model_ml_groups = f1, model_ml_common = f0)
}

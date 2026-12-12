#' Plot a canonical biplot of estimates measured with error
#'
#' Draws the group markers, the component markers as arrows, the
#' individuals with every component identified as supplementary points and,
#' optionally, a confidence region per group.
#'
#' @param x A [gcb()] fit.
#' @param regions Optional [gcb_regions()] object.
#' @param region Region drawn for each group: a single type (`"R3"`) or a
#'   named vector with one type per group (for example from [choose_region()]).
#' @param individuals Draw the individuals.
#' @param arrows Draw the component markers.
#' @param col Colours of the groups.
#' @param arrow_scale Scale of the arrows (default: fitted to the plot).
#' @param labels_components Labels of the components.
#' @param ... Further arguments passed to [graphics::plot()].
#' @return Invisibly, the fit.
#' @examples
#' data(gcb_sim)
#' fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
#' plot(fit)
#' @export
plot.gcb <- function(x, regions = NULL, region = "R3", individuals = TRUE, arrows = TRUE,
                      col = NULL, arrow_scale = NULL, labels_components = rownames(x$C), ...) {
  A <- x$A; G <- nrow(A); levs <- rownames(A)
  if (is.null(col)) col <- grDevices::hcl.colors(G, "Dark 3")
  col <- stats::setNames(rep_len(col, G), levs)
  pols <- NULL
  if (!is.null(regions)) {
    rr <- if (length(region) == 1) stats::setNames(rep(region, G), levs) else region[levs]
    pols <- lapply(levs, function(g) regions$regions[[rr[g]]][[g]]$polygon)
    names(pols) <- levs
  }
  pts <- rbind(A, if (individuals && nrow(x$ind)) x$ind, if (!is.null(pols)) do.call(rbind, pols))
  lim <- range(pts)
  lab <- sprintf("Dimension %d (%.0f%%)", 1:2, 100 * x$lambda[1:2] / sum(x$lambda))
  graphics::plot(0, 0, type = "n", xlim = lim, ylim = lim, asp = 1, xlab = lab[1], ylab = lab[2], ...)
  graphics::abline(h = 0, v = 0, lty = 3, col = "grey60")
  if (individuals && nrow(x$ind)) {
    gi <- as.character(x$data$group[match(rownames(x$ind), x$data$id)])
    graphics::points(x$ind, pch = 1, cex = 0.6, col = grDevices::adjustcolor(col[gi], 0.6))
  }
  for (g in levs) {
    if (!is.null(pols[[g]])) graphics::polygon(pols[[g]], border = col[g],
                                               col = grDevices::adjustcolor(col[g], 0.12), lwd = 1.5)
    graphics::points(A[g, 1], A[g, 2], pch = 19, cex = 1.3, col = col[g])
    graphics::text(A[g, 1], A[g, 2], g, pos = 3, cex = 0.75, font = 2, col = col[g])
  }
  if (arrows) {
    esc <- if (is.null(arrow_scale)) 0.8 * max(abs(lim)) / max(sqrt(rowSums(x$C^2))) else arrow_scale
    graphics::arrows(0, 0, esc * x$C[, 1], esc * x$C[, 2], length = 0.07, col = "grey30")
    graphics::text(esc * x$C[, 1] * 1.12, esc * x$C[, 2] * 1.12, labels_components, cex = 0.7, col = "grey30")
  }
  invisible(x)
}

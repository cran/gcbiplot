# Verbatim excerpt of funciones.R (thesis scripts, option B) used as reference implementation.
estimar_T <- function(B, Va, g) {
  T <- matrix(0, K, K)
  for (k in 1:K) for (l in k:K) {
    S <- 0; Vs <- 0; den <- 0
    for (b in levels(g)) {
      i <- which(g == b & !is.na(B[, k]) & !is.na(B[, l])); n <- length(i)
      if (n < 2) next
      dk <- B[i, k] - mean(B[i, k]); dl <- B[i, l] - mean(B[i, l])
      S <- S + sum(dk * dl); Vs <- Vs + (1 - 1 / n) * sum(Va[i, k, l]); den <- den + n - 1
    }
    T[k, l] <- T[l, k] <- if (den > 0) (S - Vs) / den else 0
  }
  e <- eigen(T, symmetric = TRUE); e$vectors %*% diag(pmax(e$values, 1e-6)) %*% t(e$vectors)
}
medias_bloque <- function(B, Va, g, T) {
  mu <- matrix(NA_real_, nlevels(g), K, dimnames = list(levels(g), z_vars))
  cv <- array(NA_real_, c(nlevels(g), K, K))
  for (b in levels(g)) {
    w <- sapply(1:K, function(k) { i <- g == b & !is.na(B[, k]); v <- rep(0, nrow(B))
                                   v[i] <- 1 / (T[k, k] + Va[i, k, k]); v })
    for (k in 1:K) mu[b, k] <- sum(w[, k] * B[, k], na.rm = TRUE) / sum(w[, k])
    for (k in 1:K) for (l in 1:K) { i <- which(w[, k] > 0 & w[, l] > 0)
      cv[match(b, levels(g)), k, l] <- sum(w[i, k] * w[i, l] * (T[k, l] + Va[i, k, l])) / (sum(w[, k]) * sum(w[, l])) }
  }
  list(mu = mu, cov = cv, n = as.vector(table(g)))
}
W_individuo <- function(Va, B, T) {
  Vb <- matrix(0, K, K)
  for (k in 1:K) for (l in 1:K) { i <- !is.na(B[, k]) & !is.na(B[, l]); Vb[k, l] <- mean(Va[i, k, l]) }
  T + (Vb + t(Vb)) / 2
}
cva_ind <- function(mu, n, W, k = 2) {
  mbar <- colSums(mu * n) / sum(n); D <- sweep(mu, 2, mbar)
  H <- t(D * n) %*% D / (nrow(mu) - 1)
  L <- t(chol(W)); Li <- solve(L); e <- eigen(Li %*% H %*% t(Li), symmetric = TRUE)
  V <- t(Li) %*% e$vectors
  s <- sapply(1:k, function(j) sign(V[which.max(abs(V[, j])), j])); V[, 1:k] <- sweep(V[, 1:k], 2, s, "*")
  list(lambda = pmax(e$values, 0), V = V, A = D %*% V[, 1:k], Afull = D %*% V, mbar = mbar,
       C = W %*% V[, 1:k], cos2 = sweep((W %*% V)^2, 1, diag(W), "/"))
}
ajustar_B <- function(B, Va, g) {
  T <- estimar_T(B, Va, g); m <- medias_bloque(B, Va, g, T); W <- W_individuo(Va, B, T)
  c(list(T = T, W = W), m, cva_ind(m$mu, m$n, W))
}
regiones_B <- function(f) {
  G_ <- nrow(f$A); N <- sum(f$n); kk <- G_ - 1; s <- min(kk, K)
  gam <- kk / (N - G_); th <- 1 + f$lambda[1:s]           # theta_j = 1 + lambda_j/(k-1) con H entre/(k-1)
  xi <- f$Afull[, 1:s, drop = FALSE]
  lapply(1:G_, function(g) {
    n <- f$n[g]
    v <- sapply(1:2, function(l) {
      ex <- sum(sapply(setdiff(1:s, l), function(j)
        th[l] * (th[j] + gam * th[l]) / (gam * (th[j] - th[l])^2) * xi[g, j]^2))
      1 / n + (0.5 * xi[g, l]^2 + ex) / (N - G_)
    })
    cc <- -th[1] * th[2] * (1 + gam) / ((N - G_) * gam * (th[1] - th[2])^2) * xi[g, 1] * xi[g, 2]
    S3 <- t(f$V[, 1:2]) %*% f$cov[g, , ] %*% f$V[, 1:2]
    list(r1 = sqrt(qchisq(nivel, 2) / n),
         S2 = matrix(c(v[1], cc, cc, v[2]), 2),
         S3 = S3, c3 = 2 * (n - 1) / (n - 2) * qf(nivel, 2, n - 2))
  })
}

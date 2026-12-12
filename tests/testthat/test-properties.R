test_that("canonical solution satisfies V'WV = I and the scalar-product property", {
  data(gcb_sim, package = "gcbiplot")
  fit <- gcb(gcb_sim)
  expect_equal(unname(t(fit$V) %*% fit$W %*% fit$V), diag(ncol(fit$W)), tolerance = 1e-10)
  # Proposition 3.4.1: with all dimensions, a_g' c_k = mu_gk - mubar_k
  recon <- fit$Afull %*% t(fit$W %*% fit$V)
  expect_lt(max(abs(recon - sweep(fit$mu, 2, fit$mbar))), 1e-10)
  # structure correlations sum one over dimensions
  expect_equal(unname(rowSums(fit$cos2)), rep(1, ncol(fit$W)), tolerance = 1e-10)
  # projected T is positive semidefinite
  expect_gte(min(eigen(fit$T, only.values = TRUE)$values), 1e-6 - 1e-12)
})

test_that("joint covariance from replicates has the V_i as diagonal blocks", {
  data(gcb_sim, package = "gcbiplot")
  O <- gcbiplot:::group_Omega(gcb_sim, "B")
  K <- gcb_sim$K; idx <- which(gcb_sim$group == "B")
  for (j in seq_along(idx)) {
    cols <- (j - 1) * K + seq_len(K)
    ok <- is.finite(gcb_sim$beta[idx[j], ])
    expect_equal(O[cols, cols][ok, ok], unname(gcb_sim$V[idx[j], , ][ok, ok]), tolerance = 1e-12)
  }
  expect_gte(min(eigen(O, only.values = TRUE)$values), -1e-10)
})

test_that("moment estimator of T is unbiased before the projection (Proposition 3.3.1)", {
  Tt <- matrix(c(0.2, 0.05, 0.05, 0.1), 2)
  est <- replicate(300, {
    x <- sim_two_level(n = c(30, 30, 30), K = 2, T = Tt, seed = sample.int(1e6, 1))
    gcb(x)$T_raw
  })
  expect_equal(unname(apply(est, c(1, 2), mean)), Tt, tolerance = 0.1)
})

test_that("joint and independent error forms coincide when errors are independent", {
  x <- sim_two_level(K = 3, seed = 3)
  Om <- lapply(levels(x$group), function(g) gcbiplot:::group_Omega(x, g))
  names(Om) <- levels(x$group)
  xj <- gcb_data(x$beta, x$V, x$group, Omega = Om)
  a <- gcb(x); b <- gcb(xj, T_errors = "joint", mean_errors = "joint")
  expect_equal(a$T, b$T, tolerance = 1e-12)
  expect_equal(a$mu_cov, b$mu_cov, tolerance = 1e-12)
})

test_that("without measurement error the solution is classical CVA (MASS::lda)", {
  skip_if_not_installed("MASS")
  x <- sim_two_level(n = c(25, 20, 15), K = 3, err_scale = 1e-5, seed = 7,
                     mu = rbind(c(0, 0, 0), c(0.5, 0.2, 0), c(0, 0.6, 0.4)))
  fit <- gcb(x)
  ld <- MASS::lda(x$beta, x$group)
  expect_equal(abs(unname(fit$V[, 1:2])), abs(unname(ld$scaling)), tolerance = 1e-4)
  expect_equal(fit$lambda[1:2], ld$svd^2, tolerance = 1e-4)
})

test_that("subset keeps the joint structure and the jackknife fills empty components", {
  data(gcb_sim, package = "gcbiplot")
  fit <- gcb(gcb_sim)
  # drop the only individuals of group D with z3 identified -> filled with the common mean
  i <- which(gcb_sim$group == "D" & is.finite(gcb_sim$beta[, "z3"]))
  f2 <- gcbiplot:::refit(fit, gcb_sim$beta[-i, ], rows = seq_len(gcb_sim$N)[-i])
  expect_true(f2$missing_components["D", "z3"])
  expect_equal(unname(f2$mu["D", "z3"]), unname(f2$mu0["z3"]))
})

test_that("second stage reproduces the thesis functions (funciones.R)", {
  data(gcb_sim, package = "gcbiplot")
  x <- gcb_data(gcb_sim$beta, gcb_sim$V, gcb_sim$group)          # independent errors, as funciones.R
  fit <- gcb(x)
  ref <- reference_env(x$K)
  f <- ref$ajustar_B(x$beta, unname(x$V), x$group)
  expect_equal(unname(fit$T), unname(f$T), tolerance = 1e-12)
  expect_equal(unname(fit$mu), unname(f$mu), tolerance = 1e-12)
  expect_equal(unname(fit$mu_cov), unname(f$cov), tolerance = 1e-12)
  expect_equal(unname(fit$W), unname(f$W), tolerance = 1e-12)
  expect_equal(fit$lambda, f$lambda, tolerance = 1e-10)
  expect_equal(unname(fit$A), unname(f$A), tolerance = 1e-10)
  expect_equal(unname(fit$C), unname(f$C), tolerance = 1e-10)
  expect_equal(unname(fit$cos2), unname(f$cos2), tolerance = 1e-10)
  expect_equal(unname(fit$mbar), unname(f$mbar), tolerance = 1e-12)
  # regions R1-R3 (regiones_B)
  rg <- gcb_regions(fit, types = c("R1", "R2", "R3"))
  rb <- ref$regiones_B(f)
  for (g in seq_along(rb)) {
    expect_equal(unname(rg$regions$R1[[g]]$S * rg$regions$R1[[g]]$q), diag(rb[[g]]$r1^2, 2), tolerance = 1e-10)
    expect_equal(unname(rg$regions$R2[[g]]$S), unname(rb[[g]]$S2), tolerance = 1e-10)
    expect_equal(unname(rg$regions$R3[[g]]$S), unname(rb[[g]]$S3), tolerance = 1e-10)
    expect_equal(rg$regions$R3[[g]]$q, rb[[g]]$c3, tolerance = 1e-12)
  }
})

test_that("reference equivalence holds on random designs", {
  for (s in 1:5) {
    x <- sim_two_level(K = 4, miss = 0.2, seed = s, mu = matrix(rnorm(16, 0, 0.3), 4))
    fit <- gcb(x); f <- reference_env(4)$ajustar_B(x$beta, unname(x$V), x$group)
    expect_equal(unname(fit$A), unname(f$A), tolerance = 1e-10)
    expect_equal(fit$lambda, f$lambda, tolerance = 1e-10)
  }
})

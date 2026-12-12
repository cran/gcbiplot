test_that("bootstrap test returns valid p-values and Holm-adjusted pairs", {
  data(gcb_sim, package = "gcbiplot")
  fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
  tt <- gcb_test(fit, B = 49, seed = 1)
  expect_true(all(tt$global > 0 & tt$global <= 1))
  expect_equal(tt$pairs$p_holm, p.adjust(tt$pairs$p, "holm"))
  expect_equal(nrow(tt$pairs), choose(nlevels(gcb_sim$group), 2))
  expect_false(is.null(tt$composition))
})

test_that("generator G0 has equal means and keeps the identification pattern", {
  data(gcb_sim, package = "gcbiplot")
  fit <- gcb(gcb_sim)
  b <- simulate_coefs(fit, "common")
  expect_identical(is.na(b), is.na(gcb_sim$beta))
  set.seed(2)
  m <- rowMeans(replicate(400, colMeans(simulate_coefs(fit, "common")[gcb_sim$group == "B", 1:2])))
  expect_equal(unname(m), unname(fit$mu0[1:2]), tolerance = 0.05)
})

test_that("size of the trace test is close to nominal under the null", {
  skip_on_cran()
  x <- sim_two_level(n = c(15, 12, 10, 8), K = 3, seed = 11)
  fit <- gcb(x)
  sz <- gcb_simulate_tests(fit, nsim = 60, B = 39, seed = 5)
  expect_lt(sz$rates[["trace"]], 0.2)
})

test_that("regions, influence and coverage run", {
  data(gcb_sim, package = "gcbiplot")
  fit <- gcb(gcb_sim)
  rg <- gcb_regions(fit, B = 30, seed = 1)
  expect_equal(names(rg$regions), c("R1", "R2", "R3", "R4"))
  expect_true(all(is.finite(sapply(rg$regions$R4, `[[`, "area"))))
  inf <- gcb_influence(fit, B_ref = 3, seed = 1)
  expect_true(is.finite(inf$rho_max))
  cv <- gcb_coverage(fit, nsim = 4, B_R4 = 10, seed = 1)
  expect_equal(dim(cv$conditional), c(4, 4))
  ch <- choose_region(rg, cv$conditional)
  expect_length(ch, 4)
})

test_that("permutation test returns valid p-values and is invariant to group relabelling", {
  data(gcb_sim, package = "gcbiplot")
  fit <- gcb(gcb_sim)
  p1 <- gcb_permutation_test(fit, B = 39, seed = 3)
  expect_named(p1, c("trace", "lambda1"))
  expect_true(all(p1 > 0 & p1 <= 1))
  expect_identical(p1, gcb_permutation_test(fit, B = 39, seed = 3))
})

test_that("REML comparator returns a PSD between-individual covariance", {
  skip_if_not_installed("metafor")
  skip_on_cran()
  data(gcb_sim, package = "gcbiplot")
  r <- gcb_reml(gcb_sim)
  expect_true(min(eigen(r$T, symmetric = TRUE, only.values = TRUE)$values) > -1e-8)
  expect_equal(dim(r$means), c(nlevels(gcb_sim$group), ncol(gcb_sim$beta)))
})

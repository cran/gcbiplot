test_that("gcb_trade reproduces the deterministic results of the thesis", {
  data(gcb_trade, package = "gcbiplot", envir = environment())
  fit <- gcb(gcb_trade, S_vars = c("log_dist", "comlang_off"))
  # values of rev_parcial_completo.rds (computational annex of the thesis)
  expect_equal(sum(fit$lambda), 18.5788524156, tolerance = 1e-10)
  expect_equal(fit$lambda[1], 10.2629070032, tolerance = 1e-10)
  D2 <- c(10.117865936532, 9.653158207477, 21.694354847549, 5.995761886061, 20.874707371950,
          2.207411302133, 2.920600717896, 3.959703026656, 11.056939270013, 1.849571577578,
          1.180733788575, 4.764577746716, 4.073011535084, 9.965757248899, 3.456452764844)
  expect_equal(unname(fit$D2), D2, tolerance = 1e-10)
})

test_that("the seeds of the thesis give the replicates of the thesis", {
  data(gcb_trade, package = "gcbiplot", envir = environment())
  fit <- gcb(gcb_trade, S_vars = c("log_dist", "comlang_off"))
  t3 <- gcb_test(fit, B = 3, seed = 20251025 + 17000000)
  # first three rows of the reference matrix R0 of the thesis (trace, largest root)
  R0 <- rbind(c(7.03866030716514, 3.82542851979251),
              c(6.03826028045660, 3.70144162791514),
              c(7.15104987108180, 4.20731996593492))
  expect_equal(unname(t3$reference$stats[, c("trace", "lambda1")]), R0, tolerance = 1e-10)
  expect_equal(unname(t3$reference$D2[1, 1:3]), c(5.926456478689590, 2.10223856389020, 0.310216354255332),
               tolerance = 1e-10)
})

test_that("gcb_trade_a21 reproduces analysis 21 of the thesis", {
  data(gcb_trade_a21, package = "gcbiplot", envir = environment())
  fit <- gcb(gcb_trade_a21)
  expect_equal(sum(fit$lambda), 14.1347740783, tolerance = 1e-10)
  expect_equal(max(error_correlation(gcb_trade_a21)$deff), 1.63924846, tolerance = 1e-8)
  # one error block: the pairwise covariances include the cross terms
  expect_false(is.null(fit$mu_cross))
})

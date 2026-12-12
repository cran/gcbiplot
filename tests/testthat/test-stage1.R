test_that("first stage recovers individual gravity coefficients", {
  skip_if_not_installed("fixest")
  data(sim_trade, package = "gcbiplot")
  s1 <- gravity_by_individual(sim_trade, "flow", "orig", "dest", "year",
                              frictions = c("ldist", "lang", "fta"), group = "regime",
                              controls = "contig")
  expect_equal(dim(s1$beta), c(18, 3))
  expect_true(all(abs(colMeans(s1$beta, na.rm = TRUE) - c(-1, 0.4, 0.3)) < 0.35))
  bt <- pairs_bootstrap(s1, sim_trade, R = 12, seed = 1)
  expect_equal(dim(bt$replicates[["R1"]]), c(12, 6, 3))
  cnt <- support_counts(sim_trade, "orig", "dest", c("lang", "fta"))
  idn <- identify_d6(s1$beta, bt$V, cnt, binary = c("lang", "fta"), valid = bt$valid, min_valid = 0.5)
  x <- as_gcb_data(s1, bt, idn)
  expect_s3_class(x, "gcb_data")
  expect_false(is.null(x$D))
  expect_s3_class(gcb(x), "gcb")
})

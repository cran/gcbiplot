## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6, fig.height = 5.5)
library(gcbiplot)

## -----------------------------------------------------------------------------
data(gcb_sim)
gcb_sim
fit <- gcb(gcb_sim, S_vars = c("z1", "z2"))
fit

## -----------------------------------------------------------------------------
tt <- gcb_test(fit, B = 199, seed = 1)
tt

## -----------------------------------------------------------------------------
rg <- gcb_regions(fit, B = 199, seed = 1)
rg
plot(fit, rg, region = "R3")

## -----------------------------------------------------------------------------
gcb_influence(fit, B_ref = 20, seed = 1)

## ----eval = FALSE-------------------------------------------------------------
#  gcb_simulate_tests(fit, nsim = 1000, B = 199, generator = "model")
#  gcb_simulate_tests(fit, nsim = 1000, B = 199, generator = "t4-replicate")

## ----eval = requireNamespace("fixest", quietly = TRUE)------------------------
data(sim_trade)
s1 <- gravity_by_individual(sim_trade, flow = "flow", origin = "orig",
                            destination = "dest", year = "year",
                            frictions = c("ldist", "lang", "fta"),
                            group = "regime", controls = "contig")
bt <- pairs_bootstrap(s1, sim_trade, R = 30, seed = 1)   # 199 in applications
cnt <- support_counts(sim_trade, "orig", "dest", binary = c("lang", "fta"))
idn <- identify_d6(s1$beta, bt$V, cnt, binary = c("lang", "fta"))
x <- as_gcb_data(s1, bt, idn)
fit2 <- gcb(x)
fit2

## ----eval = requireNamespace("fixest", quietly = TRUE)------------------------
round(cbind(bootstrap = sqrt(bt$V[, 1, 1]), clustered = sqrt(s1$V[, 1, 1])), 3)[1:6, ]


## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6.5, fig.height = 6)
library(gcbiplot)

## -----------------------------------------------------------------------------
data(gcb_trade)
gcb_trade

## -----------------------------------------------------------------------------
fit <- gcb(gcb_trade, S_vars = c("log_dist", "comlang_off"))
round(fit$lambda, 4)                 # autovalores canónicos
sum(fit$lambda)                      # traza: 18,579 en la tesis
round(fit$mu, 3)                     # medias de régimen
round(fit$stats[c("S", "S_plane")], 4)

## -----------------------------------------------------------------------------
round(fit$D2, 2)

## -----------------------------------------------------------------------------
prueba <- gcb_test(fit, B = 1999, seed = 20251025 + 17000000)
prueba

## -----------------------------------------------------------------------------
subset(prueba$pairs, different, c(pair, D2, p, p_holm))

## -----------------------------------------------------------------------------
k3 <- gcb_test(gcb(select_components(gcb_trade, c("log_dist", "comrelig", "fta_wto"))),
               B = 999, seed = 20251025 + 23000000)
k2 <- gcb_test(gcb(select_components(gcb_trade, c("log_dist", "fta_wto"))),
               B = 999, seed = 20251025 + 23100000)
rbind(K3 = k3$global, K2 = k2$global)

## -----------------------------------------------------------------------------
data(gcb_trade_a21)
fit21 <- gcb(gcb_trade_a21)
sum(fit21$lambda)                                    # 14,135 en la tesis
round(max(error_correlation(gcb_trade_a21)$deff), 2) # efecto de diseño máximo: 1,64

## ----eval = FALSE-------------------------------------------------------------
#  p21 <- gcb_test(fit21, B = 9999, seed = 20251025 + 54000000)
#  p21$global

## -----------------------------------------------------------------------------
plot(fit)


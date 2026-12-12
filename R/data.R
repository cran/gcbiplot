#' Simulated second-stage data
#'
#' Simulated estimates of four components for 46 individuals in four groups
#' (20, 12, 8 and 6 individuals), generated with a two-level model with
#' heterogeneity, heterogeneous measurement error with a common share within
#' each group, and structurally missing components (decision D3). Includes 99
#' bootstrap-like replicates per group, so the joint error covariance is
#' available.
#' @format An [gcb_data()] object.
"gcb_sim"

#' Simulated gravity panel
#'
#' Small panel of bilateral flows for 18 origins in three regimes, 36
#' destinations and four years, with distance, common language, a trade
#' agreement that changes in time and contiguity, used in the examples of the
#' first stage.
#' @format A data frame with columns `orig`, `dest`, `year`, `regime`, `flow`,
#'   `ldist`, `lang`, `fta` and `contig`.
"sim_trade"

#' Gravity coefficients of 115 exporters in six trade regimes
#'
#' Second-stage data of the thesis (Freire-Cadme, 2026): exporter-specific
#' coefficients of a structural gravity model estimated by Poisson
#' pseudo-maximum likelihood, one model per regime, with exporter-year and
#' importer-year fixed effects and contiguity as a common control, on CEPII
#' Gravity V202211 with BACI flows, 2010-2020.
#'
#' The five components are the semi-elasticities of trade with respect to log
#' distance (`log_dist`), common official language (`comlang_off`), colonial
#' link (`comcol`), common religion (`comrelig`) and a WTO-notified trade
#' agreement (`fta_wto`). The groups are six trade regimes: `UE` (European
#' Union, 27 exporters), `ASEAN` (10), `NAEXT` (extended North America, 7),
#' `AfCFTA` (African Continental Free Trade Area, 52), `ASIA_PAC`
#' (Asia-Pacific, 6) and `EMERGE` (regional emerging markets, 13).
#'
#' The error covariance of each exporter is the pairs-bootstrap covariance
#' (199 replicates). Rule D6 is already applied: a coefficient is identified
#' when its bootstrap standard error is below 2 and, for the binary frictions,
#' the exporter has at least five distinct destinations with value one and
#' five with value zero; the other coefficients are `NA`. The deviation
#' matrices of the 199 replicates of each regime (`$D`), in which all the
#' coefficients of the regime are re-estimated together, give the joint error
#' covariance within regimes.
#'
#' @format A [gcb_data()] object with 115 individuals, 5 components and 6
#'   groups.
#' @source Built by `data-raw/gcb_trade.R` from the files of the computational
#'   annex of the thesis (`segunda_etapa_vboot.rds`,
#'   `corpus_operacional.rds` and the replicates of the pairs bootstrap,
#'   script `boot_rep.R`). Primary data: Conte, M., Cotterlaz, P. and Mayer, T.
#'   (2022), The CEPII Gravity database, CEPII Working Paper 2022-05.
#' @references Freire-Cadme, C. (2026). *Biplot canónico y modelo
#'   gravitacional de comercio: regímenes comerciales y exportadores medidos
#'   con error*. Doctoral thesis, Universidad de Salamanca.
#' @examples
#' data(gcb_trade)
#' gcb_trade
#' fit <- gcb(gcb_trade, S_vars = c("log_dist", "comlang_off"))
#' round(fit$lambda, 3)
"gcb_trade"

#' Gravity coefficients with fixed effects common to all exporters
#'
#' Alternative specification of the first stage of the thesis (analysis 21,
#' section 5.13.1): one model for the 115 exporters, with importer-year fixed
#' effects common to all of them instead of one set per regime, so that the
#' errors of the coefficients are correlated across regimes. Same exporters,
#' regimes and frictions as [gcb_trade]; the error covariances and the
#' deviation matrix come from 199 pairs-bootstrap replicates of the whole
#' sample, stored as a single error block (`error_blocks`).
#'
#' @format A [gcb_data()] object with 115 individuals, 5 components, 6 groups
#'   and one error block.
#' @source Built by `data-raw/gcb_trade_a21.R` from the files of the
#'   computational annex of the thesis (script `a21.R`).
#' @examples
#' data(gcb_trade_a21)
#' fit <- gcb(gcb_trade_a21)
#' sum(fit$lambda)
#' max(error_correlation(gcb_trade_a21)$deff)
"gcb_trade_a21"

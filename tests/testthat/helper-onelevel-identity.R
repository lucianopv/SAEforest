# The one-level runs the two-level work must leave byte-identical (frozen at 56c082e by
# fixtures/make_onelevel_identity_reference.R). Each run is seeded and small; what is kept is everything
# a caller reads: the indicators, the MSEs, the bootstrap's error SD and the fitted MERF's parts.
onelevel_identity_runs <- function() {
  keep <- function(fit) {
    m <- fit$MERFmodel
    list(Indicators = fit$Indicators, MSE_Estimates = fit$MSE_Estimates, AdjustedSD = fit$AdjustedSD,
         RanEffSD = m$RanEffSD, ErrorSD = m$ErrorSD, IterationsUsed = m$IterationsUsed,
         OOBresiduals = m$OOBresiduals, LogLik = m$LogLik, model_names = names(m))
  }
  run <- function(...) suppressMessages(suppressWarnings(SAEforest_model(...)))
  d <- tiny_saef_data()
  ds <- tiny_saef_data_with_subunit()
  dl <- d; dl$smp$y_pos <- d$Y - min(d$Y) + 1   # the log runs need Y > 0, and Y must be a sample column
  list(
    point_none = keep(run(Y = d$Y, X = d$X, dName = d$dName, smp_data = d$smp, pop_data = d$pop,
                          meanOnly = FALSE, MSE = "none", num.trees = 30, mtry = 3, seed = 11)),
    mse_none = keep(run(Y = d$Y, X = d$X, dName = d$dName, smp_data = d$smp, pop_data = d$pop,
                        meanOnly = FALSE, MSE = "nonparametric", B = 3, B_adj = 4, num.trees = 30, mtry = 3,
                        select.indicator = c("Mean", "Hcr"), seed = 12)),
    mse_log = keep(run(Y = dl$smp$y_pos, X = dl$X, dName = dl$dName, smp_data = dl$smp, pop_data = dl$pop,
                       meanOnly = FALSE, MSE = "nonparametric", B = 3, B_adj = 4, num.trees = 30, mtry = 3,
                       transformation = "log", select.indicator = c("Mean", "Hcr"), seed = 13)),
    mse_aggregate_to = keep(run(Y = ds$Y, X = ds$X, dName = "subunit", smp_data = ds$smp, pop_data = ds$pop,
                                meanOnly = FALSE, MSE = "nonparametric", B = 3, B_adj = 4, num.trees = 30,
                                mtry = 3, aggregate_to = "district", select.indicator = c("Mean", "Hcr"),
                                seed = 14)),
    merfranger = local({
      set.seed(15)
      m <- MERFranger(Y = d$Y, X = d$X, random = "(1|district)", data = d$smp, num.trees = 30)
      list(names = names(m), RanEffSD = m$RanEffSD, ErrorSD = m$ErrorSD, IterationsUsed = m$IterationsUsed,
           OOBresiduals = m$OOBresiduals)
    })
  )
}

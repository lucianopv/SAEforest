#' Main function for the estimation of domain-level (nonlinear) indicators with MERFs
#'
#' This function enables the use of Mixed Effects Random Forests (MERFs)
#' for applications of Small Area Estimation (SAE). Unit-level survey data on a target and
#' auxiliary covariates is required to produce reliable estimates of various
#' disaggregated economic and inequality indicators. Option \code{meanOnly} saves computational
#' time for users that are only interested in the estimation of domain-specific means using
#' unit-level and aggregated auxiliary data. Predefined indicators include
#' the mean, median, quantiles (\code{10\%, 25\%, 75\% and 90\%}), the head count ratio, the poverty gap,
#' the Gini-coefficient and the quintile share ratio. The MERF algorithm is an algorithmic procedure
#' reminiscent of an EM-algorithm (see Details). Overall, the function serves as a coherent framework
#' for the estimation of point estimates and if requested uncertainty estimates for the indicators.
#' Methodological details are found in Krennmair & Schmid (2022) and Krennmair et al. (2022b).
#' The following examples showcase further potential applications.
#'
#' @param Y Continuous input value of target variable.
#' @param X Matrix or data.frame of predictive covariates.
#' @param dName Character specifying the name of the domain identifier, for which random intercepts
#' are modeled.
#' @param smp_data data.frame of survey sample data including the specified elements of \code{Y} and
#' \code{X}.
#' @param pop_data data.frame of unit-level population covariate data \code{X}. Please note that the
#' column names of predictive covariates must match column names of \code{smp_data}. This holds especially
#' for the name of the domain identifier.
#' @param MSE Character input specifying the type of uncertainty estimates. Available options are:
#' (i) "none" if only point estimates are requested,
#' (ii) "nonparametric" following the MSE bootstrap procedure proposed by Krennmair & Schmid (2022) or by Krennmair et al.
#' (2022a) if \code{aggData = TRUE}.
#' (iii) "wild" only for nonlinear indicators proposed by Krennmair et al. (2022b). Defaults to "none".
#' @param importance Variable importance mode processed by the
#' random forest from \pkg{ranger}. Must be 'none', 'impurity', 'impurity_corrected' or
#' 'permutation'. A concept of variable importance is needed for the production of
#' generic plots \code{\link{plot}}. For the estimation of domain-level means under aggregated
#' covariate  data, variable importance is needed to rank information in the
#' process of finding suitable calibration weights (Krennmair et al., 2022b). For further information regarding
#' measures of importance see \link[ranger]{ranger}.
#' @param initialRandomEffects Numeric value or vector of initial estimates of random effects.
#' Defaults to 0.
#' @param ErrorTolerance Numeric value to monitor the MERF algorithm's convergence. Defaults to 1e-04.
#' @param MaxIterations Numeric value specifying the maximal amount of iterations for the
#' MERF algorithm. Defaults to 25.
#' @param B Number of bootstrap replications for MSE estimation procedures. Defaults to 100.
#' @param var.adjust Logical. If \code{TRUE}, applies the variance bias correction of Krennmair
#' et al. (2026) within the underlying \code{\link{MERFranger}} fits. Defaults to \code{FALSE},
#' which reproduces the original, unadjusted MERF algorithm exactly.
#' @param B_adj Number of bootstrap replications for the adjustment of residual variance proposed
#' by Mendez and Lohr (2001). Only used if \code{var.adjust = TRUE}. Defaults to 100.
#' @param adj_tol Numeric \eqn{\ge 0}. Relative Monte-Carlo standard-error tolerance
#' for the adaptive early-stopping of the residual-variance bias correction when
#' \code{var.adjust = TRUE}. The inner bootstrap fits forests in batches and stops
#' once \code{sd(g)/sqrt(m)/mean(g) < adj_tol} (after at least \code{min(20, B_adj)}
#' forests, capped at \code{B_adj}). \code{adj_tol = 0} (or \code{NULL}) disables early-stopping and
#' always fits the full \code{B_adj} replicates. Defaults to \code{0.05}. Ignored when
#' \code{var.adjust = FALSE}.
#' @param adj_tol_mse Numeric \eqn{\ge 0} or \code{NULL} (the default). A separate,
#' typically looser, \code{adj_tol} used only for the inner bias-correction refits inside
#' the MSE bootstrap (\code{MSE = "wild"} or \code{"nonparametric"} with \code{var.adjust = TRUE}),
#' trading inner precision for MSE speed. If \code{NULL}, resolves to \code{adj_tol}, so the MSE
#' refits use the same inner tolerance as the point estimate and behaviour is unchanged. The
#' point estimate's own inner tolerance always uses \code{adj_tol}, unaffected by this argument.
#' Because the inner Mendez-Lohr constant \code{K} enters each MSE replicate only via a single
#' residual-variance rescaling and is itself averaged over \code{B} replicates, a looser
#' \code{adj_tol_mse} trades a small amount of Monte-Carlo noise in \code{K} per replicate
#' (which washes out on averaging) for substantially fewer inner forest fits.
#' @param mse_tol Numeric \eqn{\ge 0}. Relative Monte-Carlo standard-error tolerance
#' for the adaptive early-stopping of the outer MSE bootstrap (\code{MSE = "wild"} or
#' \code{"nonparametric"}) for non-linear indicators (\code{meanOnly = FALSE}). The bootstrap
#' refits are run in batches and stop once the median (across domains and indicators) relative
#' Monte-Carlo standard error of the running MSE estimate drops below \code{mse_tol} (after at
#' least \code{min(20, B)} replicates, capped at \code{B}). \code{mse_tol = 0} (the default) disables
#' early-stopping and always runs the full \code{B} replicates -- this is the exact, unadjusted
#' dispatch and is byte-identical to previous versions. Currently only affects the non-linear
#' (\code{meanOnly = FALSE}) MSE bootstrap; the mean and aggregated-covariate (\code{aggData = TRUE})
#' MSE bootstraps are unaffected by this argument.
#' @param transformation Character. Either \code{"none"} (default) or \code{"log"}. If \code{"log"},
#' the target variable \code{Y} is log-transformed before fitting the MERF for nonlinear indicators
#' (\code{meanOnly = FALSE}), and back-transformed via \code{exp()} in the smearing and MSE bootstrap
#' steps; non-finite back-transformed values become \code{NA}. Requires strictly positive \code{Y}.
#' @param na.rm Logical. Whether missing values should be removed. Defaults to \code{TRUE}.
#' @param ... Additional parameters are directly passed to the random forest \link[ranger]{ranger}.
#' Most important parameters are for instance \code{mtry} (number of variables to possibly split at
#' in each node), or \code{num.trees} (number of trees). For further details on possible parameters
#' see \link[ranger]{ranger} and the example below.
#' @param threshold Set a custom threshold for indicators, such as the head count ratio. The threshold
#' can be a known numeric value or function of \code{Y}. If the threshold is \code{NULL}, \code{60 \%} of the
#' median of \code{Y} is taken as threshold. Defaults to \code{NULL}.
#' @param custom_indicator A list of additional functions containing the indicators to be
#' calculated. These functions must only depend on the target variable \code{Y} and optionally the
#' \code{threshold}. Defaults to \code{NULL}.
#' @param select.indicator Character. Name(s) of a subset of indicators (e.g. \code{"Hcr"}) to
#' compute, speeding up estimation when only one or a few indicators are needed. Only used if
#' \code{meanOnly = FALSE}. If \code{NULL} (the default), all standard indicators are computed.
#' @param smearing Logical input indicating whether a smearing based approach or a Monte Carlo (MC) version for
#' point estimates should be obtained to estimate (nonlinear) indicators. MC should be used if computational constraints prohibit a
#' smearing approach. For theoretical details see Krennmair et al (2022b). Defaults to \code{TRUE}.
#' @param B_MC Number of bootstrap populations in the MC version for point estimates of (nonlinear) indicators.
#' Defaults to 100.
#' @param aggData Logical input indicating whether aggregated covariate information or unit-level covariate information
#' is used for domain-level means. Defaults to \code{FALSE}, assuming unit-level covariate data.
#' @param popnsize data.frame, comprising information of population size of domains.
#' Only needed if \code{aggData = TRUE} and a MSE is requested. Please note that the name
#' of the domain identifier must match the column name of \code{smp_data}.
#' @param OOsample_obs Number of out-of-sample observations taken from the closest area for potentially unsampled
#' areas. Only needed if \code{aggData = TRUE} with defaults to 25.
#' @param ADDsamp_obs Number of out-of-sample observations taken from the closest area if first iteration for the
#' calculation of calibration weights fails. Only needed if \code{aggData = TRUE} with defaults to 0.
#' @param w_min Minimal number of covariates from which informative weights are calculated.
#' Only needed if \code{aggData = TRUE}. Defaults to 3.
#' @param meanOnly Logical. Calculating domain-level means only. Defaults to \code{TRUE}.
#' @param aggregate_to Character containing the name of a variable from
#' population data used to group unit-level predictions for output. May be
#' coarser than \code{dName} (the original use case) or finer (e.g. a
#' district random effect with output at an individual sub-unit nested
#' within each district) -- every \code{aggregate_to} value must nest
#' within exactly one \code{dName} value; this is validated. Only
#' available if \code{aggData = FALSE}. Defaults to \code{NULL}.
#' @param seed Integer value used to seed R's random number generator once at the very
#' start of the function, enabling reproducibility of the entire pipeline (point estimates
#' and, if requested, the MSE bootstrap). If \code{NULL} (the default), no seed is set.
#' @param cores Integer \eqn{\ge 1}. Number of fork worker processes for the MSE
#' bootstrap and for the non-linear point-estimate smearing loop (Linux/macOS).
#' \code{cores = 1} (the default) runs both serially and is byte-identical to
#' previous versions. \code{cores > 1} parallelizes the MSE bootstrap (results
#' reproducible for a fixed \code{(seed, cores)} but may differ from the serial
#' MSE due to Monte-Carlo noise of the bootstrap) and the point-estimate smearing
#' loop (point estimates are deterministic regardless of \code{cores} -- a
#' parallel run reproduces the serial result exactly, not just approximately).
#' Ignored on Windows (falls back to serial).
#' @param n_smear_residuals Integer or \code{NULL} (the default). If \code{NULL},
#' the smearing point-estimate step uses every sample-level OOB residual, exactly
#' as before. If an integer smaller than the number of available residuals, that
#' many residuals are subsampled once (not re-sampled per domain) and reused for
#' every domain's smearing calculation. This trades a small, quantifiable amount
#' of Monte-Carlo noise in the smearing approximation itself for speed --
#' Duan (1983) smearing does not require using every available residual for a
#' stable empirical distribution, but this is an approximation, unlike every
#' other performance option on this function, and must be chosen deliberately.
#' Ignored (uses all residuals) if greater than or equal to the number available.
#' Only affects point estimates -- the MSE bootstrap (\code{MSE = "wild"} or
#' \code{"nonparametric"}) always uses the full residual pool in every replicate,
#' regardless of this setting, so combining a non-\code{NULL} value here with an
#' MSE request estimates uncertainty for a different (full-residual) estimator
#' than the point estimates actually returned.
#' @param dedup_by Optional character naming a \code{pop_data} column such that
#' every covariate in \code{X} is constant within each of its levels (e.g. a
#' grid-cell id when covariates are cell-level). Population predictions are
#' then computed once per level and expanded -- byte-identical to full-row
#' prediction and validated at entry; the run stops if any covariate varies
#' within a level. Only supported on the unit-level non-linear path. Defaults
#' to \code{NULL} (no deduplication).
#' @param adjust_mse Either \code{"refit"} (default: every MSE bootstrap
#' replicate re-estimates the Mendez-Lohr bias term K with \code{B_adj} inner
#' forests per EM iteration -- the behaviour matching Krennmair et al.'s
#' implementation) or \code{"plugin"} (replicates receive the point fit's
#' per-iteration K values fixed, removing the inner bootstrap from every
#' replicate). Plugin is a computational approximation: the reported MSE no
#' longer propagates K's sampling variability (a second-order term). Requires
#' \code{var.adjust = TRUE} and \code{MSE != "none"}. Note the plugin path
#' consumes no RNG inside the adjustment, so its replicate streams (and hence
#' MSE estimates) differ from refit ones beyond the omitted term alone; seeded
#' runs remain exactly reproducible.
#' @param subdomain \code{NULL} (the default: the one-level MERF, unchanged) or the name of a column of
#' \code{smp_data} and \code{pop_data} whose units nest within \code{dName}'s (for example enumeration areas
#' within districts). The MERF then has two random intercepts, \code{(1|dName) + (1|dName:subdomain)}, and
#' estimates \code{"Mean"} and \code{"Hcr"} at \code{dName} (\code{meanOnly = FALSE} and
#' \code{select.indicator} within \code{c("Mean", "Hcr")} are required). An unsampled subdomain of a sampled
#' domain is predicted with the domain's effect alone, an unsampled domain with neither. With
#' \code{MSE = "nonparametric"} the bootstrap regenerates both effects, keeps the sampled subdomains and draws
#' each one's sampled units within it. Not available with \code{var.adjust}, cross-fitting, \code{MSE = "wild"},
#' \code{smearing = FALSE}, \code{aggData}, \code{aggregate_to}, custom indicators or \code{mse_tol > 0}.
#' \code{MERFmodel$RanEffSD} is the domain's SD and \code{MERFmodel$RanEffSD_sub} the subdomain's; the result
#' gains \code{TwoLevel}: the variance components, EM iterations, cap hits and lme4 convergence warnings of
#' the point fit and of every bootstrap refit, and the bootstrap's pool and fallback counts.
#' @param boot_effects With \code{subdomain} and \code{MSE = "nonparametric"}: \code{"empirical"} (the
#' default) draws the bootstrap's domain and subdomain effects from the forest residuals' domain means and
#' subdomain deviations, each rescaled to its fitted SD (below 20 free subdomain deviations the subdomain
#' effects are drawn from a normal instead, and \code{TwoLevel$fallback} says so); \code{"parametric"} draws
#' both from normals with the fitted SDs. Both keep the empirical household residuals, rescaled to the
#' bias-corrected SD (\code{AdjustedSD}).
#' @param smear With \code{subdomain}: \code{"eb"} (the default) smears each census unit over the residual
#' pool convolved with the conditional variance of its two effects given the sample (twofold empirical Bayes,
#' Marhuenda et al. 2017); \code{"pool"} over the residual pool alone, as the one-level path does.
#'
#' @return An object of class \code{SAEforest} includes point estimates for disaggregated indicators
#' as well as information on the MERF-model. Optionally corresponding MSE estimates are returned.
#' Several generic functions have methods for the returned object of class \code{SAEforest}. For a full
#' list and explanation of components and possibilities for objects of class \code{SAEforest},
#' see \code{\link{SAEforestObject}}.
#'
#' @details
#' MERFs combine advantages of regression forests (such as implicit model-selection
#' and robustness properties) with the ability to model hierarchical dependencies.
#'
#' The MERF algorithm iteratively optimizes two separate steps: a) the random forest function, assuming the
#' random effects term to be correct and b) estimates the random effects part, assuming the OOB-predictions
#' from the forest to be correct. Overall convergence of the algorithm is monitored by log-likelihood of a
#' joint model of both components. For further details see Krennmair and Schmid (2022).
#'
#' Users that are only interested in the estimation of domain-level means should set \code{meanOnly = TRUE}.
#' The MERF requires covariate micro-data. This function, however also
#' allows for the use of aggregated covariate information, by setting \code{aggData = TRUE}. Aggregated
#' covariate information is adaptively incorporated through calibration-weights based on empirical likelihood
#' for the estimation of area-level means. See methodological details in Krennmair et al. (2022a)
#'
#' For the estimation of (nonlinear) poverty indicators and/or quantiles, we need information on the
#' area-specific cumulative distribution function (CDF) of \code{Y}. Krennmair et al. (2022b) propose a smearing
#' approach originated by Duan (1983). Alternatively, Monte-Carlo methods are used to simulate the domain-specific
#' CDF of \code{Y}.
#'
#' For the estimation of the MSE, the bootstrap population is built based on a bias-corrected residual
#' variance as discussed in Krennmair and Schmid (2022). The bootstrap bias correction follows Mendez and Lohr (2011).
#'
#' Note that the \code{MERFmodel} object is a composition of elements from a random forest of class
#' \code{ranger} and a random effects model of class \code{\link[lme4]{merMod}}. Thus, all generic functions are
#' applicable to corresponding objects. For further details on generic functions see \code{\link[ranger]{ranger}}
#' and \code{\link[lme4]{lmer}} as well as the examples below.
#'
#' @references
#' Duan, N. (1983). Smearing Estimate: A Nonparametric Retransformation Method.
#' Journal of the American Statistical Association, 78(383), 605–610.
#'
#' Krennmair, P., & Schmid, T. (2022). Flexible Domain Prediction Using Mixed Effects
#' Random Forests. Journal of Royal Statistical Society: Series C (Applied Statistics) (forthcoming).
#'
#' Krennmair, P., & Würz, N. & Schmid, T. (2022a). Analysing Opportunity Cost of Care Work using
#' Mixed Effects Random Forests under Aggregated Census Data.
#'
#' Krennmair, P., & Schmid, T & Tzavidis, Nikos. (2022b). The Estimation of Poverty Indicators Using
#' Mixed Effects Random Forests. Working Paper.
#'
#' Mendez, G., & Lohr, S. (2011). Estimating residual variance in random forest regression.
#' Computational Statistics & Data Analysis, 55 (11), 2937–2950.
#'
#' @seealso \code{\link{SAEforestObject}}, \code{\link[ranger]{ranger}}, \code{\link[lme4]{lmer}}
#'
#' @examples
#' \donttest{
#' # Loading data
#' data("eusilcA_pop")
#' data("eusilcA_smp")
#'
#' income <- eusilcA_smp$eqIncome
#' X_covar <- eusilcA_smp[,-c(1, 16, 17, 18)]
#'
#' # Example 1:
#' # Calculating point estimates and discussing basic generic functions
#'
#' model1 <- SAEforest_model(Y = income, X = X_covar, dName = "district",
#'                           smp_data = eusilcA_smp, pop_data = eusilcA_pop)
#'
#' # SAEforest generics:
#' summary(model1)
#'
#' # Example 2:
#' # Calculating point + MSE estimates for aggregated covariate data and passing
#' # arguments to the random forest.
#' # Note that B is unrealistically low to improve example speed
#'
#' # remove factor for gender
#' X_covar <- X_covar[,-1]
#' model2 <- SAEforest_model(Y = income, X = X_covar, dName = "district",
#'                           smp_data = eusilcA_smp, pop_data = eusilcA_popAgg,
#'                           MSE = "nonparametric", popnsize = popNsize,B = 5, mtry = 5,
#'                           num.trees = 100, aggData = TRUE)
#'
#' # SAEforest generics:
#' summary(model2)
#' summarize_indicators(model2, MSE = TRUE, CV = TRUE)
#'
#' # Example 3:
#' # Calculating point + MSE estimates and passing arguments to the forest.
#' # Two additional custom indicators and the threshold is defined as a custom function of Y.
#' # Note that B is unrealistically low to improve example speed.
#'
#' model3 <- SAEforest_model(Y = income, X = X_covar, dName = "district", smp_data = eusilcA_smp,
#'                           pop_data = eusilcA_pop, meanOnly = FALSE, MSE = "nonparametric",
#'                           B = 5, mtry = 5, num.trees = 100, threshold = function(Y){0.5 *
#'                           median(Y)}, custom_indicator = list(my_max = function(Y,
#'                           threshold){max(Y)}, mean40 = function(Y, threshold){
#'                           mean(Y[Y<=quantile(Y,0.4)])}), smearing = FALSE)
#'
#' # SAEforest generics:
#' summary(model3)
#' summarize_indicators(model3, MSE = FALSE, CV = TRUE, indicator = c("Gini", "my_max", "mean40"))
#'
#' # Example 4:
#' # Calculating point + MSE estimates with random effect on the district level
#' # while the output is at state level.
#' # Note that B is unrealistically low to improve example speed
#'
#' model4 <- SAEforest_model(Y = income, X = X_covar, dName = "district", smp_data = eusilcA_smp,
#'                           pop_data = eusilcA_pop, meanOnly = FALSE, MSE = "wild", B = 5,
#'                           num.trees = 50, aggregate_to = "state")
#'
#' summary(model4)
#' summarize_indicators(model4, CV = TRUE)
#'}
#'
#' @export

SAEforest_model <- function(Y,
                            X,
                            dName,
                            smp_data,
                            pop_data,
                            MSE = "none",
                            meanOnly = TRUE,
                            aggData = FALSE,
                            smearing = TRUE,
                            popnsize = NULL,
                            importance = "impurity",
                            OOsample_obs = 25,
                            ADDsamp_obs = 0,
                            w_min = 3,
                            B = 100,
                            var.adjust = FALSE,
                            B_adj = 100,
                            adj_tol = 0.05,
                            adj_tol_mse = NULL,
                            mse_tol = 0,
                            B_MC = 100,
                            transformation = c("none", "log"),
                            threshold = NULL,
                            custom_indicator = NULL,
                            initialRandomEffects = 0,
                            ErrorTolerance = 0.0001,
                            MaxIterations = 25,
                            aggregate_to = NULL,
                            na.rm = TRUE,
                            select.indicator = NULL,
                            seed = NULL,
                            cores = 1,
                            worker.threads = 1L,
                            n_smear_residuals = NULL,
                            dedup_by = NULL,
                            adjust_mse = "refit",
                            subdomain = NULL,
                            boot_effects = c("empirical", "parametric"),
                            smear = c("eb", "pool"),
                            ...) {

  # The two-level path's refusals come first, so each names the argument a user set (R/two_level.R).
  if (!is.null(subdomain)) {
    tl_refuse(var.adjust = var.adjust, MSE = MSE, meanOnly = meanOnly, smearing = smearing, aggData = aggData,
              aggregate_to = aggregate_to, select.indicator = select.indicator,
              custom_indicator = custom_indicator, mse_tol = mse_tol, dots = list(...))
  }

  input_checks_model(
    Y = Y, X = X, dName = dName, smp_data = smp_data, pop_data = pop_data,
    MSE = MSE, meanOnly = meanOnly, aggData = aggData, smearing = smearing,
    popnsize = popnsize, importance = importance, OOsample_obs = OOsample_obs,
    ADDsamp_obs = ADDsamp_obs, w_min = w_min, B = B, B_adj = B_adj, adj_tol = adj_tol, adj_tol_mse = adj_tol_mse, mse_tol = mse_tol, cores = cores, B_MC = B_MC,
    threshold = threshold, custom_indicator = custom_indicator,
    initialRandomEffects = initialRandomEffects, ErrorTolerance = ErrorTolerance,
    MaxIterations = MaxIterations, aggregate_to = aggregate_to, na.rm = na.rm
  )

  transformation <- match.arg(transformation, c("none", "log"))

  out_call <- match.call()

  # Point and MSE estimates for domain-level means ------------------------------------------

  smp_data <- as.data.frame(smp_data)
  pop_data <- as.data.frame(pop_data)

  if (!is.null(seed)) set.seed(seed)

  # The two-level MERF (R/two_level.R): only with `subdomain`; without it nothing below changes.
  if (!is.null(subdomain)) {
    boot_effects <- match.arg(boot_effects)
    smear <- match.arg(smear)
    return(SAEforest_twolevel(
      Y = Y, X = X, dName = dName, subdomain = subdomain, smp_data = smp_data, pop_data = pop_data,
      MSE = MSE, importance = importance, initialRandomEffects = initialRandomEffects,
      ErrorTolerance = ErrorTolerance, MaxIterations = MaxIterations, B = B, B_adj = B_adj,
      transformation = transformation, threshold = threshold, na.rm = na.rm,
      select.indicator = select.indicator, out_call = out_call, cores = cores, worker.threads = worker.threads,
      n_smear_residuals = n_smear_residuals, dedup_by = dedup_by, boot_effects = boot_effects, smear = smear,
      ...))
  }

  if (isTRUE(var.adjust) && (isTRUE(meanOnly) || isTRUE(aggData))) {
    warning("'var.adjust = TRUE' only affects non-linear indicators; it is ignored when ",
            "meanOnly = TRUE or aggData = TRUE.")
  }
  if (!identical(transformation, "none") && (isTRUE(meanOnly) || isTRUE(aggData) || isFALSE(smearing))) {
    warning("transformation = '", transformation, "' is only applied on the non-linear ",
            "smearing path; it is ignored for meanOnly/aggData/smearing = FALSE.")
  }
  if (!is.null(dedup_by) && (isTRUE(meanOnly) || isTRUE(aggData))) {
    stop("dedup_by is only supported on the unit-level non-linear path ",
         "(meanOnly = FALSE, aggData = FALSE).")
  }

  adjust_mse <- match.arg(adjust_mse, c("refit", "plugin"))
  if (adjust_mse == "plugin") {
    if (!isTRUE(var.adjust)) {
      stop("adjust_mse = 'plugin' requires var.adjust = TRUE.")
    }
    if (identical(MSE, "none")) {
      stop("adjust_mse = 'plugin' has no effect without MSE estimation ",
           "(MSE = 'none'); leave adjust_mse = 'refit'.")
    }
    if (isTRUE(meanOnly) || isTRUE(aggData)) {
      stop("adjust_mse = 'plugin' is only supported on the unit-level ",
           "non-linear path.")
    }
  }

  if (meanOnly == TRUE || aggData == TRUE) {
    return_obj <- SAEforest_mean(
      Y = Y,
      X = X,
      dName = dName,
      smp_data = smp_data,
      pop_data = pop_data,
      MSE = MSE,
      aggData = aggData,
      popnsize = popnsize,
      OOsample_obs = OOsample_obs,
      ADDsamp_obs = ADDsamp_obs,
      w_min = w_min,
      importance = importance,
      initialRandomEffects = initialRandomEffects,
      ErrorTolerance = ErrorTolerance,
      MaxIterations = MaxIterations,
      B = B,
      B_adj = B_adj,
      aggregate_to = aggregate_to,
      na.rm = na.rm,
      out_call = out_call,
      cores = cores,
      worker.threads = worker.threads,
      ...
    )

    return(return_obj)
  }

  # Point and MSE estimates for domain-level nonlinear indicators and unit-level data -------

  if (meanOnly == FALSE) {
    return_obj <- SAEforest_nonLin(
      Y = Y,
      X = X,
      dName = dName,
      smp_data = smp_data,
      pop_data = pop_data,
      smearing = smearing,
      MSE = MSE,
      importance = importance,
      initialRandomEffects = initialRandomEffects,
      ErrorTolerance = ErrorTolerance,
      MaxIterations = MaxIterations,
      B = B,
      var.adjust = var.adjust,
      B_adj = B_adj,
      adj_tol = adj_tol,
      adj_tol_mse = adj_tol_mse,
      mse_tol = mse_tol,
      B_MC = B_MC,
      transformation = transformation,
      threshold = threshold,
      custom_indicator = custom_indicator,
      aggregate_to = aggregate_to,
      na.rm = na.rm,
      select.indicator = select.indicator,
      out_call = out_call,
      cores = cores,
      worker.threads = worker.threads,
      n_smear_residuals = n_smear_residuals,
      dedup_by = dedup_by,
      adjust_mse = adjust_mse,
      ...
    )

    return(return_obj)
  }
}

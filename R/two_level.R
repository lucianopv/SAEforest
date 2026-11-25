# Two-level MERF: a random intercept for the domain (dName) and one for a subdomain nested in it -----------
#
# y_dlj = f(x_dlj) + u_d + v_dl + e_dlj. The EM is MERFranger's with the random formula
# (1|dName) + (1|dName:subdomain). Prediction is lme4's nested BLUP: an unsampled subdomain of a sampled
# domain gets u_d alone, an unsampled domain 0. The targets (Mean, Hcr) are smeared at the domain, over the
# residual pool alone (smear = "pool": SAEforest's own smear_indicators()) or over the pool convolved with
# N(0, s2), s2 the conditional variance of u_d + v_dl given the sample (smear = "eb"; Marhuenda et al. 2017,
# eqs. 11-13). The MSE bootstrap regenerates both effects (boot_effects = "empirical": pooled residuals,
# rescaled, as in Carpenter, Goldstein and Rasbash 2003; "parametric": sigma * N(0, 1)), keeps the sampled
# subdomains and draws each one's households within it from the bootstrap census. Reached only when
# SAEforest_model() gets `subdomain`: the one-level path never calls this file.

tl_random_formula <- function(dName, subdomain) {
  paste0("(1|", dName, ") + (1|", dName, ":", subdomain, ")")
}

# The (domain, subdomain) key of each row; the unit separator cannot occur in an id.
tl_key <- function(d, l) paste(as.character(d), as.character(l), sep = "\u001f")

# Variance components of a two-level effect model, read by group name (lme4 lists the nested term first).
tl_components <- function(effect_model, dName, subdomain) {
  vc <- as.data.frame(lme4::VarCorr(effect_model))
  one <- function(g) {
    v <- vc$vcov[vc$grp == g]
    if (length(v) != 1L) stop("two-level MERF: no single variance component named '", g, "'", call. = FALSE)
    v
  }
  list(s2u = one(dName), s2v = one(paste0(dName, ":", subdomain)), s2e = one("Residual"))
}

# The census's two-level structure, computed once per census and reused by every fit on it: each row's
# domain and (domain, subdomain) key, one newdata row per pair for the effect model, and each row's pair.
tl_pop_index <- function(pop_data, dName, subdomain) {
  pd <- as.character(pop_data[[dName]])
  pl <- as.character(pop_data[[subdomain]])
  pk <- tl_key(pd, pl)
  first <- !duplicated(pk)
  newdata <- stats::setNames(data.frame(pd[first], pl[first], stringsAsFactors = FALSE), c(dName, subdomain))
  list(pd = pd, pk = pk, pair_key = pk[first], newdata = newdata, pair_of = match(pk, pk[first]))
}

# Conditional variance of u_d + v_dl given the sample, for every census row, at the fitted components
# (exact: Cov(u, v | y) included; never the sum of ranef(condVar = TRUE)'s per-term variances, which
# overstates a sampled subdomain's):
#   sampled subdomain:                     (1 - g_dl)^2 V_d + s2v (1 - g_dl)
#   unsampled subdomain, sampled domain:   V_d + s2v
#   unsampled domain:                      s2u + s2v
# g_dl = n_dl s2v / (s2e + n_dl s2v), a_dl = n_dl / (s2e + n_dl s2v), V_d = s2u / (1 + s2u sum_l a_dl).
tl_cond_var <- function(tl_pop, smp_d, smp_l, s2u, s2v, s2e) {
  sk <- tl_key(smp_d, smp_l)
  tab <- table(sk)
  lk <- names(tab)
  n <- as.numeric(tab)
  ld <- as.character(smp_d)[match(lk, sk)]
  den <- s2e + n * s2v
  g <- n * s2v / den
  sa <- tapply(n / den, ld, sum)
  V <- s2u / (1 + s2u * sa)
  Vd <- as.vector(V[tl_pop$pd])
  Vd[is.na(Vd)] <- s2u
  gl <- g[match(tl_pop$pk, lk)]
  gl[is.na(gl)] <- 0
  as.vector((1 - gl)^2 * Vd + s2v * (1 - gl))
}

# 15-node Gauss-Hermite rule for E f(Z), Z ~ N(0, 1) (Golub-Welsch): nodes t, weights w summing to 1.
tl_gh <- local({
  n <- 15L
  i <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE)
  list(t = e$values * sqrt(2), w = e$vectors[1L, ]^2)
})

# A domain's Mean and Hcr smeared over the residual pool convolved with N(0, cv_j) for each unit j.
# thresh is on the outcome's scale. Untransformed, the mean is the pool smearing's (the N(0, cv) part has
# mean 0); under "log" it is mean(exp(pred + cv/2)) * mean(exp(res)). Hcr counts pool residuals strictly
# below the line, as smear_indicators() does.
tl_smear_eb <- function(preds, cv, res, thresh, select.indicator, transformation) {
  rs <- sort(res)
  n <- as.numeric(length(rs))
  N <- as.numeric(length(preds))
  out <- c(Mean = NA_real_, Hcr = NA_real_)
  if ("Mean" %in% select.indicator) {
    out[["Mean"]] <- if (transformation == "log") mean(exp(preds + cv / 2)) * mean(exp(rs))
                     else mean(preds) + mean(rs)
  }
  if ("Hcr" %in% select.indicator) {
    z <- if (transformation == "log") (if (thresh > 0) log(thresh) else -Inf) else thresh
    s <- sqrt(pmax(cv, 0))
    cnt <- 0
    for (k in seq_along(tl_gh$t)) {
      cnt <- cnt + tl_gh$w[[k]] * sum(as.numeric(findInterval(z - preds - s * tl_gh$t[[k]], rs, left.open = TRUE)))
    }
    out[["Hcr"]] <- cnt / (N * n)
  }
  out[select.indicator]
}

# lme4's convergence warnings (counted per fit by the two-level path and muffled; every other warning,
# ranger's "Unused arguments" among them, still reaches the caller).
tl_is_conv_warning <- function(w) grepl("converge", conditionMessage(w), fixed = TRUE)

# Point estimates of the two-level MERF. Returns list(indicators, unit_model) as point_nonLin() does; the
# unit model carries $TwoLevel (components, iterations, cap hit, lme4 convergence warnings, smearing).
point_nonLin_two <- function(Y, X, dName, subdomain, threshold, smp_data, pop_data,
                             initialRandomEffects = 0, ErrorTolerance = 0.0001, MaxIterations = 25,
                             importance = "none", transformation = c("none", "log"),
                             select.indicator = c("Mean", "Hcr"), smear = c("eb", "pool"),
                             n_smear_residuals = NULL, dedup_by = NULL, tl_pop = NULL, ...) {
  transformation <- match.arg(transformation)
  smear <- match.arg(smear)
  random <- tl_random_formula(dName, subdomain)
  domains <- names(table(pop_data[[dName]]))
  thresh <- get_thresh(Y, threshold = threshold)
  if (transformation == "log" && any(Y <= 0, na.rm = TRUE)) {
    stop("transformation='log' requires strictly positive Y.")
  }
  if (transformation == "log") Y <- log(Y)
  if (is.null(tl_pop)) tl_pop <- tl_pop_index(pop_data, dName, subdomain)

  conv <- 0L
  unit_model <- withCallingHandlers(
    MERFranger(Y = Y, X = X, random = random, data = smp_data,
               initialRandomEffects = initialRandomEffects, ErrorTolerance = ErrorTolerance,
               MaxIterations = MaxIterations, importance = importance, ...),
    warning = function(w) {
      if (tl_is_conv_warning(w)) {
        conv <<- conv + 1L
        invokeRestart("muffleWarning")
      }
    })
  comp <- tl_components(unit_model$EffectModel, dName, subdomain)

  re_pair <- ranef_part_(unit_model$EffectModel, newdata = tl_pop$newdata, allow.new.levels = TRUE)
  unit_preds <- predict_forest_dedup(unit_model$Forest, pop_data, dedup_by) + unname(re_pair)[tl_pop$pair_of]
  cv <- if (smear == "eb") {
    tl_cond_var(tl_pop, smp_data[[dName]], smp_data[[subdomain]], comp$s2u, comp$s2v, comp$s2e)
  }

  res <- unit_model$OOBresiduals
  if (!is.null(n_smear_residuals)) {
    if (!is.numeric(n_smear_residuals) || length(n_smear_residuals) != 1L ||
        is.na(n_smear_residuals) || n_smear_residuals < 1) {
      stop("n_smear_residuals must be a single positive number or NULL.", call. = FALSE)
    }
    if (n_smear_residuals < length(res)) res <- sample(res, size = n_smear_residuals)
  }

  group_idx <- split(seq_along(unit_preds), pop_data[[dName]])
  ind <- do.call(rbind, lapply(domains, function(dd) {
    i <- group_idx[[dd]]
    if (smear == "eb") {
      tl_smear_eb(unit_preds[i], cv[i], res, thresh, select.indicator, transformation)
    } else {
      v <- smear_indicators(unit_preds[i], res, thresh = thresh, custom = NULL,
                            select.indicator = select.indicator, transformation = transformation)
      if (!is.null(names(v))) v <- v[select.indicator]
      stats::setNames(as.numeric(v), select.indicator)
    }
  }))
  indicators_out <- cbind(domains, as.data.frame(ind))
  names(indicators_out)[1] <- dName

  unit_model$TwoLevel <- list(s2u = comp$s2u, s2v = comp$s2v, s2e = comp$s2e,
                              iterations = unit_model$IterationsUsed,
                              cap_hit = unit_model$IterationsUsed >= MaxIterations,
                              conv = conv, smear = smear)
  list(indicators_out, unit_model)
}

# Inputs the two-level path cannot take, refused with the argument a user sets. Called by SAEforest_model()
# only when `subdomain` is given.
tl_refuse <- function(var.adjust, MSE, meanOnly, smearing, aggData, aggregate_to, select.indicator,
                      custom_indicator, mse_tol, dots) {
  no <- function(what) stop("subdomain (the two-level MERF) does not support ", what, ".", call. = FALSE)
  if (isTRUE(var.adjust)) no("var.adjust = TRUE")
  if (identical(dots$re_method, "crossfit")) no("re_method = \"crossfit\"")
  if (identical(MSE, "wild")) no("MSE = \"wild\"; use MSE = \"nonparametric\" with boot_effects")
  if (isTRUE(meanOnly)) no("meanOnly = TRUE; set meanOnly = FALSE")
  if (isFALSE(smearing)) no("smearing = FALSE (the Monte Carlo point path)")
  if (isTRUE(aggData)) no("aggregated covariate data (aggData = TRUE)")
  if (!is.null(aggregate_to)) no("aggregate_to; the estimates are at dName")
  if (is.null(select.indicator) || !all(select.indicator %in% c("Mean", "Hcr")) ||
      anyDuplicated(select.indicator)) no("indicators other than select.indicator in c(\"Mean\", \"Hcr\")")
  if (!is.null(custom_indicator)) no("custom indicators")
  if (isTRUE(mse_tol > 0)) no("mse_tol > 0 (the adaptive MSE stop)")
  invisible(TRUE)
}

# subdomain must name one column of both data sets, each of its units inside one dName unit of the census,
# and every sampled (dName, subdomain) pair must exist in the census.
tl_check_structure <- function(dName, subdomain, smp_data, pop_data) {
  if (!(is.character(subdomain) && length(subdomain) == 1L && !is.na(subdomain) && nzchar(subdomain))) {
    stop("subdomain must be a single column name.", call. = FALSE)
  }
  if (identical(subdomain, dName)) stop("subdomain must differ from dName.", call. = FALSE)
  if (!(subdomain %in% names(smp_data) && subdomain %in% names(pop_data))) {
    stop("subdomain '", subdomain, "' must be a column of both smp_data and pop_data.", call. = FALSE)
  }
  pl <- as.character(pop_data[[subdomain]])
  per <- tapply(as.character(pop_data[[dName]]), pl, function(x) length(unique(x)))
  if (any(per > 1L)) {
    stop("subdomain '", subdomain, "' must nest within dName '", dName, "': ", sum(per > 1L),
         " subdomain unit(s) span several domains in pop_data.", call. = FALSE)
  }
  miss <- setdiff(unique(tl_key(smp_data[[dName]], smp_data[[subdomain]])),
                  unique(tl_key(pop_data[[dName]], pl)))
  if (length(miss)) {
    stop(length(miss), " sampled (dName, subdomain) pair(s) are absent from pop_data.", call. = FALSE)
  }
  invisible(TRUE)
}

# The two-level path of SAEforest_model(): data preparation as SAEforest_nonLin(), the point fit, and with
# MSE = "nonparametric" the household SD's bias correction (adjust_ErrorSD(), once) and the bootstrap.
SAEforest_twolevel <- function(Y, X, dName, subdomain, smp_data, pop_data, MSE = "none", importance = "none",
                               initialRandomEffects = 0, ErrorTolerance = 0.0001, MaxIterations = 25,
                               B = 100, B_adj = 100, transformation = c("none", "log"), threshold = NULL,
                               na.rm = TRUE, select.indicator = c("Mean", "Hcr"), out_call, cores = 1,
                               worker.threads = 1L, n_smear_residuals = NULL, dedup_by = NULL,
                               boot_effects = c("empirical", "parametric"), smear = c("eb", "pool"), ...) {
  transformation <- match.arg(transformation)
  boot_effects <- match.arg(boot_effects)
  smear <- match.arg(smear)

  tl_check_structure(dName, subdomain, smp_data, pop_data)
  if (na.rm == TRUE) {
    comp_smp <- complete.cases(smp_data)
    smp_data <- smp_data[comp_smp, ]
    Y <- Y[comp_smp]
    X <- X[comp_smp, , drop = FALSE]
    pop_data <- pop_data[complete.cases(pop_data[, c(colnames(X), dName, subdomain)]), ]
  }
  smp_data[[subdomain]] <- as.character(smp_data[[subdomain]])
  pop_data[[subdomain]] <- as.character(pop_data[[subdomain]])
  smp_data[[dName]] <- factor(smp_data[[dName]], levels = unique(smp_data[[dName]]))
  pop_data[[dName]] <- factor(pop_data[[dName]], levels = unique(pop_data[[dName]]))
  order_in <- order(smp_data[[dName]])
  smp_data <- smp_data[order_in, ]
  X <- X[order_in, , drop = FALSE]
  Y <- Y[order_in]
  pop_data <- pop_data[order(pop_data[[dName]]), ]
  if (!is.null(dedup_by)) check_dedup_by(pop_data, X, dedup_by)
  tl_pop <- tl_pop_index(pop_data, dName, subdomain)

  pt <- point_nonLin_two(
    Y = Y, X = X, dName = dName, subdomain = subdomain, threshold = threshold, smp_data = smp_data,
    pop_data = pop_data, initialRandomEffects = initialRandomEffects, ErrorTolerance = ErrorTolerance,
    MaxIterations = MaxIterations, importance = importance, transformation = transformation,
    select.indicator = select.indicator, smear = smear, n_smear_residuals = n_smear_residuals,
    dedup_by = dedup_by, tl_pop = tl_pop, ...)
  data_specs <- sae_specs(dName = dName, cns = pop_data, smp = smp_data)
  model <- c(pt[[2]], call = out_call, data_specs = list(data_specs), data = list(smp_data))
  two <- c(pt[[2]]$TwoLevel, list(subdomain = subdomain))

  if (MSE == "none") {
    result <- list(MERFmodel = model, Indicators = sortAlpha(pt[[1]], dName = dName), MSE_Estimates = NULL,
                   AdjustedSD = NULL, TwoLevel = two)
    class(result) <- c("SAEforest_nonLin", "SAEforest")
    return(result)
  }

  Y_model <- if (transformation == "log") log(Y) else Y
  message("Error SD Bootstrap started:")
  adj_SD <- adjust_ErrorSD(Y = Y_model, X = X, smp_data = smp_data, mod = pt[[2]], B = B_adj, ...)
  message(paste("MSE Bootstrap with", B, "rounds started:"))
  mse <- MSE_SAEforest_nonLin_two(
    Y = Y_model, X = X, dName = dName, subdomain = subdomain, threshold = threshold, smp_data = smp_data,
    mod = pt[[2]], ADJsd = adj_SD, pop_data = pop_data, B = B, boot_effects = boot_effects, smear = smear,
    initialRandomEffects = initialRandomEffects, ErrorTolerance = ErrorTolerance,
    MaxIterations = MaxIterations, transformation = transformation, select.indicator = select.indicator,
    cores = cores, worker.threads = worker.threads, dedup_by = dedup_by, tl_pop = tl_pop, ...)
  two <- c(two, attr(mse, "two_level"), list(adjsd = adj_SD))
  attr(mse, "two_level") <- NULL
  result <- list(MERFmodel = model, Indicators = sortAlpha(pt[[1]], dName = dName),
                 MSE_Estimates = sortAlpha(mse, dName = dName), AdjustedSD = adj_SD, TwoLevel = two)
  class(result) <- c("SAEforest_nonLin", "SAEforest")
  result
}

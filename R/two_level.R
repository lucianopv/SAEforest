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

# ---- the MSE bootstrap --------------------------------------------------------------------------------------

# The bootstrap's three pools from the forest's in-sample residuals r = Y - f(x) (as ran_comp builds them):
# domain means; subdomain deviations from the domain mean, from domains with >= 2 sampled subdomains (a lone
# subdomain's deviation is 0 by construction); household residuals from the subdomain mean. Each is centred
# and rescaled (scale_to): u to sqrt(s2u), v to sqrt(s2v), e to ADJsd (adjust_ErrorSD(), as the one-level
# path). n_free = sum over those domains of (k_d - 1), the deviations' free count (they sum to zero within a
# domain).
tl_pools <- function(mod, smp_data, Y, dName, subdomain, ADJsd, s2u, s2v) {
  r <- Y - predict(mod$Forest, smp_data)$predictions
  d <- as.character(smp_data[[dName]])
  k <- tl_key(d, smp_data[[subdomain]])
  rd <- stats::ave(r, d)
  rl <- stats::ave(r, k)
  first_d <- !duplicated(d)
  first_l <- !duplicated(k)
  k_d <- table(d[first_l])
  multi <- names(k_d)[k_d >= 2L]
  dev <- (rl - rd)[first_l][d[first_l] %in% multi]
  list(u = scale_to(rd[first_d], sqrt(s2u)), v = scale_to(dev, sqrt(s2v)), e = scale_to(r - rl, ADJsd),
       n_free = as.integer(sum(k_d[k_d >= 2L] - 1L)))
}

# Element floor(ui * length(pool)) + 1 of a pool for each uniform ui (0 when the pool is empty). Every
# bootstrap round draws the same uniforms and normals whatever the twin or the pools' sizes, so the twins
# run on common random numbers.
tl_pick <- function(pool, ui) {
  if (length(pool)) pool[floor(ui * length(pool)) + 1L] else rep(0, length(ui))
}

# One bootstrap sample's census rows: n_l[i] rows drawn without replacement from rows_by_pair[[i]], the census
# rows of the i-th sampled (domain, subdomain) pair. The sampled subdomains are kept, and each one's sample
# size; one-level SAEforest's sample_select() would draw a domain's n anywhere in the domain instead.
tl_draw_sample <- function(rows_by_pair, n_l) {
  unlist(Map(function(r, n) r[sample.int(length(r), n)], rows_by_pair, n_l), use.names = FALSE)
}

# The two-level MSE bootstrap. Y is on the model scale. Returns the MSE data.frame (domain, then
# select.indicator) with attribute "two_level": the pools' free count, the fallback, zero-SD flags and each
# refit's iterations and lme4 convergence warnings.
MSE_SAEforest_nonLin_two <- function(Y, X, dName, subdomain, threshold, smp_data, mod, ADJsd, pop_data,
                                     B = 100, boot_effects = c("empirical", "parametric"),
                                     smear = c("eb", "pool"), initialRandomEffects = 0,
                                     ErrorTolerance = 0.0001, MaxIterations = 25,
                                     transformation = c("none", "log"), select.indicator = c("Mean", "Hcr"),
                                     cores = 1, worker.threads = 1L, dedup_by = NULL, tl_pop = NULL,
                                     min_free_dev = 20L, ...) {
  boot_effects <- match.arg(boot_effects)
  smear <- match.arg(smear)
  transformation <- match.arg(transformation)
  comp <- tl_components(mod$EffectModel, dName, subdomain)
  su <- sqrt(comp$s2u)
  sv <- sqrt(comp$s2v)
  if (is.null(tl_pop)) tl_pop <- tl_pop_index(pop_data, dName, subdomain)
  P <- tl_pools(mod, smp_data, Y, dName, subdomain, ADJsd, comp$s2u, comp$s2v)
  fallback <- identical(boot_effects, "empirical") && P$n_free < min_free_dev

  fpop <- predict_forest_dedup(mod$Forest, pop_data, dedup_by)
  N <- length(fpop)
  d_idx <- match(tl_pop$pd, unique(tl_pop$pd))
  D <- max(d_idx)
  E <- length(tl_pop$pair_key)

  # the sampled subdomains, their census rows and sample sizes
  sk <- tl_key(smp_data[[dName]], smp_data[[subdomain]])
  n_l <- table(sk)
  rows_by_pair <- split(seq_len(N), tl_pop$pk)[names(n_l)]
  short <- vapply(rows_by_pair, length, 1L) < as.integer(n_l)
  if (any(short)) {
    stop("two-level MSE: ", sum(short), " sampled subdomain(s) have fewer census units than sampled units.",
         call. = FALSE)
  }
  dom <- pop_data[[dName]]
  n_dom <- length(names(table(dom)))

  tau_star <- vector("list", B)
  boots <- vector("list", B)
  for (b in seq_len(B)) {
    uz <- stats::rnorm(D); vz <- stats::rnorm(E)
    ui <- stats::runif(D); vi <- stats::runif(E); ei <- stats::runif(N)
    u <- if (boot_effects == "parametric") su * uz else tl_pick(P$u, ui)
    v <- if (boot_effects == "parametric" || fallback) sv * vz else tl_pick(P$v, vi)
    y <- fpop + u[d_idx] + v[tl_pop$pair_of] + tl_pick(P$e, ei)
    if (transformation == "log") {
      y <- exp(y)
      y[!is.finite(y)] <- NA
    }
    th <- get_thresh(y, threshold = threshold)
    tau_star[[b]] <- matrix(unlist(tapply(y, dom, calc_indicat, threshold = th, custom = NULL,
                                          select.indicator = select.indicator)),
                            nrow = n_dom, byrow = TRUE)
    sel <- tl_draw_sample(rows_by_pair, as.integer(n_l))
    s <- pop_data[sel, , drop = FALSE]
    s$y_star <- y[sel]
    boots[[b]] <- s
  }
  rm(y)

  dots <- force_serial_threads(cores, ..., worker.threads = worker.threads)
  my_estim_f <- function(x) {
    if (cores > 1L) pin_blas_threads()
    p <- do.call(point_nonLin_two, c(list(
      Y = x$y_star, X = x[, colnames(X), drop = FALSE], dName = dName, subdomain = subdomain,
      threshold = threshold, smp_data = x, pop_data = pop_data, initialRandomEffects = initialRandomEffects,
      ErrorTolerance = ErrorTolerance, MaxIterations = MaxIterations, transformation = transformation,
      select.indicator = select.indicator, smear = smear, dedup_by = dedup_by, tl_pop = tl_pop), dots))
    list(ind = as.matrix(p[[1]][, -1, drop = FALSE]), it = p[[2]]$IterationsUsed, conv = p[[2]]$TwoLevel$conv)
  }
  fits <- with_parallel_rng(cores, function(cl) {
    pbapply::pbsapply(boots, my_estim_f, cl = cl, simplify = FALSE)
  })
  sq <- Map(function(f, t) (f$ind - t)^2, fits, tau_star)
  MSE_estimates <- Reduce("+", sq) / length(sq)

  out <- data.frame(labelsInValueOrder(pop_data, dName), MSE_estimates)
  colnames(out) <- c(dName, select.indicator)
  rownames(out) <- NULL
  iters <- vapply(fits, function(f) as.numeric(f$it), 0)
  attr(out, "two_level") <- list(
    boot_effects = boot_effects, B = B, n_free_dev = P$n_free, fallback = fallback,
    zero_sd_u = su == 0, zero_sd_v = sv == 0, iter_boot = iters, cap_boot = sum(iters >= MaxIterations),
    conv_boot = vapply(fits, function(f) as.numeric(f$conv), 0))
  out
}

# The two-level MERF's MSE bootstrap (R/two_level.R): the bootstrap sample, the pools, the twins, the log outcome and
# deduplication. Synthetic toys only (helper-two-level.R).

test_that("tl_draw_sample keeps the sampled EAs and each EA's sample size", {
  set.seed(6)
  rows <- list(a = 1:40, b = 41:80, c = 81:100)
  n <- c(8L, 3L, 20L)
  for (r in 1:5) {
    s <- SAEforest:::tl_draw_sample(rows, n)
    expect_identical(c(sum(s %in% rows$a), sum(s %in% rows$b), sum(s %in% rows$c)), n)
    expect_false(anyDuplicated(s) > 0)
  }
})

test_that("adjust_ErrorSD runs once on the two-level path and its value is the household pool's SD", {
  toy <- tl_toy(seed = 7)
  calls <- 0L
  local_mocked_bindings(adjust_ErrorSD = function(...) {
    calls <<- calls + 1L
    0.4321
  })
  fit <- tl_fit(toy, seed = 7, MSE = "nonparametric", B = 2, B_adj = 3)
  expect_identical(calls, 1L)
  expect_identical(fit$AdjustedSD, 0.4321)
  expect_identical(fit$TwoLevel$adjsd, 0.4321)
  m <- fit$MERFmodel
  P <- SAEforest:::tl_pools(m, m$data, m$data$y, "district", "ea", ADJsd = 0.4321, fit$TwoLevel$s2u,
                            fit$TwoLevel$s2v)
  expect_equal(sd(P$e), 0.4321)
  expect_equal(sd(P$u), sqrt(fit$TwoLevel$s2u))
  expect_equal(sd(P$v), sqrt(fit$TwoLevel$s2v))
  expect_equal(c(mean(P$e), mean(P$u), mean(P$v)), c(0, 0, 0), tolerance = 1e-12)
})

test_that("the twins share the point fit, give finite MSEs and record every refit; the empirical twin falls back below 20", {
  toy <- tl_toy(seed = 8)
  e <- tl_fit(toy, seed = 8, MSE = "nonparametric", B = 3, B_adj = 3, boot_effects = "empirical")
  p <- tl_fit(toy, seed = 8, MSE = "nonparametric", B = 3, B_adj = 3, boot_effects = "parametric")
  expect_identical(e$Indicators, p$Indicators)
  expect_false(identical(e$MSE_Estimates, p$MSE_Estimates))
  for (m in list(e$MSE_Estimates, p$MSE_Estimates)) {
    expect_true(all(is.finite(m$Mean) & m$Mean > 0) && all(is.finite(m$Hcr) & m$Hcr >= 0))
    expect_identical(nrow(m), 30L)                                   # every district, sampled or not
  }
  expect_false(e$TwoLevel$fallback)
  expect_identical(e$TwoLevel$n_free_dev, 48L)                       # 24 districts x (3 - 1)
  expect_length(e$TwoLevel$iter_boot, 3)
  expect_length(e$TwoLevel$conv_boot, 3)
  expect_identical(e$TwoLevel$cap_boot, sum(e$TwoLevel$iter_boot >= 25))
  few <- tl_toy(D = 14, D_s = 10, k = 2, seed = 9)                   # 10 free deviations
  f <- tl_fit(few, seed = 9, MSE = "nonparametric", B = 2, B_adj = 3)
  expect_true(f$TwoLevel$fallback)
  expect_identical(f$TwoLevel$n_free_dev, 10L)
})

test_that("the log outcome runs end to end on the two-level path", {
  toy <- tl_toy(seed = 10, log = TRUE)
  fit <- tl_fit(toy, seed = 10, threshold = exp(1), transformation = "log", MSE = "nonparametric", B = 2,
                B_adj = 3)
  expect_true(all(is.finite(fit$Indicators$Mean) & fit$Indicators$Mean > 0))
  expect_true(all(fit$Indicators$Hcr >= 0 & fit$Indicators$Hcr <= 1))
  expect_true(all(is.finite(fit$MSE_Estimates$Mean)))
})

test_that("dedup_by gives the same two-level estimates and MSEs, whether its groups nest in the EAs or not", {
  # the forest part alone is deduplicated; the effects are added per (district, EA) pair, so the grouping need only
  # hold the covariates constant
  for (span in c(FALSE, TRUE)) {
    toy <- tl_toy(seed = 11)
    pop <- toy$pop
    pop$cell <- if (span) (seq_len(nrow(pop)) - 1L) %% 97L + 1L else ceiling(seq_len(nrow(pop)) / 2)
    if (span) expect_true(any(tapply(pop$ea, pop$cell, function(z) length(unique(z))) > 1L))
    for (v in c("x1", "x2")) pop[[v]] <- stats::ave(pop[[v]], pop$cell, FUN = function(z) z[1])
    smp <- toy$smp
    for (v in c("x1", "x2")) smp[[v]] <- pop[[v]][as.integer(rownames(smp))]
    toy$pop <- pop; toy$smp <- smp; toy$X <- smp[, c("x1", "x2")]
    a <- tl_fit(toy, seed = 11, MSE = "nonparametric", B = 2, B_adj = 3)
    b <- tl_fit(toy, seed = 11, MSE = "nonparametric", B = 2, B_adj = 3, dedup_by = "cell")
    expect_identical(a$Indicators, b$Indicators, label = paste("span", span))
    expect_identical(a$MSE_Estimates, b$MSE_Estimates, label = paste("span", span))
  }
})

test_that("a boundary fit (the district variance estimated at 0) gives finite positive MSEs and is flagged, not raised", {
  # sigma_u^2 = 0 in the truth; lme4 returns exactly 0 in 4 of these 6 pre-declared seeds (a singular fit; the
  # others land near 0). Each boundary fit is checked; at least 2 are required, so another lme4 build that moves a
  # seed off the boundary still tests it, and fewer fails as untestable rather than passing.
  n_boundary <- 0L
  for (s in 1:6) {
    toy <- tl_toy(D = 30, D_s = 24, s2u = 0, seed = 300 + s)
    fit <- tl_fit(toy, seed = s, MSE = "nonparametric", B = 2, B_adj = 3)
    mse <- fit$MSE_Estimates
    expect_true(all(is.finite(mse$Mean) & mse$Mean > 0 & is.finite(mse$Hcr) & mse$Hcr > 0), label = paste("seed", s))
    if (fit$TwoLevel$s2u == 0) {
      n_boundary <- n_boundary + 1L
      expect_true(fit$TwoLevel$zero_sd_u, label = paste("seed", s))
    }
  }
  expect_gte(n_boundary, 2L)
})

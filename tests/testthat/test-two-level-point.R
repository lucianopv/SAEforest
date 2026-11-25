# The two-level MERF's estimator (R/two_level.R): the EM's components, prediction, the EB conditional variance and
# smearing, the point estimates and the refusals. Synthetic toys only (helper-two-level.R).

test_that("the two-level EM recovers both variance components", {
  # Band [0.4, 1.8] x truth for each component: measured over 100 seeds of this toy size (D = 100, 85 sampled,
  # 3 EAs x 8 households each, 50 trees, depth 5), 99 of 100 pass (scratch recovery.R, 2026-11-25; 97 at
  # D = 60, 84 at D = 30). A failure at this seed is real, not noise: do not loosen the band or shop seeds.
  toy <- tl_toy(D = 100, D_s = 85, seed = 1001)
  fit <- tl_fit(toy, seed = 1, num.trees = 50)
  expect_gte(fit$TwoLevel$s2u / 0.10, 0.4)
  expect_lte(fit$TwoLevel$s2u / 0.10, 1.8)
  expect_gte(fit$TwoLevel$s2v / 0.08, 0.4)
  expect_lte(fit$TwoLevel$s2v / 0.08, 1.8)
})

test_that("the two-level path's components are the effect model's, by name, with its EM record", {
  toy <- tl_toy(seed = 2)
  fit <- tl_fit(toy, seed = 2)
  vc <- as.data.frame(lme4::VarCorr(fit$MERFmodel$EffectModel))
  expect_equal(fit$TwoLevel$s2u, vc$vcov[vc$grp == "district"])
  expect_equal(fit$TwoLevel$s2v, vc$vcov[vc$grp == "district:ea"])
  expect_equal(fit$TwoLevel$s2e, vc$vcov[vc$grp == "Residual"])
  expect_equal(fit$TwoLevel$s2u, fit$MERFmodel$RanEffSD^2)
  expect_equal(fit$TwoLevel$s2v, fit$MERFmodel$RanEffSD_sub^2)
  expect_identical(fit$TwoLevel$iterations, fit$MERFmodel$IterationsUsed)
  expect_identical(fit$TwoLevel$cap_hit, fit$MERFmodel$IterationsUsed >= 25)
  expect_true(is.numeric(fit$TwoLevel$conv) && length(fit$TwoLevel$conv) == 1L && fit$TwoLevel$conv >= 0)
  expect_identical(fit$TwoLevel$smear, "eb")
  expect_null(fit$MSE_Estimates)
})

test_that("an unsampled EA of a sampled district gets u_d alone; an unsampled district gets 0", {
  toy <- tl_toy(seed = 4)
  fit <- tl_fit(toy, seed = 4)
  em <- fit$MERFmodel$EffectModel
  re <- lme4::ranef(em)
  idx <- SAEforest:::tl_pop_index(toy$pop, "district", "ea")
  nd <- idx$newdata
  rp <- unname(SAEforest:::ranef_part_(em, newdata = nd, allow.new.levels = TRUE))
  ud <- re$district[as.character(nd$district), 1]
  ud[is.na(ud)] <- 0
  vl <- re$`district:ea`[paste(nd$district, nd$ea, sep = ":"), 1]
  vl[is.na(vl)] <- 0
  expect_equal(rp, ud + vl)
  out_d <- !(nd$district %in% toy$smp$district)
  un_ea <- !out_d & !(nd$ea %in% toy$smp$ea)
  expect_true(any(out_d) && any(un_ea))
  expect_equal(rp[out_d], rep(0, sum(out_d)))
  expect_equal(rp[un_ea], ud[un_ea])
})

test_that("tl_cond_var is the exact posterior variance of u + v for all three kinds of unit", {
  d <- c(1, 1, 1, 2, 2, 3, 3, 4)
  l <- 1:8
  n <- c(5, 3, 0, 4, 6, 0, 0, 0)     # district 1: EAs 1-2 sampled, 3 not; district 2 sampled; 3 and 4 not
  s2u <- 0.3; s2v <- 0.2; s2e <- 0.7
  smp_d <- rep(d, n); smp_l <- rep(l, n)
  idx <- SAEforest:::tl_pop_index(data.frame(district = d, ea = l), "district", "ea")
  got <- SAEforest:::tl_cond_var(idx, smp_d, smp_l, s2u, s2v, s2e)
  # exact: b = (u_1..u_4, v_1..v_8) given y = Z b + e has variance (Z'Z / s2e + G^-1)^-1
  Z <- cbind(outer(smp_d, 1:4, "=="), outer(smp_l, 1:8, "==")) * 1
  S <- solve(crossprod(Z) / s2e + diag(c(rep(1 / s2u, 4), rep(1 / s2v, 8))))
  a <- cbind(outer(d, 1:4, "=="), diag(8)) * 1            # row l picks u_d(l) + v_l
  expect_equal(got, rowSums((a %*% S) * a), tolerance = 1e-10)
  # the sum of the per-term conditional variances (Cov(u, v | y) left out) is not it for a sampled EA
  naive <- diag(S)[d] + diag(S)[4 + l]
  expect_gt(naive[1] / got[1], 1.5)
  expect_equal(got[c(6, 7, 8)], rep(s2u + s2v, 3))
})

test_that("EB smearing with a normal pool gives Phi((z - f - m) / sqrt(s2e + s2)) and the log mean's closed form", {
  s_e <- 0.6
  res <- s_e * stats::qnorm(stats::ppoints(1e4))           # a deterministic normal pool
  f <- c(0.2, -0.1, 0.4)
  cv <- c(0.05, 0.12, 0.3)    # e.g. a sampled EA, an unsampled EA of a sampled district, an unsampled district
  for (j in 1:3) {
    hcr <- SAEforest:::tl_smear_eb(f[j], cv[j], res, thresh = 0.5, select.indicator = "Hcr",
                                   transformation = "none")
    expect_equal(unname(hcr), stats::pnorm((0.5 - f[j]) / sqrt(s_e^2 + cv[j])), tolerance = 1e-3,
                 label = paste("Hcr, unit", j))
    hl <- SAEforest:::tl_smear_eb(f[j], cv[j], res, thresh = exp(0.5), select.indicator = "Hcr",
                                  transformation = "log")
    expect_equal(unname(hl), unname(hcr), tolerance = 1e-12)
    ml <- SAEforest:::tl_smear_eb(f[j], cv[j], res, thresh = 1, select.indicator = "Mean", transformation = "log")
    expect_equal(unname(ml), exp(f[j] + cv[j] / 2 + s_e^2 / 2), tolerance = 1e-3, label = paste("log Mean", j))
  }
  # with no area-part variance the EB smearing is the pool smearing
  p <- SAEforest:::smear_indicators(f, res, thresh = 0.5, select.indicator = c("Mean", "Hcr"))
  e <- SAEforest:::tl_smear_eb(f, rep(0, 3), res, 0.5, c("Mean", "Hcr"), "none")
  expect_equal(unname(e), unname(p), tolerance = 1e-12)
})

test_that("the point estimates are the EB (or pool) smearing of the nested BLUP predictions", {
  toy <- tl_toy(seed = 5)
  fit <- tl_fit(toy, seed = 5)
  m <- fit$MERFmodel
  pop <- toy$pop[order(toy$pop$district), ]
  idx <- SAEforest:::tl_pop_index(pop, "district", "ea")
  pred <- predict(m$Forest, pop)$predictions +
    unname(SAEforest:::ranef_part_(m$EffectModel, newdata = idx$newdata, allow.new.levels = TRUE))[idx$pair_of]
  cv <- SAEforest:::tl_cond_var(idx, m$data$district, m$data$ea, fit$TwoLevel$s2u, fit$TwoLevel$s2v,
                                fit$TwoLevel$s2e)
  for (dd in c("1", "25")) {                                   # a sampled district, an unsampled one
    i <- as.character(pop$district) == dd
    want <- SAEforest:::tl_smear_eb(pred[i], cv[i], m$OOBresiduals, 1, c("Mean", "Hcr"), "none")
    got <- unlist(fit$Indicators[fit$Indicators$district == dd, c("Mean", "Hcr")])
    expect_equal(unname(got), unname(want), tolerance = 1e-12)
  }
  pool <- tl_fit(toy, seed = 5, smear = "pool")
  expect_identical(pool$Indicators$Mean, fit$Indicators$Mean)   # untransformed: the mean is the pool's
  expect_false(isTRUE(all.equal(pool$Indicators$Hcr, fit$Indicators$Hcr)))
})

test_that("the two-level path refuses what it does not cover, naming the argument", {
  toy <- tl_toy(D = 10, D_s = 8, seed = 12)
  refuses <- function(pat, ...) expect_error(tl_fit(toy, ...), pat)
  refuses("var.adjust = TRUE", var.adjust = TRUE)
  refuses("crossfit", re_method = "crossfit")
  refuses("MSE = \"wild\"", MSE = "wild")
  refuses("meanOnly = TRUE", meanOnly = TRUE)
  refuses("smearing = FALSE", smearing = FALSE)
  refuses("aggData", aggData = TRUE)
  refuses("aggregate_to", aggregate_to = "district")
  refuses("indicators other than", select.indicator = c("Mean", "Gini"))
  refuses("indicators other than", select.indicator = NULL)
  refuses("custom indicators", custom_indicator = list(mx = function(Y, threshold) max(Y)))
  refuses("mse_tol", mse_tol = 0.05)
  toy$pop$region <- toy$pop$ea %% 3; toy$smp$region <- toy$smp$ea %% 3
  refuses("must nest within", subdomain = "region")
  refuses("both smp_data and pop_data", subdomain = "nowhere")
})

test_that("district and EA ids typed differently in the sample and the census give the same estimates", {
  # factor in one data set, character or integer in the other: every key goes through as.character()
  toy <- tl_toy(seed = 21)
  a <- tl_fit(toy, seed = 21)
  t2 <- toy
  t2$smp$ea <- factor(t2$smp$ea); t2$smp$district <- as.character(t2$smp$district)
  t2$pop$ea <- as.character(t2$pop$ea); t2$pop$district <- factor(t2$pop$district)
  b <- tl_fit(t2, seed = 21)
  expect_identical(as.character(b$Indicators$district), as.character(a$Indicators$district))
  expect_identical(b$Indicators[, c("Mean", "Hcr")], a$Indicators[, c("Mean", "Hcr")])
})

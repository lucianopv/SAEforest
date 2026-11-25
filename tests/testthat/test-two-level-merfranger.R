# MERFranger with two random-effect terms (the two-level path's (1|d) + (1|d:l)): components by name, refusals.

test_that("RanEffSD is the district SD and RanEffSD_sub the EA SD, whatever order the formula and lme4 give them", {
  toy <- tl_toy(seed = 2)
  for (random in c("(1|district) + (1|district:ea)", "(1|district:ea) + (1|district)")) {
    set.seed(2)
    m <- MERFranger(Y = toy$Y, X = toy$X, random = random, data = toy$smp, num.trees = 30, num.threads = 1)
    vc <- as.data.frame(lme4::VarCorr(m$EffectModel))
    expect_identical(vc$grp[1], "district:ea")          # lme4 lists the nested term first: sdcor[1] would be it
    expect_equal(m$RanEffSD, vc$sdcor[vc$grp == "district"], label = random)
    expect_equal(m$RanEffSD_sub, vc$sdcor[vc$grp == "district:ea"], label = random)
  }
  set.seed(2)
  one <- MERFranger(Y = toy$Y, X = toy$X, random = "(1|district)", data = toy$smp, num.trees = 30, num.threads = 1)
  expect_null(one$RanEffSD_sub)
})

test_that("MERFranger refuses var.adjust and cross-fitting with two random-effect terms", {
  toy <- tl_toy(D = 10, D_s = 8, seed = 3)
  two <- "(1|district) + (1|district:ea)"
  expect_error(MERFranger(Y = toy$Y, X = toy$X, random = two, data = toy$smp, var.adjust = TRUE),
               "var.adjust is not available")
  expect_error(MERFranger(Y = toy$Y, X = toy$X, random = two, data = toy$smp, re_method = "crossfit"),
               "crossfit")
})

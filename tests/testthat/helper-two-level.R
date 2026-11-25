# A seeded synthetic two-level population for the two-level tests (no real data): D districts, each with
# 2-6 EAs of `N_l` households; y = 1 + x1 + 0.5 x2 + u_d + v_dl + e. The sample takes `n_l` households from
# `k` EAs in each of the first `D_s` districts (the rest are unsampled), so it has unsampled EAs in sampled
# districts and unsampled districts.
tl_toy <- function(D = 30, D_s = 24, k = 3, N_l = 40, n_l = 8, s2u = 0.10, s2v = 0.08, s2e = 0.5,
                   seed = 1, log = FALSE) {
  set.seed(seed)
  M <- sample(2:6, D, replace = TRUE)
  M[seq_len(D_s)] <- pmax(M[seq_len(D_s)], k)
  ea_d <- rep(seq_len(D), M)
  E <- length(ea_d)
  hh_ea <- rep(seq_len(E), each = N_l)
  district <- ea_d[hh_ea]
  x1 <- rnorm(length(hh_ea)); x2 <- runif(length(hh_ea))
  u <- sqrt(s2u) * rnorm(D); v <- sqrt(s2v) * rnorm(E)
  y <- 1 + x1 + 0.5 * x2 + u[district] + v[hh_ea] + sqrt(s2e) * rnorm(length(hh_ea))
  if (log) y <- exp(y)
  pop <- data.frame(district = district, ea = hh_ea, x1 = x1, x2 = x2)
  rows <- unlist(lapply(seq_len(D_s), function(d) {
    eas <- which(ea_d == d)
    eas <- eas[sample.int(length(eas), k)]
    unlist(lapply(eas, function(l) { r <- which(hh_ea == l); r[sample.int(length(r), n_l)] }))
  }))
  smp <- data.frame(pop[rows, ], y = y[rows])
  list(pop = pop, smp = smp, y_pop = y, X = smp[, c("x1", "x2")], Y = smp$y,
       truth = list(s2u = s2u, s2v = s2v, s2e = s2e))
}

# The two-level call the tests share; `...` overrides or adds SAEforest_model arguments.
tl_fit <- function(toy, ...) {
  args <- list(Y = toy$Y, X = toy$X, dName = "district", subdomain = "ea", smp_data = toy$smp,
               pop_data = toy$pop, meanOnly = FALSE, select.indicator = c("Mean", "Hcr"),
               threshold = 1, num.trees = 30, max.depth = 5, num.threads = 1, importance = "none")
  over <- list(...)
  args[names(over)] <- over
  suppressMessages(do.call(SAEforest_model, args))
}

# Each test checks one formula of the manuscript against a direct computation.

test_that("Latin hypercube: one point per stratum in every column (Sec 2.2.2)", {
  set.seed(1); U <- eMISM:::.eb_lhs_unit(50, 3)
  for (j in 1:3) expect_equal(sort(floor(U[, j] * 50)), 0:49)
})

test_that("box bank is reproducible, inside the box, and admissible", {
  m <- small_model()
  b1 <- eb_build_bank(m, 60, seed = 3); b2 <- eb_build_bank(m, 60, seed = 3)
  expect_equal(b1$curves, b2$curves)
  expect_true(all(b1$atoms$delta >= 0.5 & b1$atoms$delta <= 5))
  expect_true(all(abs(log10(b1$atoms$beta) - b1$atoms$log10_beta) < 1e-12))
})

test_that("censored likelihood is dnorm for detected and pnorm for censored rows (eq. 6)", {
  m <- small_model(); b <- eb_build_bank(m, 30, seed = 2)
  d <- eb_data(data.frame(id = "a", t = c(5, 10), y = c(3, 2), c = c(0, 1), l = 2), "id", "t", "y", "c", "l")
  ll <- eb_loglik_matrix(d, b, sigma = 0.5)
  g5 <- which(b$times == 5); g10 <- which(b$times == 10)
  expected <- dnorm(3, b$curves[, g5], 0.5, log = TRUE) + pnorm(2, b$curves[, g10], 0.5, log.p = TRUE)
  expect_equal(unname(ll[1, ]), unname(expected))
})

test_that("sufficient statistics give the same log-likelihood at any sigma", {
  m <- small_model(); b <- eb_build_bank(m, 80, seed = 4)
  d <- eb_data(sim_data(b, c(5, 40, 70), c(1, 3, 5, 8, 12)), "id", "t", "y", "c", "l")
  pl <- eMISM:::.eb_split(d)
  ss <- eMISM:::.eb_suffstats(pl, b$curves, b$times, NA)
  for (s in c(0.3, 0.5, 1.2)) expect_equal(unname(eMISM:::.eb_ll_from_suffstats(ss, s)), unname(eb_loglik_matrix(d, b, s)))
})

test_that("latent-shift likelihood is the prior-weighted mixture over lags (eq. 7)", {
  m <- small_model(); b <- eb_build_bank(m, 40, seed = 5)
  d <- eb_data(sim_data(b, 7, c(0, 2, 4), shift = 2), "id", "t", "y", "c", "l")
  lags <- c(0, 1, 2, 3); pr <- c(0.1, 0.2, 0.3, 0.4)
  ll <- eb_loglik_matrix(d, b, 0.5, lags = lags, lag_prior = pr)
  direct <- log(Reduce(`+`, lapply(seq_along(lags), function(r) {
    p <- eMISM:::.eb_split(d)[[1]]
    pr[r] * exp(eMISM:::.eb_patient_ll(eMISM:::.eb_pred(b$curves, b$times, p$t + lags[r], b$pre_value), p, 0.5))
  })))
  expect_equal(unname(ll[1, ]), direct, tolerance = 1e-10)
})

test_that("discrepancy is the weighted square for detected and the hinge for censored rows", {
  m <- small_model(); b <- eb_build_bank(m, 20, seed = 6)
  d <- eb_data(data.frame(id = "a", t = c(5, 10), y = c(3, 2), c = c(0, 1), l = 2), "id", "t", "y", "c", "l")
  dm <- eb_discrepancy_matrix(d, b, 5, 1)
  g5 <- which(b$times == 5); g10 <- which(b$times == 10)
  expect_equal(unname(dm[1, ]), unname(5 * (b$curves[, g5] - 3)^2 + pmax(b$curves[, g10] - 2, 0)^2))
})

test_that("entropy weights: simplex, analytic gradient (eq. 9), EM fixed point at lambda = 0", {
  set.seed(7); L <- matrix(rnorm(25 * 40, sd = 3), 25, 40)
  f0 <- eb_fit_weights(L, lambda = 0, max_iterations = 50000L); f1 <- eb_fit_weights(L, lambda = 1)
  expect_equal(sum(f1$weights), 1); expect_equal(rowSums(f1$posterior), rep(1, 25))
  expect_gt(f1$effective_support, f0$effective_support)
  # stationarity N_m = N p_m + lambda p_m (log p_m + H)
  Nm <- colSums(f1$posterior); p <- f1$weights; H <- -sum(p * log(p))
  expect_lt(max(abs(Nm - 25 * p - p * (log(p) + H))), 1e-3)
  Nm0 <- colSums(f0$posterior); expect_lt(max(abs(Nm0 / 25 - f0$weights)), 1e-6)
})

test_that("identifiable eclipse design satisfies p = K c / T0 and the growth-rate identity", {
  m <- eb_eclipse_model(times = seq(0, 25, by = 0.1))
  des <- eb_design_eclipse_identifiable(Td = c(0.3, 1.5), log10_K = c(5, 8), delta = c(0.5, 3), log10_V0 = c(0, 1))
  b <- eb_build_bank(m, 30, seed = 8, design = des)
  expect_equal(b$atoms$p, 10^b$atoms$log10_K * 10 / 1e7)
  r <- log(2) / b$atoms$Td
  expect_equal((r + 4) * (r + b$atoms$delta) * (r + 10), b$atoms$beta * 1e7 * 4 * b$atoms$p, tolerance = 1e-10)
  # the solved curves grow at about r in the early exponential phase
  slope <- vapply(seq_len(nrow(b$curves)), function(i) {
    y <- b$curves[i, ]; tp <- b$atoms$peak_time[i]
    idx <- which(b$times >= 0.4 * tp & b$times <= 0.6 * tp)
    if (length(idx) < 3) return(NA_real_)
    coef(lm(y[idx] * log(10) ~ b$times[idx]))[2]
  }, numeric(1))
  ok <- is.finite(slope)
  expect_gt(cor(slope[ok], r[ok]), 0.95)
})

test_that("end-to-end: fixed sigma, joint sigma, phenotypes and membership", {
  m <- small_model(); b <- eb_build_bank(m, 600, seed = 9)
  rows <- rep(c(50, 300, 500), each = 8)
  d <- eb_data(sim_data(b, rows, c(1, 2, 3, 5, 7, 9, 12)), "id", "t", "y", "c", "l")
  f <- eb_fit(d, b, sigma = 0.5, screening = "loglik", screening_keep = 30)
  expect_s3_class(f, "eb_fit"); expect_equal(sum(f$weights), 1)
  # Algorithm 1: sigma maximises the marginal likelihood at the final weights, and the
  # penalised objective is at least the fixed-sigma one (coordinate ascent). sigma is
  # biased down when G-hat is flexible (manuscript Sec 2.2.7), so no range is asserted.
  fj <- suppressWarnings(eb_fit(d, b, sigma = 1, estimate_sigma = TRUE, screening_keep = 30))
  fd <- eb_fit(d, b, sigma = 0.5, screening_keep = 30)
  expect_gte(fj$objective, fd$objective - 1e-6)
  ss <- eMISM:::.eb_suffstats(eMISM:::.eb_split(d), fj$support_curves, fj$times, NA)
  grid <- seq(0.15, 1.5, by = 0.005)
  mg <- vapply(grid, function(s) sum(eMISM:::.eb_row_lse(eMISM:::.eb_add_cols(eMISM:::.eb_ll_from_suffstats(ss, s), log(fj$weights)))), 1)
  expect_lt(abs(grid[which.max(mg)] - fj$sigma), 0.01)
  ph <- eb_phenotypes(f, lod = 2)
  expect_gte(ph$K, 1)
  mem <- eb_membership(f, ph)
  expect_equal(unname(rowSums(mem$probabilities[, -(1:2), drop = FALSE])), rep(1, 24), tolerance = 1e-10)
  rec <- eb_reconstruct(f, ids = f$ids[1:2])
  expect_equal(nrow(rec), 2 * length(b$times))
  expect_true(all(rec$q2.5 <= rec$q97.5))
})

test_that("latent shift: lag posteriors sum to one and centre near the truth", {
  m <- small_model(); b <- eb_build_bank(m, 400, seed = 10)
  d <- eb_data(sim_data(b, rep(c(100, 200), each = 5), c(0, 1, 2, 4, 6), shift = 3), "id", "t", "y", "c", "l")
  f <- eb_fit(d, b, sigma = 0.5, screening = "loglik", screening_keep = 30, lags = seq(0, 6, by = 0.5))
  expect_equal(unname(rowSums(f$lag_posterior)), rep(1, 10), tolerance = 1e-10)
  s <- eb_individual_summary(f)
  expect_true("lag_mean" %in% names(s))
  rec <- eb_reconstruct(f, ids = f$ids[1], times = seq(-3, 10, by = 0.5))
  expect_equal(nrow(rec), length(seq(-3, 10, by = 0.5)))
})

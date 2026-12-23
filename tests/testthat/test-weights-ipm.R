# Interior-point weights (default since 0.2.0), BLAS-free fallback and the cached lag likelihood.

rand_ll <- function(n, m, seed, sd = 3) { set.seed(seed); matrix(rnorm(n * m, sd = sd), n, m) }

test_that("interior point reaches the optimum for lambda > 0 (optimality residual, never below the legacy objective)", {
  for (lam in c(0.3, 1, 5)) {
    L <- rand_ll(30, 120, 11)
    f <- eb_fit_weights(L, lambda = lam)
    expect_equal(sum(f$weights), 1, tolerance = 1e-12)
    expect_true(all(f$weights > 0))
    expect_lt(f$certificate, 1e-6)
    expect_gte(f$certificate, -1e-8)
    old <- eb_fit_weights(L, lambda = lam, method = "lbfgs")
    expect_gte(f$objective, old$objective - 1e-8)
    # objective as defined in eq. 8
    J <- sum(eMISM:::.eb_row_lse(eMISM:::.eb_add_cols(L, log(f$weights)))) - lam * sum(f$weights * log(f$weights))
    expect_equal(f$objective, J, tolerance = 1e-10)
  }
})

test_that("interior point solves lambda = 0 (Lindsay gap ~ 0; at least the EM log-likelihood)", {
  L <- rand_ll(25, 80, 12)
  f <- eb_fit_weights(L, lambda = 0)
  expect_lt(f$certificate, 1e-6)
  em <- eb_fit_weights(L, lambda = 0, method = "lbfgs", max_iterations = 50000L)
  expect_gte(f$objective, em$objective - 1e-8)
  expect_lte(sum(f$weights > 1e-6), nrow(L))           # NPMLE support has at most n points (Lindsay 1983)
})

test_that("BLAS-free linear algebra agrees with BLAS, and the BLAS-free solver gives the same weights", {
  set.seed(13); A <- matrix(runif(9 * 40), 9); w <- runif(40); v <- runif(9); S <- diag(9) + tcrossprod(A); b <- runif(9)
  expect_equal(eMISM:::.eb_mv_safe(A, w), as.vector(A %*% w))
  expect_equal(eMISM:::.eb_tmv_safe(A, v), as.vector(crossprod(A, v)))
  expect_equal(eMISM:::.eb_gram_safe(A), tcrossprod(A))
  expect_equal(eMISM:::.eb_chol_solve_safe(S, b), as.vector(solve(S, b)))
  L <- rand_ll(15, 60, 14)
  f1 <- eb_fit_weights(L, lambda = 1)
  old <- options(eMISM.linalg = "safe"); on.exit(options(old))
  f2 <- eb_fit_weights(L, lambda = 1)
  expect_equal(f1$weights, f2$weights, tolerance = 1e-8)
})

test_that("cached lag likelihood equals the direct lag-marginal likelihood at any sigma", {
  m <- small_model(); b <- eb_build_bank(m, 60, seed = 15)
  d <- eb_data(sim_data(b, c(7, 20, 33), c(0, 1, 2, 4, 6, 9), shift = 2, lod = 3), "id", "t", "y", "c", "l")
  pl <- eMISM:::.eb_split(d); lags <- seq(0, 4, by = 0.5); lp <- eMISM:::.eb_lag_logprior(lags, NULL)
  expect_true(any(!d$detected) && any(d$detected))
  cache <- eMISM:::.eb_lag_cache(pl, b$curves, b$times, lags, b$pre_value)
  for (s in c(0.2, 0.7, 1.9)) {
    direct <- do.call(rbind, lapply(pl, function(p) eMISM:::.eb_col_lse(eMISM:::.eb_patient_ll_lags(b$curves, b$times, p, lags, s, b$pre_value) + lp)))
    expect_equal(unname(eMISM:::.eb_ll_from_lag_cache(cache, s, lp)), unname(direct), tolerance = 0)
  }
})

test_that("joint sigma with a latent shift: cached and direct paths give the same fit", {
  m <- small_model(); b <- eb_build_bank(m, 300, seed = 16)
  d <- eb_data(sim_data(b, rep(c(60, 150), each = 4), c(0, 1, 2, 4, 6), shift = 2), "id", "t", "y", "c", "l")
  lags <- seq(0, 4, by = 0.5)
  f1 <- suppressWarnings(eb_fit(d, b, sigma = 0.8, screening_keep = 20, lags = lags, estimate_sigma = TRUE))
  f2 <- suppressWarnings(eb_fit(d, b, sigma = 0.8, screening_keep = 20, lags = lags, estimate_sigma = TRUE, cache_lags = FALSE))
  expect_equal(f1$sigma, f2$sigma, tolerance = 0)
  expect_equal(f1$weights, f2$weights, tolerance = 0)
  expect_equal(f1$weight_method, "ipm")
})

test_that("interior point converges on a very large support (about a million atoms: the step stays on the simplex, the line search is exact)", {
  skip_on_cran()
  set.seed(17); N <- 14; M <- 1e6
  L <- matrix(-rexp(N * M, 1 / 80), N, M); for (i in 1:N) L[i, sample(M, 40)] <- -runif(40, 0, 5)
  f <- eb_fit_weights(L, lambda = 10)
  expect_true(f$converged)
  expect_lt(f$certificate, 1e-6)
  expect_equal(sum(f$weights), 1, tolerance = 1e-12)
})

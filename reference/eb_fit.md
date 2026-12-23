# Fit eMISM (Step 1: population and individual posteriors)

Manuscript Sections 2.2-2.4:

1.  screening: each patient keeps the `screening_keep` (A) bank atoms
    most compatible with their data, by the censor-aware discrepancy
    (`screening = "discrepancy"`, package default, sigma-free) or by the
    censored log-likelihood at `sigma` (`"loglik"`, used in the
    simulations); with a latent shift the discrepancy is minimised over
    the lag grid and the log-likelihood is the lag-marginal (eq. 8);

2.  support: the unique kept atoms; their selection counts initialise
    the weights (p0 ~ c_m + 1e-6);

3.  weights: entropy-regularised NPMLE on the support (eq. 11), by the
    interior-point method (default since 0.2.0; see
    [`eb_fit_weights()`](https://linhdo154.github.io/eMISM/reference/eb_fit_weights.md)),
    optionally with sigma estimated jointly (Algorithm 1). With a latent
    shift and sigma estimated, everything in the lag-marginal likelihood
    that does not depend on sigma (sums of squared residuals of detected
    values and censored margins, per patient x lag x atom) is computed
    once and reused for every sigma the search tries (`cache_lags`); the
    likelihood is identical to the direct computation;

4.  posteriors q_im = p_m L_im / sum_a p_a L_ia; with a shift, the
    posterior over lags is also returned.

## Usage

``` r
eb_fit(
  data,
  bank,
  sigma,
  lambda = 1,
  screening_keep = 200L,
  screening = c("discrepancy", "loglik"),
  w_detected = 5,
  w_censored = 1,
  estimate_sigma = FALSE,
  sigma_bounds = c(0.1, 3),
  lags = NULL,
  lag_prior = NULL,
  cores = 1L,
  tolerance = NULL,
  max_iterations = 5000L,
  weight_method = c("ipm", "lbfgs"),
  cache_lags = TRUE,
  cache_max_gb = 8
)
```

## Arguments

- data:

  an
  [`eb_data()`](https://linhdo154.github.io/eMISM/reference/eb_data.md).

- bank:

  an
  [`eb_build_bank()`](https://linhdo154.github.io/eMISM/reference/eb_build_bank.md).

- sigma:

  residual SD, or the starting value when `estimate_sigma = TRUE`.

- lambda:

  entropy weight (default 1).

- screening_keep:

  atoms kept per patient (A).

- screening:

  `"discrepancy"` or `"loglik"`.

- w_detected, w_censored:

  discrepancy weights (5, 1).

- estimate_sigma:

  estimate sigma jointly (Algorithm 1).

- sigma_bounds:

  search interval for sigma.

- lags:

  optional lag grid (latent time shift, Sections 2.1-2.3); observation
  time t is ODE time t + lag.

- lag_prior:

  optional prior weights over `lags` (default uniform).

- cores:

  forked workers.

- tolerance, max_iterations:

  weight-optimiser controls (`NULL` tolerance: the solver's default).

- weight_method:

  `"ipm"` (interior point, default) or `"lbfgs"` (the 0.1.0 solvers, for
  reproducing old runs).

- cache_lags:

  with `lags` and `estimate_sigma = TRUE`, cache the sigma-free parts of
  the lag likelihood.

- cache_max_gb:

  largest cache (GB) to build; above it the likelihood is recomputed for
  every sigma.

## Value

an `eb_fit`.

## Examples

``` r
model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
                          floor = 1e-5)
design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.1, 5))
bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
                  censored = "censored", lod = "lod")
fit    <- eb_fit(data, bank, sigma = 0.5)
fit
#> <eb_fit> 60 patients; support 400 atoms (12 active, effective 2.6)
#> lambda = 1; sigma = 0.5 (fixed); screening = discrepancy (A = 200); converged = TRUE; 0.1 s
# the effective support is how many bank curves carry the population weight
fit$effective_support
#> [1] 2.551315
```

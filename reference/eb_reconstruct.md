# Individual trajectory reconstruction (manuscript Section 2.3)

The reconstructed trajectory is the posterior mean sum_m q_im f_m(t);
pointwise credible bands are weighted quantiles of the curves `f_m(t)`
under `q_i`. With a latent shift the posterior is over (atom, lag) pairs
and curves are placed on the observation clock, f_m(t + lag).

## Usage

``` r
eb_reconstruct(
  fit,
  ids = fit$ids,
  times = NULL,
  probs = c(0.025, 0.5, 0.975),
  clip = NULL,
  cores = 1L
)
```

## Arguments

- fit:

  an
  [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md).

- ids:

  patient ids (default: all).

- times:

  output times on the observation clock (default: the bank grid, or,
  with a shift, from -max(lags) to the last bank time minus max(lags)).

- probs:

  band quantiles.

- clip:

  optional limit: curves are clipped at max(f, clip) before averaging,
  so that differences below the limit of detection do not count.

- cores:

  forked workers.

## Value

long data frame: id, time, mean, and one column per quantile (q2.5,
...).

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
# posterior mean and 95% band for two people
rec <- eb_reconstruct(fit, ids = fit$ids[1:2])
str(rec, max.level = 1)
#> 'data.frame':    102 obs. of  6 variables:
#>  $ id   : chr  "P001" "P001" "P001" "P001" ...
#>  $ time : num  0 0.5 1 1.5 2 2.5 3 3.5 4 4.5 ...
#>  $ mean : num  -5 -1.759 -1.021 -0.284 0.453 ...
#>  $ q2.5 : num  -5 -1.759 -1.022 -0.285 0.452 ...
#>  $ q50  : num  -5 -1.759 -1.022 -0.285 0.452 ...
#>  $ q97.5: num  -5 -1.759 -1.022 -0.285 0.452 ...
```

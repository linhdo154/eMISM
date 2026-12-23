# Patient-by-atom censored log-likelihood matrix

Detected rows contribute `dnorm(y, f_m(t), sigma, log = TRUE)`, censored
rows `pnorm(lod, f_m(t), sigma, log.p = TRUE)` (manuscript eq. 7). With
`lags`, the latent shift is integrated out under `lag_prior`:
`L_im = sum_r w_r L_i(m, lag_r)` (eq. 8), on the log scale.

## Usage

``` r
eb_loglik_matrix(
  data,
  bank,
  sigma,
  atoms = NULL,
  lags = NULL,
  lag_prior = NULL,
  cores = 1L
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

  residual SD (analysis scale).

- atoms:

  optional row indices of the bank (default: all).

- lags:

  optional numeric grid of candidate shifts (\>= 0).

- lag_prior:

  optional weights over `lags` (default uniform).

- cores:

  forked workers.

## Value

matrix, patients x atoms.

## Examples

``` r
model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
                          floor = 1e-5)
design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.1, 5))
bank   <- eb_build_bank(model, size = 200, seed = 1, design = design)
data   <- eb_data(emism_example$data[emism_example$data$id %in%
                                     unique(emism_example$data$id)[1:5], ],
                  id = "id", time = "time", value = "log10_vl",
                  censored = "censored", lod = "lod")

# one row per person, one column per bank curve; censoring enters through pnorm
loglik <- eb_loglik_matrix(data, bank, sigma = 0.5)
dim(loglik)
#> [1]   5 200
```

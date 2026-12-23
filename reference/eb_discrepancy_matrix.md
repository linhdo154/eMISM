# Censor-aware screening discrepancy matrix (Supplementary Section S4)

`d2_im = sum_det w_D (f_m(t) - y)^2 + sum_cens w_C max(f_m(t) - l, 0)^2`;
with a latent shift it is minimised over the lag grid.

## Usage

``` r
eb_discrepancy_matrix(
  data,
  bank,
  w_detected = 5,
  w_censored = 1,
  lags = NULL,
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

- w_detected, w_censored:

  the weights (default 5, 1).

- lags:

  optional numeric grid of candidate shifts (\>= 0).

- cores:

  forked workers.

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

# the cheap screening distance: detected points count more than censored ones
d <- eb_discrepancy_matrix(data, bank)
dim(d)
#> [1]   5 200
```

# Wrap existing curves as a bank

Use this when the trajectories were solved elsewhere (another solver, a
stochastic model, or a bank saved by an earlier analysis).

## Usage

``` r
eb_bank_from_curves(atoms, curves, times, par_names, pre_value = NA_real_)
```

## Arguments

- atoms:

  data frame of atoms (natural parameters among its columns).

- curves:

  atoms x times matrix on the analysis scale.

- times:

  grid.

- par_names:

  names of the free parameters in `atoms`.

- pre_value:

  analysis-scale value before the ODE start.

## Examples

``` r
# wrap trajectories solved elsewhere as a bank
times  <- seq(0, 10, by = 0.5)
atoms  <- data.frame(k = c(0.2, 0.4, 0.6), C0 = 100)
curves <- t(sapply(atoms$k, function(k) log10(100 * exp(-k * times))))
bank   <- eb_bank_from_curves(atoms, curves, times, par_names = c("k", "C0"))
bank
#> <eb_bank> 3/3 atoms; design imported; 21 grid points on [0, 10]
```

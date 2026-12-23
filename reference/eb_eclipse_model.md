# The target-cell-limited model with an eclipse phase (manuscript eq. 12)

dT = -beta T V; dI1 = beta T V - k I1; dI2 = k I1 - delta I2; dV = p
I2 - c V, with (T, I1, I2, V)(0) = (T0, 0, 0, V0). Free parameters beta,
delta, p, V0.

## Usage

``` r
eb_eclipse_model(
  times = seq(0, 30, by = 0.1),
  k = 4,
  c = 10,
  T0 = 1e+07,
  V0 = NULL,
  E0 = 0,
  params = NULL,
  pre_log10 = -2,
  floor = 1e-06
)
```

## Arguments

- times:

  ODE grid in days.

- k, c, T0:

  fixed constants.

- V0:

  if a number, V0 is fixed at this value and is not a free parameter.

- E0:

  initial number of eclipse-phase cells (I1). `E0 = 1` with `V0 = 0` is
  the Morris et al. (2025) start: one infected, not yet infectious cell
  and no virus.

- params:

  optional
  [`eb_params()`](https://linhdo154.github.io/eMISM/reference/eb_params.md)
  box on the free parameters (for a box design).

- pre_log10:

  analysis-scale value before the ODE start (latent-shift fits).

- floor:

  floor before log10.

## Examples

``` r
model <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
                          floor = 1e-5)
model
#> <eb_model>
#> free:  beta, delta, p
#> fixed: k=4, c=10, T0=8e+07, E0=1, V0=0
#> link:  log10; grid: 51 points on [0, 25]
# beta, delta and p are free; k, c, T0 and E0 are held fixed
curve <- eb_solve(model, c(beta = 5e-8, delta = 1.2, p = 2e3))
plot(model$times, curve, type = "l", xlab = "days", ylab = "log10 viral load")
```

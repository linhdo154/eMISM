# Define an eMISM model

The only place model-specific choices live. Everything downstream (bank,
likelihood, weights, phenotypes) is model-agnostic.

## Usage

``` r
eb_model_spec(
  rhs,
  params,
  init,
  fixed = numeric(0),
  output,
  times,
  link = c("log10", "identity"),
  floor = 1e-06,
  pre_value = NA_real_,
  state_floor = -1e-06,
  solver_control = list(atol = 1e-08, rtol = 1e-06, maxsteps = 1e+05)
)
```

## Arguments

- rhs:

  ODE right-hand side `function(time, state, pars)` returning
  `list(derivatives)`.

- params:

  the free ODE parameters: an
  [`eb_params()`](https://linhdo154.github.io/eMISM/reference/eb_params.md)
  (gives the default box design) or a character vector of names (then a
  design must be supplied to
  [`eb_build_bank()`](https://linhdo154.github.io/eMISM/reference/eb_build_bank.md)).

- init:

  named initial state, or `function(pars)` returning one.

- fixed:

  named numeric constants appended to the parameter vector.

- output:

  name of the observed state, or `function(solution, pars)` returning
  the observable on the natural scale at every grid time.

- times:

  bank time grid (the ODE clock; 0 = ODE start).

- link:

  `"log10"` or `"identity"`: the analysis scale psi (manuscript Section
  2.1).

- floor:

  the observable is floored here before `log10` (epsilon_f).

- pre_value:

  value on the analysis scale used for times before the ODE start,
  needed only with a latent time shift (no process yet).

- state_floor:

  trajectories with any state below this are rejected (manuscript:
  -1e-6).

- solver_control:

  list with `atol`, `rtol`, `maxsteps` for `lsoda`.

## Examples

``` r
# a one-compartment model with first-order elimination
rhs   <- function(time, state, pars) list(-pars[["k"]] * state[[1L]])
pars  <- eb_params(lower = c(k = 0.05, C0 = 10), upper = c(k = 1, C0 = 1000),
                   scale = "log10")
model <- eb_model_spec(rhs = rhs, params = pars,
                       init = function(p) c(C = p[["C0"]]), output = "C",
                       times = seq(0, 10, by = 0.5), link = "log10", floor = 1e-3)
# one trajectory, on the log10 scale the data are modelled on
round(eb_solve(model, c(k = 0.3, C0 = 100)), 3)
#>  [1] 2.000 1.935 1.870 1.805 1.739 1.674 1.609 1.544 1.479 1.414 1.349 1.283
#> [13] 1.218 1.153 1.088 1.023 0.958 0.893 0.827 0.762 0.697
```

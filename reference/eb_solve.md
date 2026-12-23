# Solve one trajectory on the model grid

Returns the observable on the analysis scale, or `NULL` when the solve
fails, a state is not finite, or a state falls below `state_floor`
(Supplementary Section S4).

## Usage

``` r
eb_solve(model, theta, times = model$times)
```

## Arguments

- model:

  an
  [`eb_model_spec()`](https://linhdo154.github.io/eMISM/reference/eb_model_spec.md).

- theta:

  named numeric vector of free parameters (natural scale).

- times:

  optional grid (defaults to the model grid).

## Examples

``` r
# a one-compartment model with first-order elimination
rhs   <- function(time, state, pars) list(-pars[["k"]] * state[[1L]])
pars  <- eb_params(lower = c(k = 0.05, C0 = 10), upper = c(k = 1, C0 = 1000),
                   scale = "log10")
model <- eb_model_spec(rhs = rhs, params = pars,
                       init = function(p) c(C = p[["C0"]]), output = "C",
                       times = seq(0, 10, by = 0.5), link = "log10", floor = 1e-3)
curve <- eb_solve(model, c(k = 0.3, C0 = 100))
plot(model$times, curve, type = "l", xlab = "time", ylab = "log10 concentration")


# a parameter set the solver cannot integrate returns NULL, not an error
is.null(eb_solve(model, c(k = Inf, C0 = 100)))
#> DLSODA-  Warning..Internal T (=R1) and H (=R2) are
#>       such that in the machine, T + H = T on the next step  
#>      (H = step size). Solver will continue anyway.
#> In above message, R1 = 0, R2 = 0
#>  
#> DINTDY-  T (=R1) illegal      
#> In above message, R1 = 0.5
#>  
#>       T not in interval TCUR - HU (= R1) to TCUR (=R2)      
#> In above message, R1 = 0, R2 = 0
#>  
#> DINTDY-  T (=R1) illegal      
#> In above message, R1 = 1
#>  
#>       T not in interval TCUR - HU (= R1) to TCUR (=R2)      
#> In above message, R1 = 0, R2 = 0
#>  
#> DLSODA-  Trouble in DINTDY.  ITASK = I1, TOUT = R1
#> In above message, I1 = 1
#>  
#> In above message, R1 = 1
#>  
#> [1] TRUE
```

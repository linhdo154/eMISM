# Box design: Latin hypercube on the parameter box (manuscript Section 2.4.1)

eta_mk = a_k + u_mk (b_k - a_k) on the sampling scale; theta = eta or
10^eta.

## Usage

``` r
eb_design_box(params)
```

## Arguments

- params:

  an
  [`eb_params()`](https://linhdo154.github.io/eMISM/reference/eb_params.md).

## Examples

``` r
# a one-compartment model with first-order elimination
rhs   <- function(time, state, pars) list(-pars[["k"]] * state[[1L]])
pars  <- eb_params(lower = c(k = 0.05, C0 = 10), upper = c(k = 1, C0 = 1000),
                   scale = "log10")
model <- eb_model_spec(rhs = rhs, params = pars,
                       init = function(p) c(C = p[["C0"]]), output = "C",
                       times = seq(0, 10, by = 0.5), link = "log10", floor = 1e-3)
design <- eb_design_box(pars)
design
#> $type
#> [1] "box"
#> 
#> $dimension
#> [1] 2
#> 
#> $coord_names
#>    k   C0 
#>  "k" "C0" 
#> 
#> $map
#> function (U) 
#> {
#>     eta <- sweep(sweep(U, 2L, b - a, "*"), 2L, a, "+")
#>     colnames(eta) <- coord_names
#>     theta <- eta
#>     theta[, params$scale == "log10"] <- 10^eta[, params$scale == 
#>         "log10"]
#>     colnames(theta) <- params$names
#>     list(theta = as.data.frame(theta), coords = as.data.frame(eta), 
#>         ok = rep(TRUE, nrow(U)))
#> }
#> <bytecode: 0x564e0f036088>
#> <environment: 0x564e0f038130>
#> 
#> $key
#> [1] "box k  0.05    1 linear;C0 10.00 1000 linear"
#> 
#> attr(,"class")
#> [1] "eb_design"
# the design maps the unit cube onto the parameter space
design$map(matrix(c(0.5, 0.5), nrow = 1))
#> $theta
#>       k  C0
#> 1 0.525 505
#> 
#> $coords
#>       k  C0
#> 1 0.525 505
#> 
#> $ok
#> [1] TRUE
#> 
```

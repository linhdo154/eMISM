# Declare the free parameters of an eMISM model (box design)

The box is the product of the parameter intervals (manuscript Section
2.4.1): `[lower_k, upper_k]`; each coordinate is sampled on a
user-chosen scale (linear or log10).

## Usage

``` r
eb_params(lower, upper, scale = NULL)
```

## Arguments

- lower, upper:

  named numeric vectors of bounds on the NATURAL scale.

- scale:

  named character vector, `"linear"` or `"log10"`.

## Value

An `eb_params` list.

## Examples

``` r
# a one-compartment model with first-order elimination
rhs   <- function(time, state, pars) list(-pars[["k"]] * state[[1L]])
pars  <- eb_params(lower = c(k = 0.05, C0 = 10), upper = c(k = 1, C0 = 1000),
                   scale = "log10")
model <- eb_model_spec(rhs = rhs, params = pars,
                       init = function(p) c(C = p[["C0"]]), output = "C",
                       times = seq(0, 10, by = 0.5), link = "log10", floor = 1e-3)
pars
#> $names
#> [1] "k"  "C0"
#> 
#> $lower
#>     k    C0 
#>  0.05 10.00 
#> 
#> $upper
#>    k   C0 
#>    1 1000 
#> 
#> $scale
#>        k       C0 
#> "linear" "linear" 
#> 
#> attr(,"class")
#> [1] "eb_params"
# bounds are searched on the log10 scale, so the bank spans the decades evenly
eb_design_box(pars)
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
#> <bytecode: 0x55d5b0073590>
#> <environment: 0x55d5b2210710>
#> 
#> $key
#> [1] "box k  0.05    1 linear;C0 10.00 1000 linear"
#> 
#> attr(,"class")
#> [1] "eb_design"
```

# Identifiable design for the eclipse model

The hypercube is drawn on the quantities the viral load identifies, not
on the rate constants: doubling time Td (log-uniform), peak capacity
log10 K = log10(p T0 / c), infected-cell death rate delta, and
(optionally) log10 V0. The rate constants follow from the linearisation
at the infection-free state, (r + k)(r + delta)(r + c) = beta T0 k p
with r = ln 2 / Td: p = K c / T0 and beta = (r + k)(r + delta)(r + c) /
(k K c). Every atom therefore has R0 \> 1 by construction.

## Usage

``` r
eb_design_eclipse_identifiable(
  Td = c(0.3, 3),
  log10_K = c(3, 9.5),
  delta = c(0.05, 5),
  log10_V0 = c(0, 3),
  k = 4,
  c = 10,
  T0 = 1e+07
)
```

## Arguments

- Td, log10_K, delta, log10_V0:

  ranges `c(lower, upper)`; `log10_V0 = NULL` when V0 is fixed in the
  model.

- k, c, T0:

  the model constants (must match the model).

## Examples

``` r
# the three coordinates the data identify, rather than (beta, delta, p)
design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.1, 5))
design
#> $type
#> [1] "eclipse_identifiable"
#> 
#> $dimension
#> [1] 4
#> 
#> $coord_names
#> [1] "Td"       "log10_K"  "delta"    "log10_V0"
#> 
#> $map
#> function (U) 
#> {
#>     Tdv <- 10^(log10(Td[1L]) + U[, 1L] * diff(log10(Td)))
#>     lK <- log10_K[1L] + U[, 2L] * diff(log10_K)
#>     dl <- delta[1L] + U[, 3L] * diff(delta)
#>     r <- log(2)/Tdv
#>     K <- 10^lK
#>     p <- K * c/T0
#>     beta <- (r + k) * (r + dl) * (r + c)/(k * K * c)
#>     theta <- data.frame(beta = beta, delta = dl, p = p)
#>     coords <- data.frame(Td = Tdv, log10_K = lK, delta = dl)
#>     if (free_v0) {
#>         lv <- log10_V0[1L] + U[, 4L] * diff(log10_V0)
#>         theta$V0 <- 10^lv
#>         coords$log10_V0 <- lv
#>     }
#>     list(theta = theta, coords = coords, ok = is.finite(beta) & 
#>         beta > 0)
#> }
#> <bytecode: 0x564e0c109c30>
#> <environment: 0x564e0b28aaa8>
#> 
#> $key
#> [1] "eclipse_identifiable 0.08,2,3.5,11.5,0.1,5,0,3,4,10,1e+07"
#> 
#> attr(,"class")
#> [1] "eb_design"
# each row of the unit cube becomes a (beta, delta, p, V0) parameter set
design$map(matrix(c(0.5, 0.5, 0.5, 0.5), nrow = 1))
#> $theta
#>          beta delta        p       V0
#> 1 2.27746e-07  2.55 31.62278 31.62278
#> 
#> $coords
#>    Td log10_K delta log10_V0
#> 1 0.4     7.5  2.55      1.5
#> 
#> $ok
#> [1] TRUE
#> 
```

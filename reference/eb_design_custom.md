# User-supplied design

User-supplied design

## Usage

``` r
eb_design_custom(coord_names, map, key)
```

## Arguments

- coord_names:

  names of the design coordinates.

- map:

  `function(U)` taking an n x d matrix on the unit cube `[0, 1]^d` and
  returning
  `list(theta = data.frame of free ODE parameters, coords = data.frame, ok = logical)`.

- key:

  a string that identifies the design for bank caching.

## Examples

``` r
# search the half-life directly instead of the rate constant
design <- eb_design_custom(
  coord_names = c("log10_halflife", "log10_C0"),
  map = function(U) {
    data.frame(k  = log(2) / 10^(U[, 1L] * 2 - 1),
               C0 = 10^(U[, 2L] * 2 + 1))
  },
  key = "halflife-C0")
design
#> $type
#> [1] "custom"
#> 
#> $dimension
#> [1] 2
#> 
#> $coord_names
#> [1] "log10_halflife" "log10_C0"      
#> 
#> $map
#> function (U) 
#> {
#>     data.frame(k = log(2)/10^(U[, 1L] * 2 - 1), C0 = 10^(U[, 
#>         2L] * 2 + 1))
#> }
#> <environment: 0x564e0916a250>
#> 
#> $key
#> [1] "halflife-C0"
#> 
#> attr(,"class")
#> [1] "eb_design"
design$map(matrix(c(0.5, 0.5), nrow = 1))
#>           k  C0
#> 1 0.6931472 100
```

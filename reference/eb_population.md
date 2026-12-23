# The fitted population G-hat as weighted atoms

The fitted population G-hat as weighted atoms

## Usage

``` r
eb_population(fit, mass = 1 - 1e-05)
```

## Arguments

- fit:

  an
  [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md).

- mass:

  keep the heaviest atoms carrying this share of the weight.

## Value

list with `atoms`, `weights` (renormalised), `curves`.

## Examples

``` r
model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
                          floor = 1e-5)
design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.1, 5))
bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
                  censored = "censored", lod = "lod")
fit    <- eb_fit(data, bank, sigma = 0.5)
pop <- eb_population(fit)
# the atoms carrying the population weight, heaviest first
head(pop$atoms)
#>     atom_id        Td   log10_K     delta  log10_V0         beta            p
#> 290 A000290 1.8244135  8.702568 1.7884937 1.4675606 4.888516e-09 5.041599e+02
#> 88  A000088 1.9583703  5.172311 0.7965525 1.5984572 8.719694e-06 1.487000e-01
#> 178 A000178 1.0508512  6.780893 0.5649584 2.3686552 2.518363e-07 6.038004e+00
#> 294 A000294 1.4860073  7.483552 1.1408815 1.1604448 6.169573e-08 3.044752e+01
#> 188 A000188 0.8496682 11.245333 2.4072482 1.2739330 2.385600e-11 1.759270e+05
#> 345 A000345 0.6451981  8.301485 1.6142051 0.3463636 1.886528e-08 2.002096e+02
#>     peak_value peak_time
#> 290   9.174720       4.5
#> 88    5.785318       6.5
#> 178   7.480356       5.5
#> 294   8.042458       5.0
#> 188  11.693658       3.5
#> 345   8.818604       3.5
head(pop$weights)
#> [1] 0.57009893 0.21021654 0.14745311 0.01823355 0.01769071 0.01588874
```

# Medoid features: peak time and height, onset and end above the limit, duration, area above the limit

Medoid features: peak time and height, onset and end above the limit,
duration, area above the limit

## Usage

``` r
eb_phenotype_features(fit, phenotypes)
```

## Arguments

- fit:

  an
  [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md).

- phenotypes:

  an
  [`eb_phenotypes()`](https://linhdo154.github.io/eMISM/reference/eb_phenotypes.md).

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
ph <- eb_phenotypes(fit, lod = 2.66)
# peak height and timing, and days above the LOD, for each phenotype
eb_phenotype_features(fit, ph)
#>   phenotype population_mass peak_time peak_value onset  end duration
#> 1         1      0.01769054       3.5  11.693658   0.5 12.5     12.0
#> 2         2      0.60421528       4.5   9.174720   1.0 13.0     12.0
#> 3         3      0.14745166       5.5   7.480356   2.5 25.0     22.5
#> 4         4      0.22358302       6.5   5.785318   3.5 15.5     12.0
#>   auc_above_lod         beta     delta            p
#> 1      61.64474 2.385600e-11 2.4072482 1.759270e+05
#> 2      43.79807 4.888516e-09 1.7884937 5.041599e+02
#> 3      58.76198 2.518363e-07 0.5649584 6.038004e+00
#> 4      20.60742 8.719694e-06 0.7965525 1.487000e-01
```

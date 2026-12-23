# Plot the retained heterogeneity curve R(K)

Plot the retained heterogeneity curve R(K)

## Usage

``` r
eb_plot_retention(phenotypes, retention = 0.95)
```

## Arguments

- phenotypes:

  an
  [`eb_phenotypes()`](https://linhdo154.github.io/eMISM/reference/eb_phenotypes.md).

- retention:

  the threshold used to choose K (dotted line).

## Value

a ggplot object.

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
if (requireNamespace("ggplot2", quietly = TRUE)) {
  # where the retained-heterogeneity curve crosses 0.95
  eb_plot_retention(ph)
}
```

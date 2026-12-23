# Plot the fitted population of trajectories

Pointwise weighted quantiles of the fitted population of curves: median,
50% and 95% bands. Optionally overlays the phenotype medoids.

## Usage

``` r
eb_plot_population(
  fit,
  phenotypes = NULL,
  lod = NULL,
  xlim = NULL,
  ylim = c(0, NA)
)
```

## Arguments

- fit:

  an
  [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md).

- phenotypes:

  optional
  [`eb_phenotypes()`](https://linhdo154.github.io/eMISM/reference/eb_phenotypes.md)
  whose medoid curves are drawn.

- lod:

  optional limit of detection (dotted line).

- xlim, ylim:

  optional axis ranges (`ylim` defaults to `c(0, NA)`, since curves are
  floored far below any detection limit).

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
if (requireNamespace("ggplot2", quietly = TRUE)) {
  eb_plot_population(fit, lod = 2.66)
}
```

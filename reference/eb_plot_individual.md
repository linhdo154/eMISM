# Plot individual reconstructions with their data

Posterior mean trajectory and pointwise 95% band for each patient, with
the observations (filled: detected; open triangles: below the limit).

## Usage

``` r
eb_plot_individual(
  fit,
  ids = utils::head(fit$ids, 12L),
  times = NULL,
  truth = NULL,
  lod = NULL,
  ncol = 4L
)
```

## Arguments

- fit:

  an
  [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md).

- ids:

  patient ids to show (default: the first 12).

- times:

  output times (passed to
  [`eb_reconstruct()`](https://linhdo154.github.io/eMISM/reference/eb_reconstruct.md)).

- truth:

  optional data frame with columns `id`, `time`, `value` of true curves
  (simulations), drawn as a dashed black line.

- lod:

  optional limit of detection, drawn as a dotted line.

- ncol:

  facet columns.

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
  eb_plot_individual(fit, ids = fit$ids[1:4], lod = 2.66)
}
```

# Functional phenotypes: the trajectory dendrogram (manuscript Section 2.5)

Retained trajectories K_q: the heaviest atoms carrying `mass` (q,
default 0.99), weights renormalised. Trajectories are clipped at the
limit, f~ = max(f, lod), compared by the trapezoid-weighted L2 distance
and clustered by complete linkage. K is the smallest value with retained
heterogeneity R(K) = 1 - D(K)/D(1) \>= `retention` (r0, default 0.95),
where D(K) is the weighted within-phenotype distortion. Each phenotype
is represented by its weighted medoid, an actual (unclipped) ODE
trajectory. With a latent shift (`align = "peak"`) every trajectory is
aligned at its own peak, s = tau - tau_peak, and compared over the
window `s_window`. Phenotypes are labelled in order of medoid peak time.

## Usage

``` r
eb_phenotypes(
  fit,
  lod,
  mass = 0.99,
  retention = 0.95,
  max_atoms = NULL,
  k_max = 40L,
  align = c("none", "peak"),
  s_window = NULL
)
```

## Arguments

- fit:

  an
  [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md).

- lod:

  the clipping limit l\* (analysis scale).

- mass, retention:

  q and r0.

- max_atoms:

  optional cap on retained atoms (heaviest kept).

- k_max:

  optional cap on K.

- align:

  `"none"` or `"peak"`.

- s_window:

  `c(lower, upper)` of the peak-aligned window (needed for
  `align = "peak"`).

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
# the curves carrying 99% of the weight, clustered into phenotypes
ph <- eb_phenotypes(fit, lod = 2.66)
ph$K
#> [1] 4
head(ph$summary)
#>   phenotype population_mass conditional_mass n_support medoid_support_index
#> 1         1      0.01769054       0.01781631         1                  188
#> 2         2      0.60421528       0.60851107         3                  290
#> 3         3      0.14745166       0.14850000         1                  178
#> 4         4      0.22358302       0.22517263         3                   88
#>   medoid_atom medoid_peak_time medoid_peak_value
#> 1     A000188              3.5         11.693658
#> 2     A000290              4.5          9.174720
#> 3     A000178              5.5          7.480356
#> 4     A000088              6.5          5.785318

# K comes from the 95% retained-heterogeneity rule
head(ph$selection)
#>   K distortion retained_heterogeneity
#> 1 1 23.6353563             0.00000000
#> 2 2 21.8956126             0.07360768
#> 3 3 10.0083448             0.57655198
#> 4 4  0.9906133             0.95808765
```

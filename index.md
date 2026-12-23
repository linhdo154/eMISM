# eMISM

**eMISM** (**E**mpirical-Bayes **M**echan**IS**tic **M**odeling)
estimates individual mechanistic ODE trajectories and their population
distribution from sparse, left-censored longitudinal data. It makes no
parametric assumption about the population distribution.

![eMISM workflow: build a reusable bank of candidate ODE trajectories;
evaluate sparse, irregular and left-censored patient data; estimate
nonparametric population weights; reconstruct individual trajectories;
and summarize population heterogeneity with trajectory
phenotypes.](reference/figures/eMISM-schematic.png)

The eMISM workflow.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("linhdo154/eMISM", build_vignettes = TRUE)
library(eMISM)
```

## Getting started

- [Getting started with
  eMISM](https://linhdo154.github.io/eMISM/articles/eMISM.md): the full
  workflow on a simulated cohort with three kinetic phenotypes, half of
  them sparsely sampled
  ([`vignette("eMISM")`](https://linhdo154.github.io/eMISM/articles/eMISM.md)).
- [Unknown infection
  time](https://linhdo154.github.io/eMISM/articles/infection-time.md):
  time counted from the first positive test, with each person’s lag
  integrated out
  ([`vignette("infection-time")`](https://linhdo154.github.io/eMISM/articles/infection-time.md)).
- [Using your own ODE
  model](https://linhdo154.github.io/eMISM/articles/custom-ode.md):
  declare a scalar-output ODE and bank design
  ([`vignette("custom-ode")`](https://linhdo154.github.io/eMISM/articles/custom-ode.md)).

## Minimal workflow

``` r

library(eMISM)

# data: one row per observation, values on the log10 scale, censoring flag and limit
dat <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
               censored = "censored", lod = "lod")

# model and trajectory bank (solved once, reusable)
model  <- eb_eclipse_model(times = seq(0, 25, by = 0.1), T0 = 8e7, V0 = 0, E0 = 1, floor = 1e-5)
design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.05, 6), log10_V0 = NULL, T0 = 8e7)
bank   <- eb_build_bank(model, size = 6000, seed = 1, design = design, cores = 2)

# population fit; add lags = seq(0, 14, by = 0.25) for an unknown infection time,
# and estimate_sigma = TRUE to estimate the residual SD
fit <- eb_fit(dat, bank, sigma = 0.5)

rec <- eb_reconstruct(fit)                     # individual curves and 95% bands
ph  <- eb_phenotypes(fit, lod = 2.658)         # kinetic phenotypes
mem <- eb_membership(fit, ph)                  # soft membership per patient
eb_plot_population(fit, phenotypes = ph, lod = 2.658)
```

## Main functions

| Step | Functions |
|----|----|
| Model | [`eb_eclipse_model()`](https://linhdo154.github.io/eMISM/reference/eb_eclipse_model.md), [`eb_model_spec()`](https://linhdo154.github.io/eMISM/reference/eb_model_spec.md), [`eb_params()`](https://linhdo154.github.io/eMISM/reference/eb_params.md), [`eb_solve()`](https://linhdo154.github.io/eMISM/reference/eb_solve.md) |
| Bank | [`eb_build_bank()`](https://linhdo154.github.io/eMISM/reference/eb_build_bank.md), [`eb_load_or_build_bank()`](https://linhdo154.github.io/eMISM/reference/eb_load_or_build_bank.md), [`eb_design_box()`](https://linhdo154.github.io/eMISM/reference/eb_design_box.md), [`eb_design_eclipse_identifiable()`](https://linhdo154.github.io/eMISM/reference/eb_design_eclipse_identifiable.md), [`eb_design_custom()`](https://linhdo154.github.io/eMISM/reference/eb_design_custom.md) |
| Data | [`eb_data()`](https://linhdo154.github.io/eMISM/reference/eb_data.md), [`eb_simulate()`](https://linhdo154.github.io/eMISM/reference/eb_simulate.md), `emism_example`, `emism_lag_example` |
| Fit | [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md), [`eb_marginal_loglik()`](https://linhdo154.github.io/eMISM/reference/eb_marginal_loglik.md) |
| Individuals | [`eb_reconstruct()`](https://linhdo154.github.io/eMISM/reference/eb_reconstruct.md), [`eb_individual_summary()`](https://linhdo154.github.io/eMISM/reference/eb_individual_summary.md), [`eb_plot_individual()`](https://linhdo154.github.io/eMISM/reference/eb_plot_individual.md) |
| Population | [`eb_population()`](https://linhdo154.github.io/eMISM/reference/eb_population.md), [`eb_phenotypes()`](https://linhdo154.github.io/eMISM/reference/eb_phenotypes.md), [`eb_membership()`](https://linhdo154.github.io/eMISM/reference/eb_membership.md), [`eb_phenotype_features()`](https://linhdo154.github.io/eMISM/reference/eb_phenotype_features.md), [`eb_plot_population()`](https://linhdo154.github.io/eMISM/reference/eb_plot_population.md), [`eb_plot_retention()`](https://linhdo154.github.io/eMISM/reference/eb_plot_retention.md) |

## Data

The package includes two simulated cohorts, `emism_example` (known
infection time) and `emism_lag_example` (unknown infection time), with
their true parameters.
[`eb_simulate()`](https://linhdo154.github.io/eMISM/reference/eb_simulate.md)
generates cohorts with other phenotypes, sample sizes and sampling
designs. The real cohorts analysed in the paper (NBA SARS-CoV-2
surveillance and an influenza challenge study with CD8+ T-cell
responses) are not redistributed here.

## Citation

``` r

citation("eMISM")
```

Do L, Do D, Rogers B (2026). *A fast and flexible inference framework
for population mechanistic modeling from sparse, censored data.*
Manuscript.

## License

GPL (\>= 3) © Linh Do, Dat Do, Bruce Rogers.

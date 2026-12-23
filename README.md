# eMISM

<!-- badges: start -->
[![R-CMD-check](https://github.com/linhdo154/eMISM/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/linhdo154/eMISM/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/linhdo154/eMISM/actions/workflows/pkgdown.yaml/badge.svg)](https://linhdo154.github.io/eMISM/)
<!-- badges: end -->

**eMISM** (**E**mpirical-Bayes **M**echan**IS**tic **M**odeling) estimates
individual mechanistic ODE trajectories and their population distribution from
sparse, left-censored longitudinal data. It makes no parametric assumption
about the population distribution.

<figure>
  <img src="man/figures/eMISM-schematic.png" width="100%"
    alt="eMISM workflow: build a reusable bank of candidate ODE trajectories; evaluate sparse, irregular and left-censored patient data; estimate nonparametric population weights; reconstruct individual trajectories; and summarize population heterogeneity with trajectory phenotypes.">
  <figcaption>
    The eMISM workflow.
  </figcaption>
</figure>

## Installation

```r
# install.packages("remotes")
remotes::install_github("linhdo154/eMISM", build_vignettes = TRUE)
library(eMISM)
```

## Getting started

* [Getting started with eMISM](articles/eMISM.html):
  the full workflow on a simulated cohort with three kinetic phenotypes, half
  of them sparsely sampled (`vignette("eMISM")`).
* [Unknown infection time](articles/infection-time.html):
  time counted from the first positive test, with each person's lag integrated
  out (`vignette("infection-time")`).
* [Using your own ODE model](articles/custom-ode.html):
  declare a scalar-output ODE and bank design (`vignette("custom-ode")`).

## Minimal workflow

```r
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
|---|---|
| Model | `eb_eclipse_model()`, `eb_model_spec()`, `eb_params()`, `eb_solve()` |
| Bank | `eb_build_bank()`, `eb_load_or_build_bank()`, `eb_design_box()`, `eb_design_eclipse_identifiable()`, `eb_design_custom()` |
| Data | `eb_data()`, `eb_simulate()`, `emism_example`, `emism_lag_example` |
| Fit | `eb_fit()`, `eb_marginal_loglik()` |
| Individuals | `eb_reconstruct()`, `eb_individual_summary()`, `eb_plot_individual()` |
| Population | `eb_population()`, `eb_phenotypes()`, `eb_membership()`, `eb_phenotype_features()`, `eb_plot_population()`, `eb_plot_retention()` |

## Data

The package includes two simulated cohorts, `emism_example` (known infection
time) and `emism_lag_example` (unknown infection time), with their true
parameters. `eb_simulate()` generates cohorts with other phenotypes, sample
sizes and sampling designs. The real cohorts analysed in the paper (NBA
SARS-CoV-2 surveillance and an influenza challenge study with CD8+ T-cell
responses) are not redistributed here.

## Citation

```r
citation("eMISM")
```

Do L, Do D, Rogers B (2026). *A fast and flexible inference framework for
population mechanistic modeling from sparse, censored data.* Manuscript.

## License

GPL (>= 3) © Linh Do, Dat Do, Bruce Rogers.

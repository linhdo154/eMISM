# Getting started with eMISM

eMISM (**E**mpirical-Bayes **M**echan**IS**tic **M**odeling) estimates
individual mechanistic ODE trajectories and their population
distribution from sparse, left-censored data. It makes no parametric
assumption about the population distribution. Instead it:

1.  solves a large **bank** of complete ODE trajectories once;
2.  keeps the bank curves most compatible with each patient’s data;
3.  estimates **population weights** on those curves by maximising a
    censored marginal likelihood with an entropy penalty;
4.  reconstructs each patient’s trajectory from their **posterior**,
    borrowing strength across patients;
5.  summarises the fitted population into **kinetic phenotypes**.

This vignette runs the workflow on a simulated cohort with known truth.

``` r

library(eMISM)
library(ggplot2)
cores <- 2L   # forked workers on macOS/Linux; ignored on Windows
```

## 1. The data

`emism_example` contains 60 people from three kinetic phenotypes: an
early, very high peak; a later, lower peak; and prolonged shedding. Half
have only 1-3 measurements. Values below 2.658 log10 copies/mL are
censored.

``` r

ex <- emism_example
head(ex$data)
#>     id time log10_vl censored   lod  group
#> 1 P001    2    2.658        1 2.658 sparse
#> 2 P001   10    4.076        0 2.658 sparse
#> 3 P001   11    4.389        0 2.658 sparse
#> 4 P002    2    2.658        1 2.658  dense
#> 5 P002    4    2.658        1 2.658  dense
#> 6 P002    6    6.138        0 2.658  dense
table(phenotype = ex$truth$phenotype, group = ex$truth$group)
#>          group
#> phenotype dense sparse
#>         1    19     17
#>         2     7      8
#>         3     4      5
```

[`eb_data()`](https://linhdo154.github.io/eMISM/reference/eb_data.md)
standardizes a long-format data frame. Supply the columns for patient
id, time, value on the analysis scale, censoring flag and limit.

``` r

dat <- eb_data(ex$data, id = "id", time = "time", value = "log10_vl",
               censored = "censored", lod = "lod")
```

``` r

ggplot(ex$data, aes(time, log10_vl, group = id, colour = group)) +
  geom_line(alpha = 0.4) + geom_point(aes(shape = factor(censored)), size = 1.2) +
  geom_hline(yintercept = 2.658, linetype = "dotted") +
  scale_shape_manual(values = c(`0` = 16, `1` = 6), labels = c("detected", "below LOD"), name = NULL) +
  theme_bw() + labs(x = "Days since infection", y = "log10 viral load", colour = NULL)
```

![](eMISM_files/figure-html/plot-data-1.png)

## 2. The model

We use the target-cell-limited model with an eclipse phase,

``` math
\dot T = -\beta T V,\quad \dot I_1 = \beta T V - k I_1,\quad
\dot I_2 = k I_1 - \delta I_2,\quad \dot V = p I_2 - c V,
```

with $`k = 4`$, $`c = 10`$ per day fixed, $`T_0 = 8\times 10^7`$ target
cells, one eclipse-phase cell and no virus at infection. The free
parameters are $`(\beta, \delta, p)`$.
[`eb_eclipse_model()`](https://linhdo154.github.io/eMISM/reference/eb_eclipse_model.md)
builds this model; another ODE with one observed output can be declared
with
[`eb_model_spec()`](https://linhdo154.github.io/eMISM/reference/eb_model_spec.md)
(see
[`vignette("custom-ode")`](https://linhdo154.github.io/eMISM/articles/custom-ode.md)).

``` r

model <- eb_eclipse_model(times = seq(0, 25, by = 0.1), T0 = 8e7, V0 = 0, E0 = 1, floor = 1e-5)
model
#> <eb_model>
#> free:  beta, delta, p
#> fixed: k=4, c=10, T0=8e+07, E0=1, V0=0
#> link:  log10; grid: 251 points on [0, 25]
```

## 3. The trajectory bank

The bank is a Latin hypercube of candidate parameter values, each solved
once. We sample quantities that viral load identifies directly: early
doubling time `Td`, peak capacity `log10_K` and death rate `delta`.
[`eb_design_eclipse_identifiable()`](https://linhdo154.github.io/eMISM/reference/eb_design_eclipse_identifiable.md)
maps them to $`(\beta, \delta, p)`$, ensuring $`R_0 > 1`$ and avoiding
curves that never reach a plausible peak.

``` r

design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.05, 6), log10_V0 = NULL, T0 = 8e7)
bank <- eb_build_bank(model, size = 6000, seed = 1, design = design, cores = cores)
bank
#> <eb_bank> 6000/6000 atoms; design eclipse_identifiable; 251 grid points on [0, 25]
```

The bank can be reused for any dataset with the same model. For large
banks,
[`eb_load_or_build_bank()`](https://linhdo154.github.io/eMISM/reference/eb_load_or_build_bank.md)
caches it on disk. The paper used 50,000 curves; 6,000 is enough here.

## 4. Fitting the population

[`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md)
screens the bank by patient, pools the retained curves and estimates
their population weights. Here the residual SD is fixed at its true
value, 0.5. Set `estimate_sigma = TRUE` to estimate it jointly (see
[`vignette("infection-time")`](https://linhdo154.github.io/eMISM/articles/infection-time.md)).

``` r

fit <- eb_fit(dat, bank, sigma = 0.5, lambda = 1, cores = cores)
fit
#> <eb_fit> 60 patients; support 2643 atoms (20 active, effective 6.9)
#> lambda = 1; sigma = 0.5 (fixed); screening = discrepancy (A = 200); converged = TRUE; 0.4 s
```

The **effective support** summarizes how many curves carry the fitted
weight.

## 5. The fitted population

``` r

eb_plot_population(fit, lod = 2.658, xlim = c(0, 21))
```

![](eMISM_files/figure-html/population-1.png)

[`eb_population()`](https://linhdo154.github.io/eMISM/reference/eb_population.md)
returns the weighted curves and their parameters if you want to compute
your own summaries, for example the population distribution of
$`R_0 = \beta T_0 p / (\delta c)`$:

``` r

pop <- eb_population(fit)
R0 <- with(pop$atoms, beta * 8e7 * p / (delta * 10))
wq <- function(x, w, p) { o <- order(x); x[o][findInterval(p, cumsum(w[o]) / sum(w)) + 1] }
rbind(eMISM = wq(R0, pop$weights, c(0.1, 0.5, 0.9)),
      truth = quantile(ex$truth$R0, c(0.1, 0.5, 0.9)))
#>            10%      50%      90%
#> eMISM 5.913203 8.648756 12.77206
#> truth 6.723961 7.859529 16.10791
```

## 6. Individual reconstructions

Each patient’s trajectory is the posterior mean over the bank curves,
with a pointwise 95% band. Dashed black lines are the true curves, which
we can compute here because the data are simulated.

``` r

grid <- seq(0, 21, by = 0.1)
truth_curves <- do.call(rbind, lapply(seq_len(nrow(ex$truth)), function(i) {
  th <- unlist(ex$truth[i, c("beta", "delta", "p")])
  data.frame(id = ex$truth$id[i], time = grid, value = eb_solve(model, th, times = grid))
}))
```

Sparse patients borrow strength from the fitted population. Even with
one or two measurements, their reconstructions can recover the kinetic
shape:

``` r

sparse_ids <- head(ex$truth$id[ex$truth$group == "sparse"], 8)
eb_plot_individual(fit, ids = sparse_ids, times = grid, truth = truth_curves, lod = 2.658) +
  coord_cartesian(ylim = c(0, 11))
```

![](eMISM_files/figure-html/individual-1.png)

The numbers behind the plot come from
[`eb_reconstruct()`](https://linhdo154.github.io/eMISM/reference/eb_reconstruct.md),
and posterior summaries of the parameters (and of peak time and height)
from
[`eb_individual_summary()`](https://linhdo154.github.io/eMISM/reference/eb_individual_summary.md):

``` r

rec <- eb_reconstruct(fit, ids = sparse_ids[1], times = c(3, 7, 14))
rec
#>     id time     mean     q2.5      q50    q97.5
#> 1 P001    3 1.176172 1.097142 1.181784 1.644952
#> 2 P001    7 5.483540 5.403028 5.403028 6.027238
#> 3 P001   14 2.984753 2.593326 2.930374 3.342575
ind <- eb_individual_summary(fit)
head(ind[, c("id", "peak_time_mean", "peak_value_mean", "delta_q2.5", "delta_mean", "delta_q97.5")])
#>     id peak_time_mean peak_value_mean delta_q2.5 delta_mean delta_q97.5
#> 1 P001       7.056632        5.528388  0.8452687  0.9249801    1.486758
#> 2 P002       7.542891        6.127697  0.8452687  1.4054474    1.486758
#> 3 P003       5.259000        9.617446  1.7873437  2.2556949    2.575110
#> 4 P004       5.427984        9.642048  1.7873437  2.3138452    2.575110
#> 5 P005       7.195074        5.637019  0.8452687  0.9813235    1.486758
#> 6 P006       6.045169        8.213509  0.8452687  1.8515616    2.575110
```

## 7. Kinetic phenotypes

[`eb_phenotypes()`](https://linhdo154.github.io/eMISM/reference/eb_phenotypes.md)
applies complete-linkage clustering to fitted trajectories clipped at
the limit. It chooses the smallest number of phenotypes retaining 95% of
population heterogeneity and represents each by a medoid ODE trajectory.

``` r

ph <- eb_phenotypes(fit, lod = 2.658)
ph
#> <eb_phenotypes> K = 3; 13 atoms retained (mass 0.9942); clipped at 2.658
#>  phenotype population_mass n_support medoid_peak_time medoid_peak_value
#>          1       0.5954185         7              5.4          9.704237
#>          2       0.1530585         2              6.7          7.595778
#>          3       0.2456934         4              7.3          5.572259
eb_plot_retention(ph)
```

![](eMISM_files/figure-html/phenotypes-1.png)

``` r

eb_plot_population(fit, phenotypes = ph, lod = 2.658, xlim = c(0, 21))
```

![](eMISM_files/figure-html/phenotypes-2.png)

``` r

eb_phenotype_features(fit, ph)[, c("phenotype", "population_mass", "peak_time", "peak_value", "duration")]
#>   phenotype population_mass peak_time peak_value duration
#> 1         1       0.5954185       5.4   9.704237     12.3
#> 2         2       0.1530585       6.7   7.595778     20.4
#> 3         3       0.2456934       7.3   5.572259     10.6
```

[`eb_membership()`](https://linhdo154.github.io/eMISM/reference/eb_membership.md)
gives each patient a probability of belonging to each phenotype.
Compared with the truth (the phenotype labels are ordered by peak time,
so they need not match the simulation’s numbering):

``` r

mem <- eb_membership(fit, ph)
head(mem$summary)
#>        id dominant_phenotype dominant_probability membership_entropy
#> P001 P001                  3            0.9998436       1.526722e-03
#> P002 P002                  3            1.0000000       6.609408e-26
#> P003 P003                  1            1.0000000       1.145839e-10
#> P004 P004                  1            1.0000000       6.366566e-12
#> P005 P005                  3            0.9999917       1.058799e-04
#> P006 P006                  1            0.6544694       6.454589e-01
#>      effective_phenotypes retained_posterior_mass
#> P001             1.001528               0.9928347
#> P002             1.000000               1.0000000
#> P003             1.000000               0.9959337
#> P004             1.000000               0.9999628
#> P005             1.000106               0.9969258
#> P006             1.906862               0.9948390
table(true = ex$truth$phenotype[match(mem$summary$id, ex$truth$id)],
      eMISM = mem$summary$dominant_phenotype)
#>     eMISM
#> true  1  2  3
#>    1 36  0  0
#>    2  1  0 14
#>    3  0  9  0
```

## Where next

- [`vignette("infection-time")`](https://linhdo154.github.io/eMISM/articles/infection-time.md):
  the infection time is unknown and time is counted from the first
  positive test, as in real cohorts.
- [`vignette("custom-ode")`](https://linhdo154.github.io/eMISM/articles/custom-ode.md):
  use your own ODE model and bank design.
- [`eb_simulate()`](https://linhdo154.github.io/eMISM/reference/eb_simulate.md)
  generates cohorts like `emism_example` with your own phenotypes,
  sample sizes and sampling designs.

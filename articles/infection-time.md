# Unknown infection time

In a real cohort the time of infection is rarely known. Time is counted
from a recorded event, usually the first positive test, and the time
from infection to that test (the **lag**) varies between people.
Ignoring it would line up people at different stages of infection.

eMISM handles this by integrating the lag out. For every bank curve it
considers every lag on a grid, weighted by a prior, so each person gets
a posterior distribution over their lag rather than a single estimate.
Because this is done separately for every candidate curve, a person’s
lag and kinetic shape are estimated together.

``` r

library(eMISM)
library(ggplot2)
cores <- 2L
```

## The data

`emism_lag_example` is a cohort of 60 people from the same three
phenotypes as `emism_example`, tested every 2 days with 10% of tests
missed. Time 0 is each person’s first positive test; the last negative
tests before it appear at negative times. The true lags are known only
because the data are simulated. This single dataset illustrates the
workflow; the paper evaluates performance over repeated simulations.

``` r

ex <- emism_lag_example
head(ex$data[ex$data$id == "P001", ])
#>     id time log10_vl censored   lod group
#> 1 P001   -2    2.658        1 2.658 dense
#> 2 P001    0    5.453        0 2.658 dense
#> 3 P001    2    8.206        0 2.658 dense
#> 4 P001    4    9.011        0 2.658 dense
#> 5 P001    6    6.854        0 2.658 dense
#> 6 P001    8    5.293        0 2.658 dense
summary(ex$truth$lag)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7288  1.8761  3.0519  3.3891  4.7900  9.4542
dat <- eb_data(ex$data, id = "id", time = "time", value = "log10_vl",
               censored = "censored", lod = "lod")
```

## Model and bank

The model and bank are as in
[`vignette("eMISM")`](https://linhdo154.github.io/eMISM/articles/eMISM.md),
with one change: the ODE grid must cover the longest follow-up **plus**
the largest lag, because a person observed `t` days after their first
positive test is `t + lag` days after infection.

``` r

model <- eb_eclipse_model(times = seq(0, 40, by = 0.1), T0 = 8e7, V0 = 0, E0 = 1, floor = 1e-5)
design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.05, 6), log10_V0 = NULL, T0 = 8e7)
bank <- eb_build_bank(model, size = 6000, seed = 1, design = design, cores = cores)
```

## Fitting with a latent lag

Pass a lag grid to
[`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md). The
range should come from external knowledge of how long infection can go
undetected: here 0-14 days in steps of 0.25 days, with a uniform prior.
An informative prior can be given with `lag_prior` (weights over the
grid).

``` r

lags <- seq(0, 14, by = 0.25)
fit <- eb_fit(dat, bank, sigma = 0.5, lags = lags, cores = cores)
fit
#> <eb_fit> 60 patients; support 1790 atoms (42 active, effective 11.2)
#> lambda = 1; sigma = 0.5 (fixed); screening = discrepancy (A = 200); latent shift on [0, 14]; converged = TRUE; 8.1 s
```

## Recovering the lag

[`eb_individual_summary()`](https://linhdo154.github.io/eMISM/reference/eb_individual_summary.md)
now also reports each person’s lag posterior (median and 95% interval):

``` r

ind <- eb_individual_summary(fit)
m <- merge(ind[, c("id", "lag_q2.5", "lag_q50", "lag_q97.5")], ex$truth[, c("id", "lag")])
c(mean_abs_error = mean(abs(m$lag_q50 - m$lag)),
  coverage_95 = mean(m$lag >= m$lag_q2.5 & m$lag <= m$lag_q97.5))
#> mean_abs_error    coverage_95 
#>      0.4357521      0.8666667
ggplot(m, aes(lag, lag_q50)) +
  geom_abline(linetype = "dashed") +
  geom_errorbar(aes(ymin = lag_q2.5, ymax = lag_q97.5), colour = "grey60", width = 0) +
  geom_point(colour = "#2b74d9") + coord_equal() + theme_bw() +
  labs(x = "True lag (days)", y = "Estimated lag (days): median and 95% interval")
```

![](infection-time_files/figure-html/lag-1.png)

The full posterior over the grid is in `fit$lag_posterior` (one row per
person). Averaging it over people gives the estimated distribution of
lags in the cohort. We report its 1-Wasserstein distance from the true
lag distribution before plotting both distributions in the same 0.5-day
bins:

``` r

pooled <- data.frame(lag = lags, weight = colMeans(fit$lag_posterior))
w1 <- function(x, grid, weight) {
  z <- sort(unique(c(x, grid)))
  left <- z[-length(z)]
  truth_cdf <- findInterval(left, sort(x)) / length(x)
  grid_index <- findInterval(left, grid)
  fitted_cdf <- numeric(length(left))
  fitted_cdf[grid_index > 0] <- cumsum(weight)[grid_index[grid_index > 0]]
  sum(abs(truth_cdf - fitted_cdf) * diff(z))
}
w1(ex$truth$lag, pooled$lag, pooled$weight)
#> [1] 0.1720637
ggplot() +
  geom_histogram(aes(x = lag, y = after_stat(density), fill = "Truth"),
                 data = ex$truth, binwidth = 0.5, boundary = 0,
                 colour = "white", alpha = 0.65) +
  geom_histogram(aes(x = lag, y = after_stat(density), weight = weight, fill = "eMISM"),
                 data = pooled, binwidth = 0.5, boundary = 0,
                 colour = "white", alpha = 0.65, position = "identity") +
  scale_fill_manual(values = c(Truth = "grey65", eMISM = "#8ecae6"), name = NULL) +
  theme_bw() + theme(legend.position = "top") +
  labs(x = "Lag: infection to first positive test (days)", y = "Density")
```

![](infection-time_files/figure-html/lag-dist-1.png)

## Reconstructions on the observation clock

Reconstructions are placed on the observation clock (days since the
first positive test). Before time 0 the curve is driven by the lag: this
is the part of the infection nobody observed.

``` r

grid <- seq(-10, 20, by = 0.1)
truth_curves <- do.call(rbind, lapply(seq_len(nrow(ex$truth)), function(i) {
  th <- unlist(ex$truth[i, c("beta", "delta", "p")])
  tau <- grid + ex$truth$lag[i]                         # time since infection
  curve <- eb_solve(model, th)                          # on the model grid
  value <- ifelse(tau < 0, NA, approx(model$times, curve, xout = pmax(tau, 0))$y)
  data.frame(id = ex$truth$id[i], time = grid, value = value)
}))
truth_curves <- truth_curves[!is.na(truth_curves$value), ]   # no curve before infection
eb_plot_individual(fit, ids = ex$truth$id[1:8], times = grid, truth = truth_curves, lod = 2.658) +
  coord_cartesian(ylim = c(0, 11))
```

![](infection-time_files/figure-html/individual-1.png)

## Estimating the residual SD

In real data the measurement noise is unknown. With
`estimate_sigma = TRUE`, eMISM alternates between the population weights
and the residual SD until both settle (the value of `sigma` is then only
a starting point). This takes longer, because the likelihood is
recomputed for every trial value.

``` r

fit_s <- eb_fit(dat, bank, sigma = 0.8, estimate_sigma = TRUE, lags = seq(0, 14, by = 0.5), cores = cores)
c(estimated_sigma = fit_s$sigma, true_sigma = ex$settings$sigma)
#> estimated_sigma      true_sigma 
#>       0.4207495       0.5000000
```

## Practical notes

- **Lag range.** The range of the grid matters most when testing is
  infrequent: a range that is too wide lets long lags absorb early, slow
  growth. Take it from what is known about the disease and the testing
  schedule.
- **Time origin.** Any recorded event works as time 0 (first positive
  test, symptom onset, first positive antibody test), as long as it is
  defined the same way for everybody.
- **Phenotypes.** With a lag, align trajectories at their own peaks
  before clustering:
  `eb_phenotypes(fit, lod = 2.658, align = "peak", s_window = c(-7, 14))`.

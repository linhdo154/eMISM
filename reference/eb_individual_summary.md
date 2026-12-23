# Posterior summaries of individual parameters (and the lag)

Posterior means and quantiles of every numeric support-atom column
(design coordinates, natural parameters, peak time and value) and, with
a shift, of the lag and the peak time on the observation clock.

## Usage

``` r
eb_individual_summary(fit, probs = c(0.025, 0.5, 0.975), cores = 1L)
```

## Arguments

- fit:

  an
  [`eb_fit()`](https://linhdo154.github.io/eMISM/reference/eb_fit.md).

- probs:

  quantiles.

- cores:

  forked workers.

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
# posterior median and interval per person, for every model parameter
summ <- eb_individual_summary(fit)
head(summ)
#>     id  Td_mean   Td_q2.5   Td_q50 Td_q97.5 log10_K_mean log10_K_q2.5
#> 1 P001 1.957783 1.9583703 1.958370 1.958370     5.172141     5.172311
#> 2 P002 1.958370 1.9583703 1.958370 1.958370     5.172311     5.172311
#> 3 P003 1.802755 1.8244135 1.824413 1.824413     8.671505     8.702568
#> 4 P004 1.824371 1.8244135 1.824413 1.824413     8.702548     8.702568
#> 5 P005 1.876438 1.3542814 1.958370 1.958370     4.991074     4.523549
#> 6 P006 1.816269 0.8496682 1.824413 1.958370     7.779106     5.172311
#>   log10_K_q50 log10_K_q97.5 delta_mean delta_q2.5 delta_q50 delta_q97.5
#> 1    5.172311      5.172311  0.7965374  0.7965525 0.7965525   0.7965525
#> 2    5.172311      5.172311  0.7965525  0.7965525 0.7965525   0.7965525
#> 3    8.702568      8.702568  1.7782978  1.7884937 1.7884937   1.7884937
#> 4    8.702568      8.702568  1.7884844  1.7884937 1.7884937   1.7884937
#> 5    5.172311      5.172311  1.3986425  0.7965525 0.7965525   3.1118839
#> 6    8.702568      8.702568  1.5245506  0.7965525 1.7884937   1.7884937
#>   log10_V0_mean log10_V0_q2.5 log10_V0_q50 log10_V0_q97.5    beta_mean
#> 1      1.598721      1.598457     1.598457       1.598457 8.747137e-06
#> 2      1.598457      1.598457     1.598457       1.598457 8.719694e-06
#> 3      1.459784      1.467561     1.467561       1.467561 2.316380e-07
#> 4      1.467520      1.467561     1.467561       1.467561 4.889291e-09
#> 5      1.763862      1.598457     1.598457       2.346513 4.430047e-05
#> 6      1.480410      1.273933     1.467561       1.598457 2.439071e-06
#>      beta_q2.5     beta_q50   beta_q97.5       p_mean       p_q2.5    p_q50
#> 1 8.719694e-06 8.719694e-06 8.719694e-06    0.1493884   0.14870004   0.1487
#> 2 8.719694e-06 8.719694e-06 8.719694e-06    0.1487000   0.14870004   0.1487
#> 3 4.888516e-09 4.888516e-09 4.888516e-09  497.7196624 504.15989467 504.1599
#> 4 4.888516e-09 4.888516e-09 4.888516e-09  504.1469013 504.15989467 504.1599
#> 5 8.719694e-06 8.719694e-06 1.206617e-04    0.1355694   0.03338479   0.1487
#> 6 4.888516e-09 4.888516e-09 8.719694e-06 4430.7398083   0.14870004 504.1599
#>    p_q97.5 peak_value_mean peak_value_q2.5 peak_value_q50 peak_value_q97.5
#> 1   0.1487        5.785181        5.785318       5.785318         5.785318
#> 2   0.1487        5.785318        5.785318       5.785318         5.785318
#> 3 504.1599        9.145994        9.174720       9.174720         9.174720
#> 4 504.1599        9.174702        9.174720       9.174720         9.174720
#> 5   0.1487        5.532738        4.858326       5.785318         5.785318
#> 6 504.1599        8.290662        5.785318       9.174720         9.174720
#>   peak_time_mean peak_time_q2.5 peak_time_q50 peak_time_q97.5
#> 1       6.498970            6.5           6.5             6.5
#> 2       6.500000            6.5           6.5             6.5
#> 3       4.473490            4.5           4.5             4.5
#> 4       4.499968            4.5           4.5             4.5
#> 5       5.816874            4.0           6.5             6.5
#> 6       5.007470            3.5           4.5             6.5
```

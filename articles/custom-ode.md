# Using your own ODE model

Everything in eMISM after the bank (likelihood, weights, reconstruction
and phenotypes) works on curves, not parameters. You can therefore use
any ODE model with one observed output by declaring the model and how to
sample its parameters. This vignette uses the basic target-cell-limited
model without an eclipse phase,

``` math
\dot T = -\beta T V,\qquad \dot I = \beta T V - \delta I,\qquad \dot V = p I - c V,
```

with $`c = 10`$ per day, $`T_0 = 8\times 10^7`$ and $`V(0) = 1`$ copy/mL
fixed.

``` r

library(eMISM)
library(ggplot2)
cores <- 2L
```

## 1. Declare the model

[`eb_model_spec()`](https://linhdo154.github.io/eMISM/reference/eb_model_spec.md)
needs the right-hand side in `deSolve` form, the free parameters, the
initial state, the fixed constants, which state is observed, the time
grid, and the analysis scale (`link = "log10"` for viral loads).

``` r

tcl_rhs <- function(time, state, pars) {
  with(as.list(c(state, pars)), {
    list(c(-beta * T * V, beta * T * V - delta * I, p * I - c * V))
  })
}
box <- eb_params(lower = c(beta = 1e-10, delta = 0.1, p = 0.5),
                 upper = c(beta = 1e-6, delta = 5, p = 500),
                 scale = c(beta = "log10", delta = "log10", p = "log10"))
model <- eb_model_spec(
  rhs = tcl_rhs, params = box,
  init = function(pars) c(T = pars[["T0"]], I = 0, V = pars[["V0"]]),
  fixed = c(c = 10, T0 = 8e7, V0 = 1),
  output = "V", times = seq(0, 20, by = 0.1), link = "log10", floor = 1e-5
)
model
#> <eb_model>
#> free:  beta, delta, p
#> fixed: c=10, T0=8e+07, V0=1
#> link:  log10; grid: 201 points on [0, 20]
```

## 2. Some data

We simulate 40 people with log-normal variation around a typical curve,
a few measurements each, noise SD 0.4 and a detection limit of 2 log10
copies/mL.

``` r

set.seed(11)
n <- 40; lod <- 2
truth <- data.frame(id = sprintf("S%02d", 1:n),
                    beta = 3e-8 * 10^rnorm(n, 0, 0.2),
                    delta = 1.0 * 10^rnorm(n, 0, 0.15),
                    p = 30 * 10^rnorm(n, 0, 0.2))
obs <- do.call(rbind, lapply(1:n, function(i) {
  curve <- eb_solve(model, unlist(truth[i, c("beta", "delta", "p")]))
  t <- sort(sample(seq(1, 16, by = 1), sample(2:5, 1)))
  y <- approx(model$times, curve, xout = t)$y + rnorm(length(t), 0, 0.4)
  data.frame(id = truth$id[i], time = t, value = pmax(y, lod), censored = as.integer(y < lod))
}))
dat <- eb_data(obs, id = "id", time = "time", value = "value", censored = "censored", lod = lod)
```

## 3. A box design

The simplest bank samples the parameter box given in
[`eb_params()`](https://linhdo154.github.io/eMISM/reference/eb_params.md),
each parameter on its own scale (here all log10). This is the default
when no design is given.

``` r

bank_box <- eb_build_bank(model, size = 4000, seed = 1, cores = cores)
bank_box
#> <eb_bank> 4000/4000 atoms; design box; 201 grid points on [0, 20]
summary(bank_box$atoms$peak_value)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   0.000   0.000   1.904   3.970   8.287   9.575
```

Many of these curves never grow: when
$`R_0 = \beta T_0 p / (\delta c) < 1`$ the virus dies out, and such
curves can never explain a detected viral load.

``` r

R0_box <- with(bank_box$atoms, beta * 8e7 * p / (delta * 10))
mean(R0_box < 1)
#> [1] 0.4395
```

## 4. A custom design

[`eb_design_custom()`](https://linhdo154.github.io/eMISM/reference/eb_design_custom.md)
lets you sample any coordinates you like and map them to the model
parameters. Here we sample $`\log_{10} R_0`$, $`\delta`$ and
$`\log_{10} p`$ and solve for $`\beta`$, so every curve has
$`1 < R_0 < 100`$. The `map` function receives a matrix `U` of
Latin-hypercube points on $`[0, 1]^3`$.

``` r

r0_design <- eb_design_custom(
  coord_names = c("log10_R0", "log10_delta", "log10_p"),
  map = function(U) {
    lR0 <- 0 + 2 * U[, 1]; ld <- -1 + log10(50) * U[, 2]; lp <- log10(0.5) + 3 * U[, 3]
    delta <- 10^ld; p <- 10^lp
    beta <- 10^lR0 * delta * 10 / (8e7 * p)
    list(theta = data.frame(beta = beta, delta = delta, p = p),
         coords = data.frame(log10_R0 = lR0, log10_delta = ld, log10_p = lp),
         ok = rep(TRUE, nrow(U)))
  },
  key = "tcl_R0_delta_p_v1"
)
bank <- eb_build_bank(model, size = 4000, seed = 1, design = r0_design, cores = cores)
bank
#> <eb_bank> 4000/4000 atoms; design custom; 201 grid points on [0, 20]
```

`key` is a short label for the design;
[`eb_load_or_build_bank()`](https://linhdo154.github.io/eMISM/reference/eb_load_or_build_bank.md)
uses it to tell cached banks apart.

## 5. Fit and reconstruct

From here on the workflow is the same as for the eclipse model.

``` r

fit_box <- eb_fit(dat, bank_box, sigma = 0.4, cores = cores)
fit <- eb_fit(dat, bank, sigma = 0.4, cores = cores)
c(box = eb_marginal_loglik(fit_box), R0_design = eb_marginal_loglik(fit))
#>       box R0_design 
#> -136.4042 -129.7340
```

The design that spends its curves on plausible kinetics reaches a higher
marginal likelihood with the same number of curves.

``` r

truth_curves <- do.call(rbind, lapply(1:n, function(i)
  data.frame(id = truth$id[i], time = model$times,
             value = eb_solve(model, unlist(truth[i, c("beta", "delta", "p")])))))
eb_plot_individual(fit, ids = truth$id[1:8], truth = truth_curves, lod = lod) +
  coord_cartesian(xlim = c(0, 16), ylim = c(0, 10))
```

![](custom-ode_files/figure-html/individual-1.png)

## Tips for your own model

- **Grid.** `times` must start at 0 (the start of the process) and cover
  all observation times; with an unknown start, add the largest lag.
- **Scale.** Fit on the scale where the noise is roughly Gaussian with
  constant SD (`link = "log10"` for viral loads, `"identity"`
  otherwise).
- **Admissibility.** Solves that fail, or whose states go negative, are
  dropped from the bank automatically (`state_floor`).
- **Bank size.** More parameters need more curves. Check that the fit is
  stable when you double the bank: the reconstructions should barely
  move.
- **Design.** Sample the quantities your data identify (growth rate,
  peak, decline) rather than raw rate constants when you can.

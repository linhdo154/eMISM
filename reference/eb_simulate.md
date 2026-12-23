# Simulate a viral-load cohort from the eclipse model

Draws patients from a mixture of kinetic phenotypes, solves the
target-cell-limited model with an eclipse phase
([`eb_eclipse_model()`](https://linhdo154.github.io/eMISM/reference/eb_eclipse_model.md))
for each, and observes `log10` viral load with Gaussian noise and left
censoring at the limit of detection. This is the design of the eMISM
simulation study, in a compact form for examples and teaching.

## Usage

``` r
eb_simulate(
  n = 60,
  phenotypes = NULL,
  sd_log10 = 0.03,
  sigma = 0.5,
  lod = 2.658,
  sparse_share = 0.5,
  followup = 21,
  test_interval = NULL,
  missed = 0.1,
  k = 4,
  c = 10,
  T0 = 8e+07,
  seed = 1L
)
```

## Arguments

- n:

  number of patients.

- phenotypes:

  data frame with columns `Td`, `log10_K`, `delta` and `prob`
  (prevalence; renormalised). Defaults to the three phenotypes of the
  simulation study: early very high peak, later lower peak, prolonged
  shedding.

- sd_log10:

  SD of the patient-level noise on each `log10` rate constant.

- sigma:

  residual SD of the `log10` observations.

- lod:

  limit of detection on the `log10` scale.

- sparse_share:

  share of sparse patients (known infection time only).

- followup:

  last day of follow-up after infection.

- test_interval:

  `NULL` (known infection time) or the testing interval in days (unknown
  infection time).

- missed:

  probability that a scheduled test is missed (unknown infection time).

- k, c, T0:

  eclipse-model constants; one eclipse cell and no virus at infection.

- seed:

  integer seed.

## Value

A list with

- `data`: one row per observation, `id`, `time`, `log10_vl` (the
  observed value, or the limit when censored), `censored` (0/1), `lod`,
  `group` (`"dense"` or `"sparse"`);

- `truth`: one row per patient, `id`, `phenotype`, `group`, the rate
  constants `beta`, `delta`, `p`, `R0`, the true peak time and height
  (days since infection) and, with an unknown infection time, the true
  `lag` (days from infection to the first positive test);

- `settings`: the arguments, so that true curves can be recomputed with
  [`eb_eclipse_model()`](https://linhdo154.github.io/eMISM/reference/eb_eclipse_model.md)
  and
  [`eb_solve()`](https://linhdo154.github.io/eMISM/reference/eb_solve.md).

## Details

Each phenotype is given on the coordinates the viral load identifies:
doubling time `Td` (days), peak capacity `log10_K` (`K = p T0 / c`) and
the infected-cell death rate `delta`. The rate constants follow from \\p
= K c / T_0\\ and \\\beta = (r + k)(r + \delta)(r + c) / (k K c)\\ with
\\r = \log 2 / T_d\\; each patient is the phenotype centre with
independent Gaussian noise of SD `sd_log10` on `log10 beta`,
`log10 delta` and `log10 p`.

**Known infection time** (`test_interval = NULL`): time is counted from
infection. Every patient has a near-daily *dense* record from day 1-2 to
`followup` (gaps of 1 or 2 days, stopped after three negatives that
follow a positive). A share `sparse_share` of patients is *sparse*: they
keep only 1-3 visits of their dense record, at least one detected.

**Unknown infection time** (`test_interval` a number): everybody is
tested every `test_interval` days, starting at a random phase, and each
test is missed with probability `missed`. The observation clock starts
at the first positive test (time 0), as in a real cohort; the true `lag`
from infection to that test is returned in `truth`. The last two
negative tests before the first positive are kept as censored
observations.

## Examples

``` r
sim <- eb_simulate(n = 20, seed = 1)
head(sim$data)
#>     id time log10_vl censored   lod group
#> 1 P001    1    3.455        0 2.658 dense
#> 2 P001    3    6.501        0 2.658 dense
#> 3 P001    5    9.397        0 2.658 dense
#> 4 P001    7    8.661        0 2.658 dense
#> 5 P001    9    6.815        0 2.658 dense
#> 6 P001   10    5.298        0 2.658 dense
table(sim$truth$phenotype, sim$truth$group)
#>    
#>     dense sparse
#>   1     4      5
#>   2     3      4
#>   3     3      1
```

# Example cohort with an unknown infection time

A simulated cohort of 60 patients from the same three phenotypes as
[emism_example](https://linhdo154.github.io/eMISM/reference/emism_example.md),
tested every 2 days with 10% of tests missed, made with
[`eb_simulate()`](https://linhdo154.github.io/eMISM/reference/eb_simulate.md)
(`n = 60, test_interval = 2, seed = 8`). As in a real cohort, time is
counted from each patient's first positive test; the infection time is
not in the data. The true lag from infection to the first positive test
is in `truth$lag`.

## Usage

``` r
emism_lag_example
```

## Format

A list with `data` (as in
[emism_example](https://linhdo154.github.io/eMISM/reference/emism_example.md),
`time` in days since the first positive test, with the last negative
tests at negative times), `truth` (as in
[emism_example](https://linhdo154.github.io/eMISM/reference/emism_example.md),
plus `lag`) and `settings`.

## Source

`data-raw/make_example_data.R`

## Examples

``` r
summary(emism_lag_example$truth$lag)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.7288  1.8761  3.0519  3.3891  4.7900  9.4542 
```

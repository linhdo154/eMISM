# Example cohort with a known infection time

A simulated cohort of 60 patients from three kinetic phenotypes (an
early, very high peak; a later, lower peak; prolonged shedding), made
with
[`eb_simulate()`](https://linhdo154.github.io/eMISM/reference/eb_simulate.md)
(`n = 60, sparse_share = 0.5, seed = 2026`). Half of the patients are
sparse: they have only 1-3 viral-load measurements. Time is counted in
days since infection.

## Usage

``` r
emism_example
```

## Format

A list with

- data:

  data frame, one row per observation: `id`, `time` (days since
  infection), `log10_vl` (log10 copies/mL; the limit when censored),
  `censored` (1 = below the limit of detection), `lod` (2.658), `group`
  (`"dense"` or `"sparse"`).

- truth:

  data frame, one row per patient: true `phenotype`, rate constants
  `beta`, `delta`, `p`, `R0`, and the true peak time and height.

- settings:

  the simulation settings.

## Source

`data-raw/make_example_data.R`

## Examples

``` r
str(emism_example$data)
#> 'data.frame':    418 obs. of  6 variables:
#>  $ id      : chr  "P001" "P001" "P001" "P002" ...
#>  $ time    : num  2 10 11 2 4 6 8 10 12 13 ...
#>  $ log10_vl: num  2.66 4.08 4.39 2.66 2.66 ...
#>  $ censored: int  1 0 0 1 1 0 0 0 0 1 ...
#>  $ lod     : num  2.66 2.66 2.66 2.66 2.66 ...
#>  $ group   : chr  "sparse" "sparse" "sparse" "dense" ...
table(emism_example$truth$phenotype)
#> 
#>  1  2  3 
#> 36 15  9 
```

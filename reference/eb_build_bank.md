# Build the trajectory bank (manuscript Section 2.4.1)

Draws a Latin hypercube of `size` candidates on the design, solves each
with lsoda on the model grid, and keeps the admissible solves.

## Usage

``` r
eb_build_bank(model, size, seed, design = NULL, cores = 1L)
```

## Arguments

- model:

  an
  [`eb_model_spec()`](https://linhdo154.github.io/eMISM/reference/eb_model_spec.md).

- size:

  number of candidate atoms.

- seed:

  integer seed.

- design:

  an `eb_design`; defaults to
  [`eb_design_box()`](https://linhdo154.github.io/eMISM/reference/eb_design_box.md)
  on `model$params`.

- cores:

  forked workers (macOS/Linux).

## Value

an `eb_bank` with `$atoms` (id, design coordinates, natural parameters,
peak value and time), `$curves` (atoms x grid, analysis scale),
`$times`.

## Examples

``` r
model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
                          floor = 1e-5)
design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.1, 5))
# a real analysis uses a far larger bank; 400 keeps the example quick
bank <- eb_build_bank(model, size = 400, seed = 1, design = design)
bank
#> <eb_bank> 400/400 atoms; design eclipse_identifiable; 51 grid points on [0, 25]
dim(bank$curves)
#> [1] 400  51
```

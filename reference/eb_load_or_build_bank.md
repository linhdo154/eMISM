# Build the bank once and cache it

The cache key covers size, seed, design, constants, grid, solver
tolerances and the model functions, so a stale bank is never reused.

## Usage

``` r
eb_load_or_build_bank(model, size, seed, cache_dir, design = NULL, cores = 1L)
```

## Arguments

- model:

  an
  [`eb_model_spec()`](https://linhdo154.github.io/eMISM/reference/eb_model_spec.md).

- size:

  number of candidate atoms.

- seed:

  integer seed.

- cache_dir:

  directory for the `.rds` cache.

- design:

  an `eb_design`; defaults to
  [`eb_design_box()`](https://linhdo154.github.io/eMISM/reference/eb_design_box.md)
  on `model$params`.

- cores:

  forked workers (macOS/Linux).

## Examples

``` r
model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
                          floor = 1e-5)
design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
                                         delta = c(0.1, 5))
cache <- tempfile("eMISM-bank-")

# the first call solves the bank and caches it
bank <- eb_load_or_build_bank(model, size = 400, seed = 1, cache_dir = cache,
                              design = design)
# the second reads it back, so the same bank is reused across scripts
bank <- eb_load_or_build_bank(model, size = 400, seed = 1, cache_dir = cache,
                              design = design)
#> Loaded cached bank: /tmp/RtmpEyu95K/eMISM-bank-1c2469d967b1/bank_eclipse_identifiable_400_seed1.rds
list.files(cache)
#> [1] "bank_eclipse_identifiable_400_seed1.rds"
unlink(cache, recursive = TRUE)
```

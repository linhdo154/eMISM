# Builds the example datasets shipped in data/. Run from the package root:
#   Rscript data-raw/make_example_data.R
devtools::load_all(".")
emism_example <- eb_simulate(n = 60, sparse_share = 0.5, seed = 2026)
emism_lag_example <- eb_simulate(n = 60, test_interval = 2, missed = 0.1, seed = 8)
usethis::use_data(emism_example, emism_lag_example, overwrite = TRUE, compress = "xz")

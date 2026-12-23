# Shared helpers for the tests (moved from test-engine.R in 0.2.0).

small_model <- function() eb_eclipse_model(times = seq(0, 20, by = 0.25),
  params = eb_params(lower = c(beta = 1e-7, delta = 0.5, p = 1e-2, V0 = 1), upper = c(beta = 1e-4, delta = 5, p = 10, V0 = 100),
                     scale = c(beta = "log10", p = "log10", V0 = "log10")))

sim_data <- function(bank, rows, tt, sigma = 0.5, lod = 2, shift = 0, seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(seq_along(rows), function(i) {
    mu <- approx(bank$times, bank$curves[rows[i], ], xout = tt + shift)$y
    y <- mu + rnorm(length(tt), sd = sigma); cens <- y < lod
    data.frame(id = sprintf("P%02d", i), t = tt, y = ifelse(cens, lod, y), c = as.integer(cens), l = lod)
  }))
}

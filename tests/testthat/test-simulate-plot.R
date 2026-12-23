test_that("eb_simulate: known infection time gives dense and sparse records", {
  s <- eb_simulate(n = 20, sparse_share = 0.5, seed = 3)
  expect_equal(nrow(s$truth), 20)
  expect_equal(sum(s$truth$group == "sparse"), 10)
  per <- table(s$data$id[s$data$group == "sparse"])
  expect_true(all(per >= 1 & per <= 3))
  det <- tapply(s$data$censored == 0, s$data$id, any)
  expect_true(all(det))                                         # everybody has a detected value
  expect_true(all(s$data$log10_vl[s$data$censored == 1] == s$settings$lod))
  expect_false("lag" %in% names(s$truth))
})

test_that("eb_simulate: unknown infection time starts the clock at the first positive test", {
  s <- eb_simulate(n = 15, test_interval = 2, seed = 4)
  first_pos <- tapply(s$data$time[s$data$censored == 0], s$data$id[s$data$censored == 0], min)
  expect_true(all(abs(first_pos) < 1e-8))
  expect_true(all(s$data$censored[s$data$time < 0] == 1))       # earlier tests are negative
  expect_true(all(s$truth$lag > 0))
})

test_that("eb_simulate is reproducible", {
  expect_equal(eb_simulate(n = 8, seed = 9), eb_simulate(n = 8, seed = 9))
})

test_that("example datasets load and fit end to end", {
  ex <- emism_example
  d <- eb_data(ex$data, id = "id", time = "time", value = "log10_vl", censored = "censored", lod = "lod")
  m <- eb_eclipse_model(times = seq(0, 25, by = 0.2), T0 = 8e7, V0 = 0, E0 = 1, floor = 1e-5)
  des <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5), delta = c(0.05, 6), log10_V0 = NULL, T0 = 8e7)
  b <- eb_build_bank(m, 800, seed = 1, design = des)
  f <- eb_fit(d, b, sigma = 0.5, screening_keep = 50)
  expect_equal(sum(f$weights), 1, tolerance = 1e-8)
  expect_equal(length(f$ids), 60)
  expect_true(all(c("mean", "q2.5", "q50", "q97.5") %in% names(eb_reconstruct(f, ids = f$ids[1]))))
  r <- eb_reconstruct(f, ids = f$ids[1:2])
  expect_true(all(r$q2.5 <= r$q50 + 1e-8 & r$q50 <= r$q97.5 + 1e-8))
})

test_that("plot helpers return ggplot objects", {
  skip_if_not_installed("ggplot2")
  s <- eb_simulate(n = 10, seed = 5)
  d <- eb_data(s$data, id = "id", time = "time", value = "log10_vl", censored = "censored", lod = "lod")
  m <- eb_eclipse_model(times = seq(0, 25, by = 0.2), T0 = 8e7, V0 = 0, E0 = 1, floor = 1e-5)
  des <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5), delta = c(0.05, 6), log10_V0 = NULL, T0 = 8e7)
  f <- eb_fit(d, eb_build_bank(m, 400, seed = 2, design = des), sigma = 0.5, screening_keep = 30)
  ph <- eb_phenotypes(f, lod = 2.658)
  expect_s3_class(eb_plot_individual(f, ids = f$ids[1:2], lod = 2.658), "ggplot")
  expect_s3_class(eb_plot_population(f, phenotypes = ph, lod = 2.658), "ggplot")
  expect_s3_class(eb_plot_retention(ph), "ggplot")
})

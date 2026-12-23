#' Example cohort with a known infection time
#'
#' A simulated cohort of 60 patients from three kinetic phenotypes (an early,
#' very high peak; a later, lower peak; prolonged shedding), made with
#' [eb_simulate()] (`n = 60, sparse_share = 0.5, seed = 2026`). Half of the
#' patients are sparse: they have only 1-3 viral-load measurements. Time is
#' counted in days since infection.
#'
#' @format A list with
#' \describe{
#'   \item{data}{data frame, one row per observation: `id`, `time` (days since
#'     infection), `log10_vl` (log10 copies/mL; the limit when censored),
#'     `censored` (1 = below the limit of detection), `lod` (2.658), `group`
#'     (`"dense"` or `"sparse"`).}
#'   \item{truth}{data frame, one row per patient: true `phenotype`, rate
#'     constants `beta`, `delta`, `p`, `R0`, and the true peak time and height.}
#'   \item{settings}{the simulation settings.}
#' }
#' @source `data-raw/make_example_data.R`
#' @examples
#' str(emism_example$data)
#' table(emism_example$truth$phenotype)
"emism_example"

#' Example cohort with an unknown infection time
#'
#' A simulated cohort of 60 patients from the same three phenotypes as
#' [emism_example], tested every 2 days with 10% of tests missed, made with
#' [eb_simulate()] (`n = 60, test_interval = 2, seed = 8`). As in a real
#' cohort, time is counted from each patient's first positive test; the
#' infection time is not in the data. The true lag from infection to the first
#' positive test is in `truth$lag`.
#'
#' @format A list with `data` (as in [emism_example], `time` in days since the
#'   first positive test, with the last negative tests at negative times),
#'   `truth` (as in [emism_example], plus `lag`) and `settings`.
#' @source `data-raw/make_example_data.R`
#' @examples
#' summary(emism_lag_example$truth$lag)
"emism_lag_example"

#' Simulate a viral-load cohort from the eclipse model
#'
#' Draws patients from a mixture of kinetic phenotypes, solves the
#' target-cell-limited model with an eclipse phase ([eb_eclipse_model()]) for
#' each, and observes `log10` viral load with Gaussian noise and left censoring
#' at the limit of detection. This is the design of the eMISM simulation study,
#' in a compact form for examples and teaching.
#'
#' Each phenotype is given on the coordinates the viral load identifies:
#' doubling time `Td` (days), peak capacity `log10_K` (`K = p T0 / c`) and the
#' infected-cell death rate `delta`. The rate constants follow from
#' \eqn{p = K c / T_0} and \eqn{\beta = (r + k)(r + \delta)(r + c) / (k K c)} with
#' \eqn{r = \log 2 / T_d}; each patient is the phenotype centre with independent
#' Gaussian noise of SD `sd_log10` on `log10 beta`, `log10 delta` and `log10 p`.
#'
#' **Known infection time** (`test_interval = NULL`): time is counted from
#' infection. Every patient has a near-daily *dense* record from day 1-2 to
#' `followup` (gaps of 1 or 2 days, stopped after three negatives that follow a
#' positive). A share `sparse_share` of patients is *sparse*: they keep only
#' 1-3 visits of their dense record, at least one detected.
#'
#' **Unknown infection time** (`test_interval` a number): everybody is tested
#' every `test_interval` days, starting at a random phase, and each test is
#' missed with probability `missed`. The observation clock starts at the first
#' positive test (time 0), as in a real cohort; the true `lag` from infection to
#' that test is returned in `truth`. The last two negative tests before the
#' first positive are kept as censored observations.
#'
#' @param n number of patients.
#' @param phenotypes data frame with columns `Td`, `log10_K`, `delta` and `prob`
#'   (prevalence; renormalised). Defaults to the three phenotypes of the
#'   simulation study: early very high peak, later lower peak, prolonged shedding.
#' @param sd_log10 SD of the patient-level noise on each `log10` rate constant.
#' @param sigma residual SD of the `log10` observations.
#' @param lod limit of detection on the `log10` scale.
#' @param sparse_share share of sparse patients (known infection time only).
#' @param followup last day of follow-up after infection.
#' @param test_interval `NULL` (known infection time) or the testing interval in
#'   days (unknown infection time).
#' @param missed probability that a scheduled test is missed (unknown infection time).
#' @param k,c,T0 eclipse-model constants; one eclipse cell and no virus at infection.
#' @param seed integer seed.
#' @return A list with
#'   * `data`: one row per observation, `id`, `time`, `log10_vl` (the observed
#'     value, or the limit when censored), `censored` (0/1), `lod`, `group`
#'     (`"dense"` or `"sparse"`);
#'   * `truth`: one row per patient, `id`, `phenotype`, `group`, the rate
#'     constants `beta`, `delta`, `p`, `R0`, the true peak time and height
#'     (days since infection) and, with an unknown infection time, the true
#'     `lag` (days from infection to the first positive test);
#'   * `settings`: the arguments, so that true curves can be recomputed with
#'     [eb_eclipse_model()] and [eb_solve()].
#' @examples
#' sim <- eb_simulate(n = 20, seed = 1)
#' head(sim$data)
#' table(sim$truth$phenotype, sim$truth$group)
#' @export
eb_simulate <- function(n = 60, phenotypes = NULL, sd_log10 = 0.03, sigma = 0.5, lod = 2.658,
                        sparse_share = 0.5, followup = 21, test_interval = NULL, missed = 0.1,
                        k = 4, c = 10, T0 = 8e7, seed = 1L) {
  if (is.null(phenotypes)) phenotypes <- data.frame(Td = c(0.18, 0.25, 0.20), log10_K = c(10, 6, 7.5),
                                                    delta = c(2.2, 1.0, 0.6), prob = c(0.5, 0.3, 0.2))
  need <- c("Td", "log10_K", "delta", "prob")
  if (!all(need %in% names(phenotypes))) stop("phenotypes needs columns ", paste(need, collapse = ", "), call. = FALSE)
  set.seed(seed)
  r <- log(2) / phenotypes$Td; K <- 10^phenotypes$log10_K
  centre <- data.frame(beta = (r + k) * (r + phenotypes$delta) * (r + c) / (k * K * c), delta = phenotypes$delta, p = K * c / T0)
  model <- eb_eclipse_model(times = seq(0, followup + 4, by = 0.1), k = k, c = c, T0 = T0, V0 = 0, E0 = 1)
  ph <- sample.int(nrow(phenotypes), n, replace = TRUE, prob = phenotypes$prob / sum(phenotypes$prob))
  ids <- sprintf("P%03d", seq_len(n))
  known <- is.null(test_interval)
  n_sparse <- if (known) round(sparse_share * n) else 0L
  group <- rep("dense", n); group[sample.int(n, n_sparse)] <- "sparse"
  obs <- vector("list", n); truth <- vector("list", n); i <- 0L; tries <- 0L
  while (i < n) {
    tries <- tries + 1L; if (tries > 50L * n) stop("Could not simulate enough patients; check the phenotypes.", call. = FALSE)
    j <- i + 1L
    th <- unlist(centre[ph[j], ]) * 10^stats::rnorm(3L, 0, sd_log10)
    curve <- eb_solve(model, th)
    if (is.null(curve)) next
    vl <- function(t) stats::approx(model$times, curve, xout = t, rule = 2)$y
    if (known) {
      t <- cumsum(c(sample(1:2, 1L), sample(1:2, 40L, replace = TRUE))); t <- t[t <= followup]
    } else {
      t <- seq(stats::runif(1L, 0, test_interval), followup, by = test_interval)
      t <- t[stats::runif(length(t)) > missed]
    }
    y <- vl(t) + stats::rnorm(length(t), 0, sigma); cens <- y < lod
    if (!any(!cens)) next
    first_pos <- which(!cens)[1L]
    neg_run <- stats::filter(as.integer(cens), rep(1, 3), sides = 1); neg_run[is.na(neg_run)] <- 0
    stop_at <- which(seq_along(t) > first_pos & neg_run == 3)[1L]
    keep <- if (is.na(stop_at)) seq_along(t) else seq_len(stop_at)
    if (known && group[j] == "sparse") {
      kk <- sample.int(3L, 1L); det <- intersect(keep, which(!cens))
      one <- det[sample.int(length(det), 1L)]                       # at least one detected visit
      rest <- setdiff(keep, one)
      keep <- sort(c(one, rest[sample.int(length(rest), min(kk - 1L, length(rest)))]))
    }
    lag <- NA_real_
    if (!known) { keep <- keep[keep >= max(1L, first_pos - 2L)]; lag <- t[first_pos] }
    tt <- if (known) t[keep] else t[keep] - lag
    obs[[j]] <- data.frame(id = ids[j], time = round(tt, 3), log10_vl = round(ifelse(cens[keep], lod, y[keep]), 3),
                           censored = as.integer(cens[keep]), lod = lod, group = group[j], stringsAsFactors = FALSE)
    ip <- which.max(curve)
    truth[[j]] <- data.frame(id = ids[j], phenotype = ph[j], group = group[j], beta = th[["beta"]], delta = th[["delta"]],
                             p = th[["p"]], R0 = th[["beta"]] * T0 * th[["p"]] / (th[["delta"]] * c),
                             peak_time = model$times[ip], peak_value = curve[ip], lag = lag, stringsAsFactors = FALSE)
    i <- j
  }
  truth <- do.call(rbind, truth); if (known) truth$lag <- NULL
  list(data = do.call(rbind, obs), truth = truth,
       settings = list(n = n, phenotypes = phenotypes, sd_log10 = sd_log10, sigma = sigma, lod = lod, sparse_share = sparse_share,
                       followup = followup, test_interval = test_interval, missed = missed, k = k, c = c, T0 = T0, seed = seed))
}

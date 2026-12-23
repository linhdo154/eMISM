# Posterior over (atom, lag) pairs for one patient, truncated to the pairs
# carrying 1 - 1e-6 of the mass (at most max_pairs). Without a shift the lag is 0.
.eb_patient_pairs <- function(fit, i, max_pairs = 40000L) {
  if (is.null(fit$lags)) {
    q <- fit$posterior[i, ]
    o <- order(q, decreasing = TRUE); cs <- cumsum(q[o])
    n <- min(length(o), which(cs >= 1 - 1e-6)[1L], max_pairs)
    o <- o[seq_len(n)]
    return(list(atom = o, lag = rep(0, n), w = q[o] / sum(q[o])))
  }
  p <- .eb_split(fit$data[fit$data$patient_id == fit$ids[i], , drop = FALSE])[[1L]]
  J <- .eb_patient_ll_lags(fit$support_curves, fit$times, p, fit$lags, fit$sigma, fit$pre_value) +
    fit$lag_logprior + rep(log(pmax(fit$weights, 1e-300)), each = length(fit$lags))
  J <- exp(J - max(J)); J <- J / sum(J)
  ix <- which(J > 1e-12, arr.ind = TRUE); wv <- J[ix]
  o <- order(wv, decreasing = TRUE); cs <- cumsum(wv[o]) / sum(wv)
  n <- min(length(o), which(cs >= 1 - 1e-6)[1L], max_pairs)
  o <- o[seq_len(n)]
  list(atom = ix[o, 2L], lag = fit$lags[ix[o, 1L]], w = wv[o] / sum(wv[o]))
}

#' Individual trajectory reconstruction (manuscript Section 2.3)
#'
#' The reconstructed trajectory is the posterior mean sum_m q_im f_m(t);
#' pointwise credible bands are weighted quantiles of the curves `f_m(t)` under `q_i`. With a
#' latent shift the posterior is over (atom, lag) pairs and curves are placed on
#' the observation clock, f_m(t + lag).
#'
#' @param fit an [eb_fit()].
#' @param ids patient ids (default: all).
#' @param times output times on the observation clock (default: the bank grid,
#'   or, with a shift, from -max(lags) to the last bank time minus max(lags)).
#' @param probs band quantiles.
#' @param clip optional limit: curves are clipped at max(f, clip) before
#'   averaging, so that differences below the limit of detection do not count.
#' @param cores forked workers.
#' @return long data frame: id, time, mean, and one column per quantile (q2.5, ...).
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' # posterior mean and 95% band for two people
#' rec <- eb_reconstruct(fit, ids = fit$ids[1:2])
#' str(rec, max.level = 1)
#' @export
eb_reconstruct <- function(fit, ids = fit$ids, times = NULL, probs = c(0.025, 0.5, 0.975), clip = NULL, cores = 1L) {
  if (is.null(times)) times <- if (is.null(fit$lags)) fit$times else seq(-max(fit$lags), max(fit$times) - max(fit$lags), by = diff(fit$times[1:2]))
  qn <- paste0("q", vapply(probs * 100, format, "", trim = TRUE))   # q2.5, q50, q97.5
  out <- .eb_par_lapply(as.list(ids), function(id) {
    i <- match(id, fit$ids); if (is.na(i)) stop("Unknown id: ", id, call. = FALSE)
    pr <- .eb_patient_pairs(fit, i)
    V <- matrix(NA_real_, length(pr$atom), length(times))
    for (lg in unique(pr$lag)) {
      r <- which(pr$lag == lg)
      V[r, ] <- .eb_pred(fit$support_curves[pr$atom[r], , drop = FALSE], fit$times, times + lg, fit$pre_value)
    }
    if (!is.null(clip)) V <- pmax(V, clip)
    q <- vapply(seq_along(times), function(g) .eb_wquantile(V[, g], pr$w, probs), numeric(length(probs)))
    q <- matrix(q, nrow = length(probs))
    df <- data.frame(id = id, time = times, mean = colSums(V * pr$w), stringsAsFactors = FALSE)
    for (k in seq_along(probs)) df[[qn[k]]] <- q[k, ]
    df
  }, cores)
  do.call(rbind, out)
}

#' Posterior summaries of individual parameters (and the lag)
#'
#' Posterior means and quantiles of every numeric support-atom column (design
#' coordinates, natural parameters, peak time and value) and, with a shift, of
#' the lag and the peak time on the observation clock.
#' @param fit an [eb_fit()].
#' @param probs quantiles.
#' @param cores forked workers.
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' # posterior median and interval per person, for every model parameter
#' summ <- eb_individual_summary(fit)
#' head(summ)
#' @export
eb_individual_summary <- function(fit, probs = c(0.025, 0.5, 0.975), cores = 1L) {
  cols <- names(fit$support_atoms)[vapply(fit$support_atoms, is.numeric, logical(1))]
  rows <- .eb_par_lapply(seq_along(fit$ids), function(i) {
    pr <- .eb_patient_pairs(fit, i)
    vals <- lapply(stats::setNames(cols, cols), function(nm) fit$support_atoms[[nm]][pr$atom])
    if (!is.null(fit$lags)) { vals$lag <- pr$lag; vals$peak_time_obs <- fit$support_atoms$peak_time[pr$atom] - pr$lag }
    row <- data.frame(id = fit$ids[i], stringsAsFactors = FALSE)
    for (nm in names(vals)) {
      x <- vals[[nm]]; qq <- .eb_wquantile(x, pr$w, probs)
      row[[paste0(nm, "_mean")]] <- sum(pr$w * x)
      for (k in seq_along(probs)) row[[paste0(nm, "_q", format(probs[k] * 100, trim = TRUE))]] <- qq[k]
    }
    row
  }, cores)
  do.call(rbind, rows)
}

#' The fitted population G-hat as weighted atoms
#'
#' @param fit an [eb_fit()].
#' @param mass keep the heaviest atoms carrying this share of the weight.
#' @return list with `atoms`, `weights` (renormalised), `curves`.
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' pop <- eb_population(fit)
#' # the atoms carrying the population weight, heaviest first
#' head(pop$atoms)
#' head(pop$weights)
#' @export
eb_population <- function(fit, mass = 1 - 1e-5) {
  o <- order(fit$weights, decreasing = TRUE)
  n <- which(cumsum(fit$weights[o]) >= mass)[1L]; if (is.na(n)) n <- length(o)
  k <- o[seq_len(n)]
  list(atoms = fit$support_atoms[k, , drop = FALSE], weights = fit$weights[k] / sum(fit$weights[k]),
       curves = fit$support_curves[k, , drop = FALSE], times = fit$times)
}

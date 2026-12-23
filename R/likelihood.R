# ---- per-patient building blocks -------------------------------------------------
# Predictions of bank rows `C` at the patient's times shifted by `lag`
# (observation clock t -> ODE clock t + lag). M x J matrix.
.eb_patient_pred <- function(C, times, p, lag = 0, pre_value = NA_real_) {
  .eb_pred(C, times, p$t + lag, pre_value)
}

# Censored log-likelihood of every row of P (manuscript eq. 7).
.eb_patient_ll <- function(P, p, sigma) {
  M <- nrow(P); ll <- numeric(M)
  if (any(p$det)) {
    R <- P[, p$det, drop = FALSE] - rep(p$y[p$det], each = M)
    ll <- ll - sum(p$det) * (log(sigma) + 0.5 * log(2 * pi)) - rowSums(R * R) / (2 * sigma^2)
  }
  if (any(!p$det)) {
    Z <- (rep(p$lod[!p$det], each = M) - P[, !p$det, drop = FALSE]) / sigma
    ll <- ll + rowSums(matrix(stats::pnorm(Z, log.p = TRUE), nrow = M))
  }
  ll
}

# Censor-aware discrepancy (Supplementary Section S4), no sigma.
.eb_patient_disc <- function(P, p, w_detected = 5, w_censored = 1) {
  M <- nrow(P); d2 <- numeric(M)
  if (any(p$det)) { R <- P[, p$det, drop = FALSE] - rep(p$y[p$det], each = M); d2 <- d2 + w_detected * rowSums(R * R) }
  if (any(!p$det)) { R <- pmax(P[, !p$det, drop = FALSE] - rep(p$lod[!p$det], each = M), 0); d2 <- d2 + w_censored * rowSums(R * R) }
  d2
}

# R x M log-likelihoods over the lag grid (manuscript eq. 8 before mixing).
.eb_patient_ll_lags <- function(C, times, p, lags, sigma, pre_value) {
  out <- matrix(0, length(lags), nrow(C))
  for (r in seq_along(lags)) out[r, ] <- .eb_patient_ll(.eb_patient_pred(C, times, p, lags[r], pre_value), p, sigma)
  out
}

.eb_lag_logprior <- function(lags, lag_prior) {
  if (is.null(lag_prior)) return(rep(-log(length(lags)), length(lags)))
  if (length(lag_prior) != length(lags) || any(lag_prior < 0) || sum(lag_prior) <= 0) stop("lag_prior must be nonnegative weights, one per lag.", call. = FALSE)
  log(lag_prior / sum(lag_prior))
}

# ---- sufficient statistics for repeated sigma (no latent shift) -----------------
# Gaussian part: -n_det (log sigma + log(2 pi)/2) - S2 / (2 sigma^2), with
# S2_im = sum_j (y_ij - f_m(t_ij))^2 over detected rows; censored rows keep
# their predictions (usually few) for pnorm.
.eb_suffstats <- function(plist, C, times, pre_value, cores = 1L) {
  .eb_par_lapply(plist, function(p) {
    P <- .eb_patient_pred(C, times, p, 0, pre_value)
    M <- nrow(P)
    S2 <- if (any(p$det)) { R <- P[, p$det, drop = FALSE] - rep(p$y[p$det], each = M); rowSums(R * R) } else numeric(M)
    list(n_det = sum(p$det), S2 = S2, Pc = P[, !p$det, drop = FALSE], lod = p$lod[!p$det])
  }, cores)
}

.eb_ll_from_suffstats <- function(ss, sigma) {
  out <- t(vapply(ss, function(s) {
    ll <- -s$n_det * (log(sigma) + 0.5 * log(2 * pi)) - s$S2 / (2 * sigma^2)
    if (ncol(s$Pc)) ll <- ll + rowSums(matrix(stats::pnorm((rep(s$lod, each = nrow(s$Pc)) - s$Pc) / sigma, log.p = TRUE), nrow = nrow(s$Pc)))
    ll
  }, numeric(length(ss[[1L]]$S2))))
  if (length(ss) == 1L) out <- matrix(out, nrow = 1L)
  rownames(out) <- names(ss)
  out
}

# ---- cached lag likelihood (latent shift with sigma estimated) ------------------
# Per patient i, lag r and atom m the censored log-likelihood (.eb_patient_ll) is
#   -n_det (log sigma + log(2 pi)/2) - S2_irm / (2 sigma^2) + sum_{censored j} log Phi((lod_j - f_m(t_ij + lag_r)) / sigma);
# S2 and the censored margins lod_j - f_m(t_ij + lag_r) do not depend on sigma, so they are stored once and each sigma
# costs only arithmetic, pnorm and the log-sum-exp over lags. Same operations in the same order as the direct path,
# so the result is identical to .eb_patient_ll_lags (checked in the tests).
.eb_lag_cache <- function(plist, C, times, lags, pre_value, cores = 1L) {
  .eb_par_lapply(plist, function(p) {
    K <- nrow(C); R <- length(lags); nc <- sum(!p$det)
    S2 <- matrix(0, R, K); Mc <- if (nc) array(0, c(R, K, nc)) else NULL
    for (r in seq_len(R)) {
      P <- .eb_patient_pred(C, times, p, lags[r], pre_value)
      if (any(p$det)) { Rd <- P[, p$det, drop = FALSE] - rep(p$y[p$det], each = K); S2[r, ] <- rowSums(Rd * Rd) }
      if (nc) Mc[r, , ] <- rep(p$lod[!p$det], each = K) - P[, !p$det, drop = FALSE]
    }
    list(n_det = sum(p$det), S2 = S2, Mc = Mc, nc = nc)
  }, cores)
}

.eb_ll_from_lag_cache <- function(cache, sigma, lp, cores = 1L) {
  out <- do.call(rbind, .eb_par_lapply(cache, function(z) {
    ll <- -z$n_det * (log(sigma) + 0.5 * log(2 * pi)) - z$S2 / (2 * sigma^2)
    if (z$nc) ll <- ll + rowSums(stats::pnorm(z$Mc / sigma, log.p = TRUE), dims = 2L)
    .eb_col_lse(ll + lp)
  }, cores))
  rownames(out) <- names(cache)
  out
}

#' Patient-by-atom censored log-likelihood matrix
#'
#' Detected rows contribute `dnorm(y, f_m(t), sigma, log = TRUE)`, censored rows
#' `pnorm(lod, f_m(t), sigma, log.p = TRUE)` (manuscript eq. 7). With `lags`,
#' the latent shift is integrated out under `lag_prior`:
#' `L_im = sum_r w_r L_i(m, lag_r)` (eq. 8), on the log scale.
#'
#' @param data an [eb_data()].
#' @param bank an [eb_build_bank()].
#' @param sigma residual SD (analysis scale).
#' @param atoms optional row indices of the bank (default: all).
#' @param lags optional numeric grid of candidate shifts (>= 0).
#' @param lag_prior optional weights over `lags` (default uniform).
#' @param cores forked workers.
#' @return matrix, patients x atoms.
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 200, seed = 1, design = design)
#' data   <- eb_data(emism_example$data[emism_example$data$id %in%
#'                                      unique(emism_example$data$id)[1:5], ],
#'                   id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#'
#' # one row per person, one column per bank curve; censoring enters through pnorm
#' loglik <- eb_loglik_matrix(data, bank, sigma = 0.5)
#' dim(loglik)
#' @export
eb_loglik_matrix <- function(data, bank, sigma, atoms = NULL, lags = NULL, lag_prior = NULL, cores = 1L) {
  .eb_validate_bank(bank)
  if (!inherits(data, "eb_data")) stop("data must come from eb_data().", call. = FALSE)
  C <- if (is.null(atoms)) bank$curves else bank$curves[atoms, , drop = FALSE]
  plist <- .eb_split(data)
  rows <- if (is.null(lags)) {
    .eb_par_lapply(plist, function(p) .eb_patient_ll(.eb_patient_pred(C, bank$times, p, 0, bank$pre_value), p, sigma), cores)
  } else {
    lp <- .eb_lag_logprior(lags, lag_prior)
    .eb_par_lapply(plist, function(p) .eb_col_lse(.eb_patient_ll_lags(C, bank$times, p, lags, sigma, bank$pre_value) + lp), cores)
  }
  out <- do.call(rbind, rows)
  dimnames(out) <- list(names(plist), bank$atoms$atom_id[if (is.null(atoms)) seq_len(nrow(bank$atoms)) else atoms])
  out
}

#' Censor-aware screening discrepancy matrix (Supplementary Section S4)
#'
#' `d2_im = sum_det w_D (f_m(t) - y)^2 + sum_cens w_C max(f_m(t) - l, 0)^2`; with a
#' latent shift it is minimised over the lag grid.
#' @inheritParams eb_loglik_matrix
#' @param w_detected,w_censored the weights (default 5, 1).
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 200, seed = 1, design = design)
#' data   <- eb_data(emism_example$data[emism_example$data$id %in%
#'                                      unique(emism_example$data$id)[1:5], ],
#'                   id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#'
#' # the cheap screening distance: detected points count more than censored ones
#' d <- eb_discrepancy_matrix(data, bank)
#' dim(d)
#' @export
eb_discrepancy_matrix <- function(data, bank, w_detected = 5, w_censored = 1, lags = NULL, cores = 1L) {
  .eb_validate_bank(bank)
  plist <- .eb_split(data)
  lg <- if (is.null(lags)) 0 else lags
  rows <- .eb_par_lapply(plist, function(p) {
    best <- rep(Inf, nrow(bank$curves))
    for (L in lg) best <- pmin(best, .eb_patient_disc(.eb_patient_pred(bank$curves, bank$times, p, L, bank$pre_value), p, w_detected, w_censored))
    best
  }, cores)
  out <- do.call(rbind, rows)
  dimnames(out) <- list(names(plist), bank$atoms$atom_id)
  out
}

#' Fit eMISM (Step 1: population and individual posteriors)
#'
#' Manuscript Sections 2.2-2.4:
#' 1. screening: each patient keeps the `screening_keep` (A) bank atoms most
#'    compatible with their data, by the censor-aware discrepancy
#'    (`screening = "discrepancy"`, package default, sigma-free) or by the
#'    censored log-likelihood at `sigma` (`"loglik"`, used in the simulations);
#'    with a latent shift the discrepancy is minimised over the lag grid and the
#'    log-likelihood is the lag-marginal (eq. 8);
#' 2. support: the unique kept atoms; their selection counts initialise the weights (p0 ~ c_m + 1e-6);
#' 3. weights: entropy-regularised NPMLE on the support (eq. 11), by the interior-point method (default since
#'    0.2.0; see [eb_fit_weights()]), optionally with sigma estimated jointly (Algorithm 1). With a latent shift
#'    and sigma estimated, everything in the lag-marginal likelihood that does not depend on sigma (sums of squared
#'    residuals of detected values and censored margins, per patient x lag x atom) is computed once and reused for
#'    every sigma the search tries (`cache_lags`); the likelihood is identical to the direct computation;
#' 4. posteriors q_im = p_m L_im / sum_a p_a L_ia; with a shift, the posterior
#'    over lags is also returned.
#'
#' @param data an [eb_data()].
#' @param bank an [eb_build_bank()].
#' @param sigma residual SD, or the starting value when `estimate_sigma = TRUE`.
#' @param lambda entropy weight (default 1).
#' @param screening_keep atoms kept per patient (A).
#' @param screening `"discrepancy"` or `"loglik"`.
#' @param w_detected,w_censored discrepancy weights (5, 1).
#' @param estimate_sigma estimate sigma jointly (Algorithm 1).
#' @param sigma_bounds search interval for sigma.
#' @param lags optional lag grid (latent time shift, Sections 2.1-2.3); observation
#'   time t is ODE time t + lag.
#' @param lag_prior optional prior weights over `lags` (default uniform).
#' @param cores forked workers.
#' @param tolerance,max_iterations weight-optimiser controls (`NULL` tolerance: the solver's default).
#' @param weight_method `"ipm"` (interior point, default) or `"lbfgs"` (the 0.1.0 solvers, for reproducing old runs).
#' @param cache_lags with `lags` and `estimate_sigma = TRUE`, cache the sigma-free parts of the lag likelihood.
#' @param cache_max_gb largest cache (GB) to build; above it the likelihood is recomputed for every sigma.
#' @return an `eb_fit`.
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' fit
#' # the effective support is how many bank curves carry the population weight
#' fit$effective_support
#' @export
eb_fit <- function(data, bank, sigma, lambda = 1, screening_keep = 200L,
                   screening = c("discrepancy", "loglik"), w_detected = 5, w_censored = 1,
                   estimate_sigma = FALSE, sigma_bounds = c(0.1, 3), lags = NULL, lag_prior = NULL,
                   cores = 1L, tolerance = NULL, max_iterations = 5000L, weight_method = c("ipm", "lbfgs"),
                   cache_lags = TRUE, cache_max_gb = 8) {
  weight_method <- match.arg(weight_method)
  t_start <- proc.time()[["elapsed"]]
  screening <- match.arg(screening)
  .eb_validate_bank(bank)
  if (!inherits(data, "eb_data")) stop("data must come from eb_data().", call. = FALSE)
  if (!is.null(lags) && (any(lags < 0) || is.unsorted(lags))) stop("lags must be an increasing grid of nonnegative shifts.", call. = FALSE)
  plist <- .eb_split(data)
  lp <- if (is.null(lags)) NULL else .eb_lag_logprior(lags, lag_prior)
  keep <- min(as.integer(screening_keep), nrow(bank$atoms))

  # 1. screening, patient by patient over the whole bank
  kept <- .eb_par_lapply(plist, function(p) {
    score <- if (screening == "discrepancy") {
      best <- rep(Inf, nrow(bank$curves))
      for (L in if (is.null(lags)) 0 else lags) best <- pmin(best, .eb_patient_disc(.eb_patient_pred(bank$curves, bank$times, p, L, bank$pre_value), p, w_detected, w_censored))
      -best
    } else if (is.null(lags)) {
      .eb_patient_ll(.eb_patient_pred(bank$curves, bank$times, p, 0, bank$pre_value), p, sigma)
    } else {
      .eb_col_lse(.eb_patient_ll_lags(bank$curves, bank$times, p, lags, sigma, bank$pre_value) + lp)
    }
    order(score, decreasing = TRUE)[seq_len(keep)]
  }, cores)

  # 2. pooled unique support
  pooled <- sort(unique(unlist(kept, use.names = FALSE)))
  counts <- tabulate(unlist(kept, use.names = FALSE), nbins = nrow(bank$atoms))[pooled]
  Cs <- bank$curves[pooled, , drop = FALSE]

  # 3. likelihood on the support, as a function of sigma
  if (is.null(lags)) {
    ss <- .eb_suffstats(plist, Cs, bank$times, bank$pre_value, cores)
    llfun <- function(s) .eb_ll_from_suffstats(ss, s)
  } else {
    lag_cache <- NULL
    if (estimate_sigma && cache_lags) {
      gb <- sum(vapply(plist, function(p) length(lags) * nrow(Cs) * (1 + sum(!p$det)) * 8 / 1e9, 0))
      if (gb <= cache_max_gb) lag_cache <- .eb_lag_cache(plist, Cs, bank$times, lags, bank$pre_value, cores)
    }
    llfun <- if (!is.null(lag_cache)) function(s) .eb_ll_from_lag_cache(lag_cache, s, lp, cores) else function(s) {
      out <- do.call(rbind, .eb_par_lapply(plist, function(p) .eb_col_lse(.eb_patient_ll_lags(Cs, bank$times, p, lags, s, bank$pre_value) + lp), cores))
      rownames(out) <- names(plist); out
    }
  }
  sigma_fit <- NULL
  if (estimate_sigma) {
    jf <- .eb_joint_sigma(llfun, lambda, sigma, sigma_bounds, counts + 1e-6, max_weight_iterations = max_iterations, method = weight_method)
    if (jf$at_bound) warning("Estimated sigma is at a bound of sigma_bounds.", call. = FALSE)
    sigma_final <- jf$sigma; LL <- jf$loglik; pop <- jf$pop
    sigma_fit <- list(start = sigma, bounds = sigma_bounds, converged = jf$converged, trace = jf$trace, at_bound = jf$at_bound)
  } else {
    sigma_final <- sigma; LL <- llfun(sigma)
    pop <- eb_fit_weights(LL, lambda, counts + 1e-6, tolerance, max_iterations, method = weight_method)
  }
  colnames(LL) <- bank$atoms$atom_id[pooled]

  # 4. lag posteriors P(lag_r | Y_i) = sum_m p_m w_r L_i(m, r) / sum_{m, r'} ...
  lag_post <- NULL
  if (!is.null(lags)) {
    lw <- log(pmax(pop$weights, 1e-300))
    lag_post <- do.call(rbind, .eb_par_lapply(plist, function(p) {
      J <- .eb_patient_ll_lags(Cs, bank$times, p, lags, sigma_final, bank$pre_value) + lp + rep(lw, each = length(lags))
      r <- .eb_row_lse(J); exp(r - .eb_row_lse(matrix(r, nrow = 1L)))
    }, cores))
    dimnames(lag_post) <- list(names(plist), format(lags, trim = TRUE))
  }
  structure(list(
    ids = names(plist), sigma = sigma_final, sigma_fit = sigma_fit, lambda = lambda,
    screening = screening, screening_keep = keep, kept = kept,
    support_index = pooled, support_atoms = bank$atoms[pooled, , drop = FALSE], support_curves = Cs,
    selection_counts = counts, loglik = LL, weights = pop$weights, posterior = pop$posterior,
    lags = lags, lag_logprior = lp, lag_posterior = lag_post,
    times = bank$times, pre_value = bank$pre_value, par_names = bank$par_names,
    converged = pop$converged, iterations = pop$iterations, objective = pop$objective,
    optimizer_message = pop$message, effective_support = pop$effective_support, active_support = pop$active_support,
    weight_method = weight_method, certificate = pop$certificate,
    data = data, seconds = proc.time()[["elapsed"]] - t_start), class = "eb_fit")
}

#' @export
print.eb_fit <- function(x, ...) {
  cat("<eb_fit> ", length(x$ids), " patients; support ", length(x$weights), " atoms (",
      x$active_support, " active, effective ", round(x$effective_support, 1), ")\n", sep = "")
  cat("lambda = ", x$lambda, "; sigma = ", signif(x$sigma, 5), if (!is.null(x$sigma_fit)) " (estimated)" else " (fixed)",
      "; screening = ", x$screening, " (A = ", x$screening_keep, ")",
      if (!is.null(x$lags)) paste0("; latent shift on [", min(x$lags), ", ", max(x$lags), "]"), "; converged = ", x$converged,
      "; ", round(x$seconds, 1), " s\n", sep = "")
  invisible(x)
}

#' Marginal log-likelihood of a fit
#' @param fit an [eb_fit()].
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' # the fitted population's marginal log-likelihood, for comparing fits
#' eb_marginal_loglik(fit)
#' @export
eb_marginal_loglik <- function(fit) sum(.eb_row_lse(.eb_add_cols(fit$loglik, log(pmax(fit$weights, 1e-300)))))

#' Functional phenotypes: the trajectory dendrogram (manuscript Section 2.5)
#'
#' Retained trajectories K_q: the heaviest atoms carrying `mass` (q, default
#' 0.99), weights renormalised. Trajectories are clipped at the limit,
#' f~ = max(f, lod), compared by the trapezoid-weighted L2 distance and
#' clustered by complete linkage. K is the smallest value with retained
#' heterogeneity R(K) = 1 - D(K)/D(1) >= `retention` (r0, default 0.95), where
#' D(K) is the weighted within-phenotype distortion. Each phenotype is
#' represented by its weighted medoid, an actual (unclipped) ODE trajectory.
#' With a latent shift (`align = "peak"`) every trajectory is aligned at its own
#' peak, s = tau - tau_peak, and compared over the window `s_window`.
#' Phenotypes are labelled in order of medoid peak time.
#'
#' @param fit an [eb_fit()].
#' @param lod the clipping limit l* (analysis scale).
#' @param mass,retention q and r0.
#' @param max_atoms optional cap on retained atoms (heaviest kept).
#' @param k_max optional cap on K.
#' @param align `"none"` or `"peak"`.
#' @param s_window `c(lower, upper)` of the peak-aligned window (needed for `align = "peak"`).
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' # the curves carrying 99% of the weight, clustered into phenotypes
#' ph <- eb_phenotypes(fit, lod = 2.66)
#' ph$K
#' head(ph$summary)
#'
#' # K comes from the 95% retained-heterogeneity rule
#' head(ph$selection)
#' @export
eb_phenotypes <- function(fit, lod, mass = 0.99, retention = 0.95, max_atoms = NULL, k_max = 40L,
                          align = c("none", "peak"), s_window = NULL) {
  align <- match.arg(align)
  ord <- order(fit$weights, decreasing = TRUE)
  cross <- which(cumsum(fit$weights[ord]) >= mass)[1L]; if (is.na(cross)) cross <- length(ord)
  if (!is.null(max_atoms)) cross <- min(cross, as.integer(max_atoms))
  keep <- ord[seq_len(cross)]
  retained_mass <- sum(fit$weights[keep]); w <- fit$weights[keep] / retained_mass
  step <- diff(fit$times[1:2])
  if (align == "none") {
    grid <- fit$times
    curves <- fit$support_curves[keep, , drop = FALSE]
  } else {
    if (is.null(s_window)) stop("align = 'peak' needs s_window.", call. = FALSE)
    grid <- seq(s_window[1L], s_window[2L], by = step)
    tp <- fit$support_atoms$peak_time[keep]
    curves <- t(vapply(seq_along(keep), function(j) .eb_pred(fit$support_curves[keep[j], , drop = FALSE], fit$times,
                                                             pmin(pmax(grid + tp[j], -Inf), max(fit$times)), fit$pre_value)[1L, ],
                       numeric(length(grid))))
    if (length(keep) == 1L) curves <- matrix(curves, nrow = 1L)
  }
  clipped <- pmax(curves, lod)
  scaled <- clipped * rep(sqrt(.eb_trap_weights(grid)), each = nrow(clipped))
  n <- nrow(scaled)
  distortion <- function(cl, k) sum(vapply(seq_len(k), function(h) {
    ix <- which(cl == h); lw <- w[ix]
    ctr <- colSums(scaled[ix, , drop = FALSE] * lw) / sum(lw)
    sum(lw * rowSums((scaled[ix, , drop = FALSE] - rep(ctr, each = length(ix)))^2))
  }, numeric(1)))
  if (n == 1L) {
    cl <- 1L; k_hat <- 1L; hc <- NULL; D2 <- matrix(0, 1L, 1L)
    selection <- data.frame(K = 1L, distortion = 0, retained_heterogeneity = 1)
  } else {
    d <- stats::dist(scaled); hc <- stats::hclust(d, method = "complete"); D2 <- as.matrix(d)^2
    d1 <- distortion(rep(1L, n), 1L); rows <- list(); k_hat <- NA_integer_
    for (k in seq_len(min(n, k_max))) {
      dk <- distortion(stats::cutree(hc, k), k)
      ret <- if (d1 <= .Machine$double.eps) 1 else 1 - dk / d1
      rows[[k]] <- data.frame(K = k, distortion = dk, retained_heterogeneity = ret)
      if (ret >= retention) { k_hat <- k; break }
    }
    selection <- do.call(rbind, rows)
    if (is.na(k_hat)) k_hat <- min(n, k_max)
    cl <- stats::cutree(hc, k_hat)
  }
  med <- vapply(seq_len(k_hat), function(h) { ix <- which(cl == h); ix[which.min(vapply(ix, function(a) sum(w[ix] * D2[a, ix]), numeric(1)))] }, integer(1))
  relabel <- order(order(fit$support_atoms$peak_time[keep[med]], -fit$support_atoms$peak_value[keep[med]]))
  cl <- relabel[cl]; med[relabel] <- med
  summary <- do.call(rbind, lapply(seq_len(k_hat), function(h) {
    ix <- which(cl == h); a <- keep[med[h]]
    data.frame(phenotype = h, population_mass = sum(fit$weights[keep[ix]]), conditional_mass = sum(w[ix]), n_support = length(ix),
               medoid_support_index = a, medoid_atom = fit$support_atoms$atom_id[a],
               medoid_peak_time = fit$support_atoms$peak_time[a], medoid_peak_value = fit$support_atoms$peak_value[a])
  }))
  structure(list(keep = keep, weights = w, retained_mass = retained_mass, grid = grid, align = align, lod = lod,
                 curves = curves, clipped = clipped, hclust = hc, K = k_hat, cluster = cl, medoid_row = med,
                 selection = selection, summary = summary), class = "eb_phenotypes")
}

#' @export
print.eb_phenotypes <- function(x, ...) {
  cat("<eb_phenotypes> K = ", x$K, "; ", length(x$keep), " atoms retained (mass ", signif(x$retained_mass, 4), "); clipped at ",
      signif(x$lod, 4), if (x$align == "peak") "; peak-aligned", "\n", sep = "")
  print(x$summary[, c("phenotype", "population_mass", "n_support", "medoid_peak_time", "medoid_peak_value")], row.names = FALSE)
  invisible(x)
}

#' Soft phenotype membership (manuscript Section 2.5)
#'
#' a_ih = sum of q_im over retained atoms in phenotype h; r_i = sum_h a_ih;
#' pi_ih = a_ih / r_i. Reports the dominant phenotype, its probability, the
#' membership entropy H_i and exp(H_i).
#' @param fit an [eb_fit()].
#' @param phenotypes an [eb_phenotypes()] from `fit`.
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' ph  <- eb_phenotypes(fit, lod = 2.66)
#' mem <- eb_membership(fit, ph)
#' # each person's probability of belonging to each phenotype
#' head(mem$probabilities)
#'
#' # and the phenotype each person is most likely to belong to
#' head(mem$summary)
#' @export
eb_membership <- function(fit, phenotypes) {
  A <- vapply(seq_len(phenotypes$K), function(h) rowSums(fit$posterior[, phenotypes$keep[phenotypes$cluster == h], drop = FALSE]),
              numeric(length(fit$ids)))
  if (is.null(dim(A))) A <- matrix(A, nrow = length(fit$ids))
  r <- rowSums(A); P <- A / r
  ent <- -rowSums(ifelse(P > 0, P * log(P), 0))
  probs <- data.frame(id = fit$ids, retained_posterior_mass = r, stats::setNames(as.data.frame(P), paste0("P", seq_len(phenotypes$K))), check.names = FALSE)
  summary <- data.frame(id = fit$ids, dominant_phenotype = max.col(P, ties.method = "first"), dominant_probability = apply(P, 1L, max),
                        membership_entropy = ent, effective_phenotypes = exp(ent), retained_posterior_mass = r)
  list(probabilities = probs, summary = summary)
}

#' Medoid features: peak time and height, onset and end above the limit, duration, area above the limit
#' @param fit an [eb_fit()].
#' @param phenotypes an [eb_phenotypes()].
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' ph <- eb_phenotypes(fit, lod = 2.66)
#' # peak height and timing, and days above the LOD, for each phenotype
#' eb_phenotype_features(fit, ph)
#' @export
eb_phenotype_features <- function(fit, phenotypes) {
  trap <- function(x, y) sum(diff(x) * (y[-length(y)] + y[-1L]) / 2)
  do.call(rbind, lapply(seq_len(phenotypes$K), function(h) {
    a <- phenotypes$summary$medoid_support_index[h]
    y <- fit$support_curves[a, ]; t <- fit$times; above <- y > phenotypes$lod
    onset <- if (any(above)) min(t[above]) else NA_real_; end <- if (any(above)) max(t[above]) else NA_real_
    data.frame(phenotype = h, population_mass = phenotypes$summary$population_mass[h], peak_time = t[which.max(y)], peak_value = max(y),
               onset = onset, end = end, duration = end - onset, auc_above_lod = trap(t, pmax(y - phenotypes$lod, 0)),
               fit$support_atoms[a, intersect(fit$par_names, names(fit$support_atoms)), drop = FALSE], row.names = NULL)
  }))
}

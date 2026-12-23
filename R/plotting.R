.eb_need_ggplot <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("This plot needs the ggplot2 package: install.packages('ggplot2').", call. = FALSE)
}

#' Plot individual reconstructions with their data
#'
#' Posterior mean trajectory and pointwise 95% band for each patient, with the
#' observations (filled: detected; open triangles: below the limit).
#'
#' @param fit an [eb_fit()].
#' @param ids patient ids to show (default: the first 12).
#' @param times output times (passed to [eb_reconstruct()]).
#' @param truth optional data frame with columns `id`, `time`, `value` of true
#'   curves (simulations), drawn as a dashed black line.
#' @param lod optional limit of detection, drawn as a dotted line.
#' @param ncol facet columns.
#' @return a ggplot object.
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   eb_plot_individual(fit, ids = fit$ids[1:4], lod = 2.66)
#' }
#' @export
eb_plot_individual <- function(fit, ids = utils::head(fit$ids, 12L), times = NULL, truth = NULL, lod = NULL, ncol = 4L) {
  .eb_need_ggplot()
  rec <- eb_reconstruct(fit, ids = ids, times = times)
  obs <- fit$data[fit$data$patient_id %in% ids, , drop = FALSE]
  obs$status <- ifelse(obs$detected, "detected", "below LOD")
  obs$id <- obs$patient_id
  lev <- as.character(ids); rec$id <- factor(rec$id, lev); obs$id <- factor(obs$id, lev)
  p <- ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = rec, ggplot2::aes(.data$time, ymin = .data$q2.5, ymax = .data$q97.5), fill = "#2b74d9", alpha = 0.2) +
    ggplot2::geom_line(data = rec, ggplot2::aes(.data$time, .data$mean), colour = "#2b74d9", linewidth = 0.7)
  if (!is.null(truth)) {
    truth <- truth[truth$id %in% ids, , drop = FALSE]; truth$id <- factor(truth$id, lev)
    p <- p + ggplot2::geom_line(data = truth, ggplot2::aes(.data$time, .data$value), colour = "black", linetype = "dashed", linewidth = 0.5)
  }
  if (!is.null(lod)) p <- p + ggplot2::geom_hline(yintercept = lod, linetype = "dotted")
  p + ggplot2::geom_point(data = obs, ggplot2::aes(.data$time, .data$observed, shape = .data$status), size = 1.6) +
    ggplot2::scale_shape_manual(values = c(detected = 16, `below LOD` = 6), name = NULL) +
    ggplot2::facet_wrap(~id, ncol = ncol) + ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank()) +
    ggplot2::labs(x = if (is.null(fit$lags)) "Days since infection" else "Days since first positive test", y = "log10 viral load")
}

#' Plot the fitted population of trajectories
#'
#' Pointwise weighted quantiles of the fitted population of curves: median,
#' 50% and 95% bands. Optionally overlays the phenotype medoids.
#'
#' @param fit an [eb_fit()].
#' @param phenotypes optional [eb_phenotypes()] whose medoid curves are drawn.
#' @param lod optional limit of detection (dotted line).
#' @param xlim,ylim optional axis ranges (`ylim` defaults to `c(0, NA)`, since
#'   curves are floored far below any detection limit).
#' @return a ggplot object.
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' bank   <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' data   <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                   censored = "censored", lod = "lod")
#' fit    <- eb_fit(data, bank, sigma = 0.5)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   eb_plot_population(fit, lod = 2.66)
#' }
#' @export
eb_plot_population <- function(fit, phenotypes = NULL, lod = NULL, xlim = NULL, ylim = c(0, NA)) {
  .eb_need_ggplot()
  pop <- eb_population(fit)
  q <- t(vapply(seq_along(pop$times), function(j) .eb_wquantile(pop$curves[, j], pop$weights, c(0.025, 0.25, 0.5, 0.75, 0.975)), numeric(5)))
  B <- data.frame(time = pop$times, lo = q[, 1], q25 = q[, 2], med = q[, 3], q75 = q[, 4], hi = q[, 5])
  p <- ggplot2::ggplot(B, ggplot2::aes(.data$time)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = "#2b74d9", alpha = 0.15) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$q25, ymax = .data$q75), fill = "#2b74d9", alpha = 0.3) +
    ggplot2::geom_line(ggplot2::aes(y = .data$med), colour = "#2b74d9", linewidth = 0.8)
  if (!is.null(phenotypes)) {
    M <- do.call(rbind, lapply(seq_len(phenotypes$K), function(h) {
      a <- phenotypes$summary$medoid_support_index[h]
      data.frame(time = fit$times, value = fit$support_curves[a, ],
                 phenotype = sprintf("P%d (%.0f%%)", h, 100 * phenotypes$summary$population_mass[h]))
    }))
    p <- p + ggplot2::geom_line(data = M, ggplot2::aes(.data$time, .data$value, colour = .data$phenotype), linewidth = 0.7) +
      ggplot2::labs(colour = "Phenotype medoid")
  }
  if (!is.null(lod)) p <- p + ggplot2::geom_hline(yintercept = lod, linetype = "dotted")
  if (!is.null(ylim) && is.na(ylim[2L])) ylim[2L] <- max(B$hi, if (!is.null(phenotypes)) max(fit$support_curves[phenotypes$summary$medoid_support_index, ])) + 0.3
  p <- p + ggplot2::coord_cartesian(xlim = xlim, ylim = ylim)
  p + ggplot2::theme_bw(base_size = 10) + ggplot2::theme(panel.grid.minor = ggplot2::element_blank()) +
    ggplot2::labs(x = "Days since infection", y = "log10 viral load")
}

#' Plot the retained heterogeneity curve R(K)
#'
#' @param phenotypes an [eb_phenotypes()].
#' @param retention the threshold used to choose K (dotted line).
#' @return a ggplot object.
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
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   # where the retained-heterogeneity curve crosses 0.95
#'   eb_plot_retention(ph)
#' }
#' @export
eb_plot_retention <- function(phenotypes, retention = 0.95) {
  .eb_need_ggplot()
  s <- phenotypes$selection
  ggplot2::ggplot(s, ggplot2::aes(.data$K, .data$retained_heterogeneity)) +
    ggplot2::geom_hline(yintercept = retention, linetype = "dotted") + ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::geom_point(data = s[s$K == phenotypes$K, ], colour = "#c0392b", size = 3) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::theme_bw(base_size = 10) +
    ggplot2::labs(x = "Number of phenotypes K", y = "Retained heterogeneity R(K)")
}

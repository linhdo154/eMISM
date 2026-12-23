# ---- Latin hypercube (manuscript Section 2.4.1) --------------------------------
# u_mk = (pi_k(m) + U_mk) / n with a random permutation pi_k of {0, ..., n-1};
# one permutation then one uniform vector per column (same draw order as the
# code used in the paper, so seeds reproduce its banks).
.eb_lhs_unit <- function(n, dimension) {
  result <- matrix(NA_real_, nrow = n, ncol = dimension)
  for (j in seq_len(dimension)) {
    strata <- sample.int(n, size = n, replace = FALSE) - 1L
    result[, j] <- (strata + stats::runif(n)) / n
  }
  result
}

#' Box design: Latin hypercube on the parameter box (manuscript Section 2.4.1)
#'
#' eta_mk = a_k + u_mk (b_k - a_k) on the sampling scale; theta = eta or 10^eta.
#' @param params an [eb_params()].
#' @examples
#' # a one-compartment model with first-order elimination
#' rhs   <- function(time, state, pars) list(-pars[["k"]] * state[[1L]])
#' pars  <- eb_params(lower = c(k = 0.05, C0 = 10), upper = c(k = 1, C0 = 1000),
#'                    scale = "log10")
#' model <- eb_model_spec(rhs = rhs, params = pars,
#'                        init = function(p) c(C = p[["C0"]]), output = "C",
#'                        times = seq(0, 10, by = 0.5), link = "log10", floor = 1e-3)
#' design <- eb_design_box(pars)
#' design
#' # the design maps the unit cube onto the parameter space
#' design$map(matrix(c(0.5, 0.5), nrow = 1))
#' @export
eb_design_box <- function(params) {
  if (!inherits(params, "eb_params")) stop("params must come from eb_params().", call. = FALSE)
  a <- ifelse(params$scale == "log10", log10(params$lower), params$lower)
  b <- ifelse(params$scale == "log10", log10(params$upper), params$upper)
  coord_names <- ifelse(params$scale == "log10", paste0("log10_", params$names), params$names)
  map <- function(U) {
    eta <- sweep(sweep(U, 2L, b - a, "*"), 2L, a, "+")
    colnames(eta) <- coord_names
    theta <- eta
    theta[, params$scale == "log10"] <- 10^eta[, params$scale == "log10"]
    colnames(theta) <- params$names
    list(theta = as.data.frame(theta), coords = as.data.frame(eta), ok = rep(TRUE, nrow(U)))
  }
  structure(list(type = "box", dimension = length(params$names), coord_names = coord_names, map = map,
                 key = paste("box", paste(params$names, format(params$lower, digits = 15), format(params$upper, digits = 15),
                                          params$scale, collapse = ";"))), class = "eb_design")
}

#' User-supplied design
#'
#' @param coord_names names of the design coordinates.
#' @param map `function(U)` taking an n x d matrix on the unit cube `[0, 1]^d` and returning
#'   `list(theta = data.frame of free ODE parameters, coords = data.frame, ok = logical)`.
#' @param key a string that identifies the design for bank caching.
#' @examples
#' # search the half-life directly instead of the rate constant
#' design <- eb_design_custom(
#'   coord_names = c("log10_halflife", "log10_C0"),
#'   map = function(U) {
#'     data.frame(k  = log(2) / 10^(U[, 1L] * 2 - 1),
#'                C0 = 10^(U[, 2L] * 2 + 1))
#'   },
#'   key = "halflife-C0")
#' design
#' design$map(matrix(c(0.5, 0.5), nrow = 1))
#' @export
eb_design_custom <- function(coord_names, map, key) {
  structure(list(type = "custom", dimension = length(coord_names), coord_names = coord_names, map = map, key = key),
            class = "eb_design")
}

#' Identifiable design for the eclipse model
#'
#' The hypercube is drawn on the quantities the viral load identifies, not on
#' the rate constants: doubling time Td (log-uniform), peak capacity
#' log10 K = log10(p T0 / c), infected-cell death rate delta, and (optionally)
#' log10 V0. The rate constants follow from the linearisation at the
#' infection-free state, (r + k)(r + delta)(r + c) = beta T0 k p with
#' r = ln 2 / Td:  p = K c / T0 and beta = (r + k)(r + delta)(r + c) / (k K c).
#' Every atom therefore has R0 > 1 by construction.
#'
#' @param Td,log10_K,delta,log10_V0 ranges `c(lower, upper)`; `log10_V0 = NULL`
#'   when V0 is fixed in the model.
#' @param k,c,T0 the model constants (must match the model).
#' @examples
#' # the three coordinates the data identify, rather than (beta, delta, p)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' design
#' # each row of the unit cube becomes a (beta, delta, p, V0) parameter set
#' design$map(matrix(c(0.5, 0.5, 0.5, 0.5), nrow = 1))
#' @export
eb_design_eclipse_identifiable <- function(Td = c(0.3, 3), log10_K = c(3, 9.5), delta = c(0.05, 5),
                                           log10_V0 = c(0, 3), k = 4, c = 10, T0 = 1e7) {
  free_v0 <- !is.null(log10_V0)
  coord_names <- c("Td", "log10_K", "delta", if (free_v0) "log10_V0")
  map <- function(U) {
    Tdv <- 10^(log10(Td[1L]) + U[, 1L] * diff(log10(Td)))
    lK <- log10_K[1L] + U[, 2L] * diff(log10_K)
    dl <- delta[1L] + U[, 3L] * diff(delta)
    r <- log(2) / Tdv; K <- 10^lK
    p <- K * c / T0
    beta <- (r + k) * (r + dl) * (r + c) / (k * K * c)
    theta <- data.frame(beta = beta, delta = dl, p = p)
    coords <- data.frame(Td = Tdv, log10_K = lK, delta = dl)
    if (free_v0) {
      lv <- log10_V0[1L] + U[, 4L] * diff(log10_V0)
      theta$V0 <- 10^lv; coords$log10_V0 <- lv
    }
    list(theta = theta, coords = coords, ok = is.finite(beta) & beta > 0)
  }
  structure(list(type = "eclipse_identifiable", dimension = length(coord_names), coord_names = coord_names, map = map,
                 key = paste("eclipse_identifiable", paste(c(Td, log10_K, delta, log10_V0, k, c, T0), collapse = ","))),
            class = "eb_design")
}

.eb_model_key <- function(model, design, size, seed) {
  paste(size, seed, design$key,
        paste(model$par_names, collapse = ","),
        paste(names(model$fixed), format(model$fixed, digits = 15), collapse = ","),
        paste(format(range(model$times), digits = 15), length(model$times), collapse = ","),
        paste(format(unlist(model$solver_control), digits = 15), collapse = ","),
        model$link, model$floor, model$state_floor,
        paste(deparse(model$rhs), collapse = ""), paste(deparse(model$init), collapse = ""),
        paste(deparse(model$output), collapse = ""), sep = "|")
}

#' Build the trajectory bank (manuscript Section 2.4.1)
#'
#' Draws a Latin hypercube of `size` candidates on the design, solves each with
#' lsoda on the model grid, and keeps the admissible solves.
#'
#' @param model an [eb_model_spec()].
#' @param size number of candidate atoms.
#' @param seed integer seed.
#' @param design an `eb_design`; defaults to [eb_design_box()] on `model$params`.
#' @param cores forked workers (macOS/Linux).
#' @return an `eb_bank` with `$atoms` (id, design coordinates, natural
#'   parameters, peak value and time), `$curves` (atoms x grid, analysis scale), `$times`.
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' # a real analysis uses a far larger bank; 400 keeps the example quick
#' bank <- eb_build_bank(model, size = 400, seed = 1, design = design)
#' bank
#' dim(bank$curves)
#' @export
eb_build_bank <- function(model, size, seed, design = NULL, cores = 1L) {
  if (!inherits(model, "eb_model")) stop("model must be an eb_model.", call. = FALSE)
  if (is.null(design)) {
    if (is.null(model$params)) stop("This model has no box (params given as names); supply a design.", call. = FALSE)
    design <- eb_design_box(model$params)
  }
  set.seed(seed)
  U <- .eb_lhs_unit(n = size, dimension = design$dimension)       # whole design drawn before solving
  mp <- design$map(U)
  theta <- mp$theta
  if (!all(model$par_names %in% names(theta))) stop("The design does not return every free parameter.", call. = FALSE)
  idx <- seq_len(size)
  chunks <- split(idx, ceiling(idx / ceiling(size / max(1L, as.integer(cores) * 8L))))
  res <- .eb_par_lapply(chunks, function(ix) lapply(ix, function(i) {
    if (!mp$ok[i]) return(NULL)
    eb_solve(model, unlist(theta[i, model$par_names]))
  }), cores)
  sol <- unlist(res, recursive = FALSE)
  good <- !vapply(sol, is.null, logical(1))
  if (!any(good)) stop("No bank trajectories were solved successfully.", call. = FALSE)
  curves <- do.call(rbind, sol[good])
  colnames(curves) <- format(model$times, trim = TRUE, scientific = FALSE)
  ip <- max.col(curves, ties.method = "first")
  atoms <- data.frame(atom_id = sprintf("A%06d", seq_len(sum(good))), mp$coords[good, , drop = FALSE],
                      theta[good, model$par_names, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
  atoms <- atoms[, !duplicated(names(atoms)), drop = FALSE]
  atoms$peak_value <- curves[cbind(seq_len(nrow(curves)), ip)]
  atoms$peak_time <- model$times[ip]
  rownames(atoms) <- NULL
  structure(list(seed = as.integer(seed), requested_size = as.integer(size), successful_size = nrow(atoms),
                 times = model$times, atoms = atoms, curves = curves, par_names = model$par_names,
                 design = design[c("type", "coord_names", "key")], pre_value = model$pre_value,
                 model_key = .eb_model_key(model, design, size, seed)), class = "eb_bank")
}

#' Build the bank once and cache it
#'
#' The cache key covers size, seed, design, constants, grid, solver tolerances
#' and the model functions, so a stale bank is never reused.
#' @inheritParams eb_build_bank
#' @param cache_dir directory for the `.rds` cache.
#' @examples
#' model  <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' design <- eb_design_eclipse_identifiable(Td = c(0.08, 2), log10_K = c(3.5, 11.5),
#'                                          delta = c(0.1, 5))
#' cache <- tempfile("eMISM-bank-")
#'
#' # the first call solves the bank and caches it
#' bank <- eb_load_or_build_bank(model, size = 400, seed = 1, cache_dir = cache,
#'                               design = design)
#' # the second reads it back, so the same bank is reused across scripts
#' bank <- eb_load_or_build_bank(model, size = 400, seed = 1, cache_dir = cache,
#'                               design = design)
#' list.files(cache)
#' unlink(cache, recursive = TRUE)
#' @export
eb_load_or_build_bank <- function(model, size, seed, cache_dir, design = NULL, cores = 1L) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(design)) design <- eb_design_box(model$params)
  file <- file.path(cache_dir, sprintf("bank_%s_%d_seed%d.rds", design$type, size, seed))
  key <- .eb_model_key(model, design, size, seed)
  if (file.exists(file)) {
    cached <- readRDS(file)
    if (identical(cached$model_key, key)) { message("Loaded cached bank: ", file); return(cached) }
    message("Cached bank does not match the current model; rebuilding.")
  }
  bank <- eb_build_bank(model = model, size = size, seed = seed, design = design, cores = cores)
  saveRDS(bank, file)
  bank
}

#' Wrap existing curves as a bank
#'
#' Use this when the trajectories were solved elsewhere (another solver, a
#' stochastic model, or a bank saved by an earlier analysis).
#'
#' @param atoms data frame of atoms (natural parameters among its columns).
#' @param curves atoms x times matrix on the analysis scale.
#' @param times grid.
#' @param par_names names of the free parameters in `atoms`.
#' @param pre_value analysis-scale value before the ODE start.
#' @examples
#' # wrap trajectories solved elsewhere as a bank
#' times  <- seq(0, 10, by = 0.5)
#' atoms  <- data.frame(k = c(0.2, 0.4, 0.6), C0 = 100)
#' curves <- t(sapply(atoms$k, function(k) log10(100 * exp(-k * times))))
#' bank   <- eb_bank_from_curves(atoms, curves, times, par_names = c("k", "C0"))
#' bank
#' @export
eb_bank_from_curves <- function(atoms, curves, times, par_names, pre_value = NA_real_) {
  stopifnot(nrow(atoms) == nrow(curves), ncol(curves) == length(times), all(par_names %in% names(atoms)))
  atoms <- as.data.frame(atoms)
  if (!"atom_id" %in% names(atoms)) atoms$atom_id <- sprintf("A%06d", seq_len(nrow(atoms)))
  ip <- max.col(curves, ties.method = "first")
  atoms$peak_value <- curves[cbind(seq_len(nrow(curves)), ip)]
  atoms$peak_time <- times[ip]
  colnames(curves) <- format(times, trim = TRUE, scientific = FALSE)
  structure(list(seed = NA_integer_, requested_size = nrow(atoms), successful_size = nrow(atoms), times = times,
                 atoms = atoms, curves = curves, par_names = par_names, design = list(type = "imported"),
                 pre_value = pre_value, model_key = "imported"), class = "eb_bank")
}

#' @export
print.eb_bank <- function(x, ...) {
  cat("<eb_bank> ", x$successful_size, "/", x$requested_size, " atoms; design ", x$design$type, "; ",
      length(x$times), " grid points on [", min(x$times), ", ", max(x$times), "]\n", sep = "")
  invisible(x)
}

.eb_validate_bank <- function(bank) {
  if (!inherits(bank, "eb_bank")) stop("bank must be an eb_bank.", call. = FALSE)
  if (nrow(bank$atoms) != nrow(bank$curves) || length(bank$times) != ncol(bank$curves)) stop("Bank is inconsistent.", call. = FALSE)
  if (any(!is.finite(bank$curves))) stop("Bank curves contain non-finite values.", call. = FALSE)
  invisible(TRUE)
}

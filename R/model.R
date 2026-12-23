#' Declare the free parameters of an eMISM model (box design)
#'
#' The box is the product of the parameter intervals (manuscript Section 2.4.1):
#' `[lower_k, upper_k]`; each coordinate is
#' sampled on a user-chosen scale (linear or log10).
#'
#' @param lower,upper named numeric vectors of bounds on the NATURAL scale.
#' @param scale named character vector, `"linear"` or `"log10"`.
#' @return An `eb_params` list.
#' @examples
#' # a one-compartment model with first-order elimination
#' rhs   <- function(time, state, pars) list(-pars[["k"]] * state[[1L]])
#' pars  <- eb_params(lower = c(k = 0.05, C0 = 10), upper = c(k = 1, C0 = 1000),
#'                    scale = "log10")
#' model <- eb_model_spec(rhs = rhs, params = pars,
#'                        init = function(p) c(C = p[["C0"]]), output = "C",
#'                        times = seq(0, 10, by = 0.5), link = "log10", floor = 1e-3)
#' pars
#' # bounds are searched on the log10 scale, so the bank spans the decades evenly
#' eb_design_box(pars)
#' @export
eb_params <- function(lower, upper, scale = NULL) {
  if (!is.numeric(lower) || is.null(names(lower))) stop("lower must be a named numeric vector.", call. = FALSE)
  if (!is.numeric(upper) || !setequal(names(lower), names(upper))) stop("upper must be numeric with the same names as lower.", call. = FALSE)
  upper <- upper[names(lower)]
  if (any(!is.finite(lower)) || any(!is.finite(upper)) || any(lower >= upper)) stop("Bounds must be finite with lower < upper.", call. = FALSE)
  if (is.null(scale)) scale <- stats::setNames(rep("linear", length(lower)), names(lower))
  miss <- setdiff(names(lower), names(scale))
  if (length(miss)) scale <- c(scale, stats::setNames(rep("linear", length(miss)), miss))
  scale <- scale[names(lower)]
  if (!all(scale %in% c("linear", "log10"))) stop("scale must be 'linear' or 'log10'.", call. = FALSE)
  if (any(scale == "log10" & lower <= 0)) stop("log10-scale parameters need lower > 0.", call. = FALSE)
  structure(list(names = names(lower), lower = lower, upper = upper, scale = scale), class = "eb_params")
}

#' Define an eMISM model
#'
#' The only place model-specific choices live. Everything downstream (bank,
#' likelihood, weights, phenotypes) is model-agnostic.
#'
#' @param rhs ODE right-hand side `function(time, state, pars)` returning `list(derivatives)`.
#' @param params the free ODE parameters: an [eb_params()] (gives the default box
#'   design) or a character vector of names (then a design must be supplied to
#'   [eb_build_bank()]).
#' @param init named initial state, or `function(pars)` returning one.
#' @param fixed named numeric constants appended to the parameter vector.
#' @param output name of the observed state, or `function(solution, pars)`
#'   returning the observable on the natural scale at every grid time.
#' @param times bank time grid (the ODE clock; 0 = ODE start).
#' @param link `"log10"` or `"identity"`: the analysis scale psi (manuscript Section 2.1).
#' @param floor the observable is floored here before `log10` (epsilon_f).
#' @param pre_value value on the analysis scale used for times before the ODE
#'   start, needed only with a latent time shift (no process yet).
#' @param state_floor trajectories with any state below this are rejected (manuscript: -1e-6).
#' @param solver_control list with `atol`, `rtol`, `maxsteps` for `lsoda`.
#' @examples
#' # a one-compartment model with first-order elimination
#' rhs   <- function(time, state, pars) list(-pars[["k"]] * state[[1L]])
#' pars  <- eb_params(lower = c(k = 0.05, C0 = 10), upper = c(k = 1, C0 = 1000),
#'                    scale = "log10")
#' model <- eb_model_spec(rhs = rhs, params = pars,
#'                        init = function(p) c(C = p[["C0"]]), output = "C",
#'                        times = seq(0, 10, by = 0.5), link = "log10", floor = 1e-3)
#' # one trajectory, on the log10 scale the data are modelled on
#' round(eb_solve(model, c(k = 0.3, C0 = 100)), 3)
#' @export
eb_model_spec <- function(rhs, params, init, fixed = numeric(0), output, times,
                          link = c("log10", "identity"), floor = 1e-6, pre_value = NA_real_,
                          state_floor = -1e-6,
                          solver_control = list(atol = 1e-8, rtol = 1e-6, maxsteps = 1e5)) {
  link <- match.arg(link)
  if (!is.function(rhs)) stop("rhs must be a function.", call. = FALSE)
  if (is.character(params)) {
    par_names <- params; params <- NULL
  } else if (inherits(params, "eb_params")) {
    par_names <- params$names
  } else stop("params must be an eb_params() object or a character vector of names.", call. = FALSE)
  if (!is.function(init) && (!is.numeric(init) || is.null(names(init)))) stop("init must be a named numeric vector or a function(pars).", call. = FALSE)
  if (length(fixed) && (!is.numeric(fixed) || is.null(names(fixed)))) stop("fixed must be a named numeric vector.", call. = FALSE)
  if (length(intersect(names(fixed), par_names))) stop("A parameter cannot be both free and fixed.", call. = FALSE)
  if (!is.function(output) && !(is.character(output) && length(output) == 1L)) stop("output must be a state name or a function(solution, pars).", call. = FALSE)
  if (!is.numeric(times) || length(times) < 2L || is.unsorted(times) || times[1L] != 0) stop("times must be an increasing grid starting at 0.", call. = FALSE)
  structure(list(rhs = rhs, par_names = par_names, params = params, init = init, fixed = fixed, output = output,
                 times = times, link = link, floor = floor, pre_value = pre_value, state_floor = state_floor,
                 solver_control = solver_control), class = "eb_model")
}

#' @export
print.eb_model <- function(x, ...) {
  cat("<eb_model>\nfree:  ", paste(x$par_names, collapse = ", "), "\n", sep = "")
  cat("fixed: ", if (length(x$fixed)) paste(names(x$fixed), signif(x$fixed, 6), sep = "=", collapse = ", ") else "(none)", "\n", sep = "")
  cat("link:  ", x$link, "; grid: ", length(x$times), " points on [", min(x$times), ", ", max(x$times), "]\n", sep = "")
  invisible(x)
}

#' Solve one trajectory on the model grid
#'
#' Returns the observable on the analysis scale, or `NULL` when the solve fails,
#' a state is not finite, or a state falls below `state_floor`
#' (Supplementary Section S4).
#' @param model an [eb_model_spec()].
#' @param theta named numeric vector of free parameters (natural scale).
#' @param times optional grid (defaults to the model grid).
#' @examples
#' # a one-compartment model with first-order elimination
#' rhs   <- function(time, state, pars) list(-pars[["k"]] * state[[1L]])
#' pars  <- eb_params(lower = c(k = 0.05, C0 = 10), upper = c(k = 1, C0 = 1000),
#'                    scale = "log10")
#' model <- eb_model_spec(rhs = rhs, params = pars,
#'                        init = function(p) c(C = p[["C0"]]), output = "C",
#'                        times = seq(0, 10, by = 0.5), link = "log10", floor = 1e-3)
#' curve <- eb_solve(model, c(k = 0.3, C0 = 100))
#' plot(model$times, curve, type = "l", xlab = "time", ylab = "log10 concentration")
#'
#' # a parameter set the solver cannot integrate returns NULL, not an error
#' is.null(eb_solve(model, c(k = Inf, C0 = 100)))
#' @export
eb_solve <- function(model, theta, times = model$times) {
  pars <- c(theta[model$par_names], model$fixed)
  y0 <- if (is.function(model$init)) model$init(pars) else model$init
  ctl <- model$solver_control
  sol <- tryCatch(suppressWarnings(deSolve::lsoda(y = y0, times = times, func = model$rhs, parms = pars,
                                                  atol = ctl$atol, rtol = ctl$rtol, maxsteps = ctl$maxsteps)),
                  error = function(e) NULL)
  if (is.null(sol) || nrow(sol) != length(times)) return(NULL)
  states <- sol[, -1L, drop = FALSE]
  if (any(!is.finite(states)) || any(states < model$state_floor)) return(NULL)
  value <- if (is.function(model$output)) model$output(sol, pars) else sol[, model$output]
  if (length(value) != length(times) || any(!is.finite(value))) return(NULL)
  if (model$link == "log10") log10(pmax(value, model$floor)) else value
}

#' The target-cell-limited model with an eclipse phase (manuscript eq. 12)
#'
#' dT = -beta T V; dI1 = beta T V - k I1; dI2 = k I1 - delta I2; dV = p I2 - c V,
#' with (T, I1, I2, V)(0) = (T0, 0, 0, V0). Free parameters beta, delta, p, V0.
#'
#' @param times ODE grid in days.
#' @param k,c,T0 fixed constants.
#' @param V0 if a number, V0 is fixed at this value and is not a free parameter.
#' @param params optional [eb_params()] box on the free parameters (for a box design).
#' @param E0 initial number of eclipse-phase cells (I1). `E0 = 1` with `V0 = 0` is the
#'   Morris et al. (2025) start: one infected, not yet infectious cell and no virus.
#' @param pre_log10 analysis-scale value before the ODE start (latent-shift fits).
#' @param floor floor before log10.
#' @examples
#' model <- eb_eclipse_model(times = seq(0, 25, by = 0.5), T0 = 8e7, V0 = 0, E0 = 1,
#'                           floor = 1e-5)
#' model
#' # beta, delta and p are free; k, c, T0 and E0 are held fixed
#' curve <- eb_solve(model, c(beta = 5e-8, delta = 1.2, p = 2e3))
#' plot(model$times, curve, type = "l", xlab = "days", ylab = "log10 viral load")
#' @export
eb_eclipse_model <- function(times = seq(0, 30, by = 0.1), k = 4, c = 10, T0 = 1e7, V0 = NULL, E0 = 0,
                             params = NULL, pre_log10 = -2, floor = 1e-6) {
  rhs <- function(time, state, pars) {
    inf <- pars[["beta"]] * state[[1L]] * state[[4L]]
    list(c(-inf, inf - pars[["k"]] * state[[2L]], pars[["k"]] * state[[2L]] - pars[["delta"]] * state[[3L]],
           pars[["p"]] * state[[3L]] - pars[["c"]] * state[[4L]]))
  }
  free <- c("beta", "delta", "p", if (is.null(V0)) "V0")
  fixed <- c(k = k, c = c, T0 = T0, E0 = E0, if (!is.null(V0)) c(V0 = V0))
  init <- function(pars) c(T = pars[["T0"]] - pars[["E0"]], I1 = pars[["E0"]], I2 = 0, V = pars[["V0"]])
  if (!is.null(params) && !setequal(params$names, free)) stop("params must cover exactly: ", paste(free, collapse = ", "), call. = FALSE)
  eb_model_spec(rhs = rhs, params = if (is.null(params)) free else params, init = init, fixed = fixed, output = "V",
                times = times, link = "log10", floor = floor, pre_value = pre_log10,
                solver_control = list(atol = 1e-8, rtol = 1e-8, maxsteps = 1e5))
}

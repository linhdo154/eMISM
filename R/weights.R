# ---- population weights on a fixed support (manuscript Sections 2.2 and 2.4.2) --
#
# J_lambda(p) = sum_i log sum_m p_m L_im + lambda H(p),  H(p) = -sum_m p_m log p_m,  p on the simplex (eq. 11).
# Default solver (eMISM >= 0.2.0): a primal-dual interior-point method, the same for every lambda >= 0
# (lambda = 0 is the fixed-support NPMLE). Legacy solvers kept for reproducing earlier runs: L-BFGS-B on softmax
# logits (lambda > 0) and EM (lambda = 0), `method = "lbfgs"`; these can stop short of the maximiser (an audit
# found shortfalls in every L-BFGS-B fit it checked), so they are not the default.

# ---- linear algebra: BLAS when it is verified on this machine, BLAS-free otherwise -----------------------------
# A broken BLAS on the DCC once corrupted %*% (October 2026), so the package historically avoided BLAS. The
# interior point needs matrix products and a small Cholesky; they are checked once per session against BLAS-free
# versions, and the BLAS-free versions are used if any check fails (or if options(eMISM.linalg = "safe")).
.eb_la_env <- new.env(parent = emptyenv())
.eb_mv_safe <- function(E, w) rowSums(E * rep(w, each = nrow(E)))            # E %*% w
.eb_tmv_safe <- function(E, v) colSums(E * v)                                # t(E) %*% v
.eb_gram_safe <- function(A) {                                               # A %*% t(A)
  n <- nrow(A); G <- matrix(0, n, n)
  for (i in seq_len(n)) G[i, ] <- rowSums(A * rep(A[i, ], each = n))
  G
}
.eb_chol_solve_safe <- function(S, b) {                                      # solve S x = b, S symmetric positive definite
  n <- nrow(S); L <- matrix(0, n, n)
  for (j in seq_len(n)) {
    s <- S[j, j] - if (j > 1L) sum(L[j, seq_len(j - 1L)]^2) else 0
    if (!(s > 0)) stop("Cholesky failed: matrix not positive definite.", call. = FALSE)
    L[j, j] <- sqrt(s)
    if (j < n) { i <- (j + 1L):n
      L[i, j] <- (S[i, j] - if (j > 1L) rowSums(L[i, seq_len(j - 1L), drop = FALSE] * rep(L[j, seq_len(j - 1L)], each = length(i))) else 0) / L[j, j] }
  }
  y <- numeric(n); for (i in seq_len(n)) y[i] <- (b[i] - if (i > 1L) sum(L[i, seq_len(i - 1L)] * y[seq_len(i - 1L)]) else 0) / L[i, i]
  x <- numeric(n); for (i in n:1L) x[i] <- (y[i] - if (i < n) sum(L[(i + 1L):n, i] * x[(i + 1L):n]) else 0) / L[i, i]
  x
}
.eb_solve_spd <- function(solver, S, b) {
  # S is the identity plus a Gram matrix, so it is positive definite by construction, but when the
  # Gram entries are large, rounding alone can cost a leading minor its positivity and the Cholesky
  # fails. Retry on a slightly ridged diagonal: the first attempt succeeds in all ordinary cases, so
  # results are unchanged wherever the plain solve already worked.
  x <- tryCatch(solver(S, b), error = function(e) NULL)
  if (!is.null(x) && all(is.finite(x))) return(x)
  d <- mean(diag(S))
  for (eps in d * c(1e-12, 1e-10, 1e-8, 1e-6, 1e-4)) {
    S_ridged <- S; diag(S_ridged) <- diag(S_ridged) + eps
    x <- tryCatch(solver(S_ridged, b), error = function(e) NULL)
    if (!is.null(x) && all(is.finite(x))) return(x)
  }
  stop("the interior-point normal matrix stayed indefinite after ridging; report this with your data.",
       call. = FALSE)
}
.eb_linalg <- function() {
  mode <- getOption("eMISM.linalg", "auto")
  if (identical(mode, "safe")) return(list(blas = FALSE, mv = .eb_mv_safe, tmv = .eb_tmv_safe, gram = .eb_gram_safe, solve = .eb_chol_solve_safe))
  if (is.null(.eb_la_env$ok)) {
    ok <- tryCatch({
      set.seed_state <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
      on.exit(if (!is.null(set.seed_state)) assign(".Random.seed", set.seed_state, envir = globalenv()), add = TRUE)
      set.seed(7L); A <- matrix(stats::runif(37L * 523L), 37L); w <- stats::runif(523L); v <- stats::runif(37L)
      S <- diag(37L) + .eb_gram_safe(A); b <- stats::runif(37L)
      e1 <- max(abs(as.vector(A %*% w) - .eb_mv_safe(A, w))) / max(abs(.eb_mv_safe(A, w)))
      e2 <- max(abs(as.vector(crossprod(A, v)) - .eb_tmv_safe(A, v))) / max(abs(.eb_tmv_safe(A, v)))
      e3 <- max(abs(tcrossprod(A) - .eb_gram_safe(A))) / max(abs(.eb_gram_safe(A)))
      R <- chol(S); x <- backsolve(R, forwardsolve(t(R), b)); e4 <- max(abs(.eb_mv_safe(S, x) - b))
      max(e1, e2, e3, e4) < 1e-10
    }, error = function(e) FALSE)
    .eb_la_env$ok <- isTRUE(ok)
    if (!.eb_la_env$ok && !identical(mode, "blas")) warning("BLAS/LAPACK check failed on this machine; eMISM uses slower BLAS-free linear algebra.", call. = FALSE)
  }
  if (.eb_la_env$ok || identical(mode, "blas"))
    list(blas = TRUE, mv = function(E, w) as.vector(E %*% w), tmv = function(E, v) as.vector(crossprod(E, v)),
         gram = function(A) tcrossprod(A),
         solve = function(S, b) .eb_solve_spd(function(S, b) { R <- chol(S); backsolve(R, forwardsolve(t(R), b)) }, S, b))
  else list(blas = FALSE, mv = .eb_mv_safe, tmv = .eb_tmv_safe, gram = .eb_gram_safe,
            solve = function(S, b) .eb_solve_spd(.eb_chol_solve_safe, S, b))
}

# ---- interior-point solver (default) ----------------------------------------------------------------------------
# Monotone-barrier primal-dual interior point (Waechter & Biegler 2006, Math. Program. 106:25-57; Nocedal & Wright
# 2006, Ch. 19), for  min F(w) = -sum_i log (E w)_i + lambda sum w log w  s.t. 1'w = 1, w >= 0,  E = exp(LL - row max).
# For each barrier value mu: Newton steps on  grad F + y 1 - s = 0, 1'w = 1, w o s = mu  (Hessian = diag + rank n,
# solved by Woodbury with one n x n Cholesky); fraction-to-boundary tau = max(0.99, 1 - mu) for w and s separately;
# Armijo backtracking on the barrier merit F - mu sum log w (a step is also accepted when the merit change is within
# round-off); dual safeguard 1e10. A stage ends when its KKT error <= 10 mu; then mu <- min(0.2 mu, mu^1.5).
# Uniform start; no warm start is needed. Certificate (computed BLAS-free): the Fenchel duality gap at u_i = 1/(E w)_i,
#   gap = lambda log sum_m exp(d_m / lambda) - n - lambda H(w),  d_m = sum_i E_im / (E w)_i,
# which is >= 0, equals 0 exactly at the maximiser and bounds J(w*) - J(w) (log-likelihood units). At lambda = 0 it is
# max_m d_m - n = n x Lindsay's gap. (The dual is min_u lambda LSE(E'u / lambda) - sum log u - n, with w = softmax(E'u / lambda).)
.eb_ipm_weights <- function(loglik, lambda, tolerance = 1e-9, max_newton = 500L) {
  N <- nrow(loglik); M <- ncol(loglik)
  if (M == 1L) return(list(weights = 1, posterior = matrix(1, N, 1L), converged = TRUE, iterations = 0L, objective = sum(loglik[, 1L]),
                           message = "single atom", certificate = 0))
  la <- .eb_linalg()
  Lm <- apply(loglik, 1L, max); E <- exp(loglik - Lm)
  mu <- 0.1; w <- rep(1 / M, M); s <- mu / w; y <- 0; steps <- 0L
  grad <- function(w) { z <- la$mv(E, w); list(z = z, g = -la$tmv(E, 1 / z) + if (lambda > 0) lambda * (log(w) + 1) else 0) }
  repeat {
    repeat {
      gr <- grad(w); rd <- gr$g - s + y; rc <- w * s - mu
      if (max(abs(rd), abs(rc)) <= 10 * mu || steps >= max_newton) break
      steps <- steps + 1L
      D <- (lambda + s) / w; A <- E / gr$z; AD <- A * rep(1 / sqrt(D), each = N); S <- diag(N) + la$gram(AD)
      Minv <- function(b) { bd <- b / D; bd - la$tmv(A, la$solve(S, la$mv(A, bd))) / D }
      # w is renormalised to the simplex after every step, so the step only keeps sum(dw) = 0. A rounding-level 'feasibility
      # correction' (sum(w) - 1 ~ 1e-11 for M ~ 1e6) times the multiplier y outweighs the decrease of the barrier and stalls the line search.
      x1 <- Minv(-rd - rc / w); x2 <- Minv(rep(1, M)); dy <- sum(x1) / sum(x2); dw <- x1 - dy * x2
      ds <- -(rc + s * dw) / w; tau <- max(0.99, 1 - mu)
      aw <- min(1, tau * min(c(-w[dw < 0] / dw[dw < 0], Inf))); as <- min(1, tau * min(c(-s[ds < 0] / ds[ds < 0], Inf)))
      dphi <- sum((gr$g - mu / w) * dw); Edw <- la$mv(E, dw)
      # change of the barrier objective, term by term (the difference of two totals of size ~M loses the decrease to rounding)
      dPhi <- function(a) { r <- a * dw / w; -sum(log1p(a * Edw / gr$z)) + (if (lambda > 0) lambda * sum(w * log1p(r) + a * dw * log(w + a * dw)) else 0) - mu * sum(log1p(r)) }
      repeat {
        wn <- w + aw * dw; dv <- dPhi(aw)
        if ((is.finite(dv) && dv <= 1e-4 * aw * dphi) || aw < 1e-12) break
        aw <- aw / 2
      }
      w <- wn / sum(wn); y <- y + aw * dy; s <- s + as * ds
      s <- pmin(pmax(s, mu / (1e10 * w)), 1e10 * mu / w)
    }
    gr <- grad(w); kkt <- max(abs(gr$g - s + y), abs(w * s))
    if ((mu <= tolerance / 10 && kkt <= tolerance) || steps >= max_newton) break
    mu <- max(tolerance / 11, min(0.2 * mu, mu^1.5))
  }
  w <- w / sum(w)
  # final quantities and certificate without BLAS
  lw <- log(pmax(w, .Machine$double.xmin)); joint <- .eb_add_cols(loglik, lw); norm <- .eb_row_lse(joint)
  z <- .eb_mv_safe(E, w); d <- .eb_tmv_safe(E, 1 / z)
  cert <- .eb_duality_gap(d, w, lambda, N)
  list(weights = w, posterior = exp(joint - norm), converged = steps < max_newton, iterations = steps,
       objective = sum(norm) - lambda * sum(w * lw),
       message = sprintf("interior point: %d Newton steps; duality gap %.1e%s", steps, cert,
                         if (la$blas) "" else "; BLAS-free"),
       certificate = cert)
}

# Fenchel duality gap of eq. 11 at weights w (d_m = sum_i E_im / (E w)_i, E = exp(LL - row max)); see .eb_ipm_weights.
.eb_duality_gap <- function(d, w, lambda, n) {
  if (lambda > 0) { a <- d / lambda; mx <- max(a); H <- -sum(w[w > 0] * log(w[w > 0])); lambda * (mx + log(sum(exp(a - mx)))) - n - lambda * H }
  else max(d) - n
}

# ---- legacy solvers (method = "lbfgs") ---------------------------------------------------------------------------
.eb_em_weights <- function(loglik, initial_weights, tolerance, max_iterations) {
  M <- ncol(loglik)
  w <- if (is.null(initial_weights)) rep(1 / M, M) else initial_weights / sum(initial_weights)
  converged <- FALSE
  for (iteration in seq_len(max_iterations)) {
    joint <- .eb_add_cols(loglik, log(pmax(w, .Machine$double.xmin)))
    posterior <- exp(joint - .eb_row_lse(joint))
    new_w <- colMeans(posterior)
    change <- max(abs(new_w - w))
    w <- new_w / sum(new_w)
    if (change < tolerance) { converged <- TRUE; break }
  }
  joint <- .eb_add_cols(loglik, log(pmax(w, .Machine$double.xmin)))
  norm <- .eb_row_lse(joint)
  list(weights = w, posterior = exp(joint - norm), converged = converged, iterations = iteration,
       objective = sum(norm), message = "EM")
}

# J_lambda(p) on p = softmax(x_1..x_{M-1}, 0), gradient dJ/dx_m = N_m(p) - N p_m - lambda p_m {log p_m + H(p)} (eq. 9),
# L-BFGS-B with memory 20 and relative objective tolerance 1e-8.
.eb_entropy_weights <- function(loglik, lambda, initial_weights, tolerance, max_iterations) {
  M <- ncol(loglik); N <- nrow(loglik)
  if (M == 1L) return(list(weights = 1, posterior = matrix(1, N, 1L), converged = TRUE, iterations = 0L,
                           objective = sum(loglik[, 1L]), message = "single atom"))
  w0 <- if (is.null(initial_weights)) rep(1 / M, M) else {
    if (length(initial_weights) != M || any(!is.finite(initial_weights)) || any(initial_weights <= 0)) stop("initial_weights must be finite and positive.", call. = FALSE)
    initial_weights / sum(initial_weights)
  }
  from_logits <- function(x) { z <- c(x, 0); z <- z - max(z); e <- exp(z); e / sum(e) }
  calculate <- function(x) {
    w <- from_logits(x)
    lw <- log(pmax(w, .Machine$double.xmin))
    joint <- .eb_add_cols(loglik, lw)
    mx <- joint[cbind(seq_len(N), max.col(joint, ties.method = "first"))]
    scaled <- exp(joint - mx); total <- rowSums(scaled); posterior <- scaled / total
    objective <- sum(mx + log(total)) + lambda * (-sum(w * lw))
    gw <- colSums(posterior) / pmax(w, .Machine$double.xmin) - lambda * (lw + 1)
    gl <- w * (gw - sum(w * gw))
    list(objective = objective, gradient = gl[-M], weights = w, posterior = posterior)
  }
  cache <- new.env(parent = emptyenv())
  evaluate <- function(x) { if (is.null(cache$x) || !identical(cache$x, x)) { cache$x <- x; cache$v <- calculate(x) }; cache$v }
  opt <- stats::optim(par = log(w0[-M]) - log(w0[M]), fn = function(x) -evaluate(x)$objective,
                      gr = function(x) -evaluate(x)$gradient, method = "L-BFGS-B",
                      control = list(maxit = as.integer(max_iterations), factr = tolerance / .Machine$double.eps,
                                     pgtol = 0, lmm = 20L))
  final <- calculate(opt$par)
  list(weights = final$weights, posterior = final$posterior, converged = opt$convergence == 0L,
       iterations = unname(opt$counts[["function"]]), objective = final$objective, message = opt$message)
}

#' Population weights on a fixed support
#'
#' Maximises `sum_i log(sum_m p_m L_im) + lambda * H(p)` over the simplex (manuscript eq. 11); `lambda = 0` is the
#' fixed-support NPMLE.
#'
#' `method = "ipm"` (default since 0.2.0): a primal-dual interior-point method, the same for every `lambda >= 0`,
#' started from uniform weights (`initial_weights` is not needed and is ignored). It reaches the maximiser; the
#' returned `certificate` is the duality gap, an upper bound on how far the objective is below the maximum
#' (log-likelihood units; at `lambda = 0`, n times Lindsay's gap).
#' `method = "lbfgs"`: the solvers of eMISM 0.1.0 (L-BFGS-B on softmax logits for `lambda > 0`, EM for `lambda = 0`),
#' kept only to reproduce earlier runs; they can stop before the maximiser.
#' @param loglik patients x atoms log-likelihood matrix.
#' @param lambda entropy weight (>= 0).
#' @param initial_weights optional starting weights (legacy solvers only).
#' @param tolerance,max_iterations optimiser controls (interior point: barrier/KKT tolerance, default 1e-9, and
#'   at most `max_iterations` Newton steps, capped at 500; legacy: as in 0.1.0).
#' @param method `"ipm"` or `"lbfgs"`.
#' @examples
#' # weights on three atoms, from a likelihood matrix of two people
#' loglik <- rbind(c(-1.0, -3.0, -8.0),
#'                 c(-1.2, -2.0, -9.0))
#'
#' # the entropy penalty spreads the weight; lambda = 0 is the NPMLE
#' round(eb_fit_weights(loglik, lambda = 0)$weights, 3)
#' round(eb_fit_weights(loglik, lambda = 1)$weights, 3)
#'
#' # the certificate bounds how far the objective is below its maximum
#' eb_fit_weights(loglik, lambda = 1)$certificate
#' @export
eb_fit_weights <- function(loglik, lambda = 1, initial_weights = NULL, tolerance = NULL, max_iterations = 5000L,
                           method = c("ipm", "lbfgs")) {
  method <- match.arg(method)
  if (!is.finite(lambda) || lambda < 0) stop("lambda must be finite and nonnegative.", call. = FALSE)
  f <- if (method == "ipm") .eb_ipm_weights(loglik, lambda, tolerance = if (is.null(tolerance)) 1e-9 else tolerance,
                                            max_newton = min(as.integer(max_iterations), 500L)) else {
    tol <- if (is.null(tolerance)) 1e-8 else tolerance
    if (lambda == 0) .eb_em_weights(loglik, initial_weights, tol, max_iterations) else
      .eb_entropy_weights(loglik, lambda, initial_weights, tol, max_iterations)
  }
  f$method <- method
  f$effective_support <- 1 / sum(f$weights^2)
  f$active_support <- sum(f$weights > 1e-4)
  f
}

# ---- joint (p, sigma) coordinate ascent: manuscript Algorithm 1 ----------------
# llfun(sigma) returns the patients x atoms (marginal) log-likelihood.
.eb_joint_sigma <- function(llfun, lambda, sigma_start, sigma_bounds, initial_weights, max_iter = 50L,
                            tol = c(sigma = 1e-5, weights = 1e-4, objective = 1e-7), max_weight_iterations = 5000L,
                            method = "ipm") {
  sigma <- min(max(sigma_start, sigma_bounds[1L]), sigma_bounds[2L])
  w <- initial_weights / sum(initial_weights)
  marg <- function(LL, w) sum(.eb_row_lse(.eb_add_cols(LL, log(pmax(w, 1e-14)))))
  pen <- function(LL, w) marg(LL, w) + lambda * (-sum(w * log(pmax(w, 1e-14))))
  prev <- -Inf; converged <- FALSE; hist <- vector("list", max_iter)
  for (it in seq_len(max_iter)) {
    a <- eb_fit_weights(llfun(sigma), lambda, pmax(w, 1e-14), max_iterations = max_weight_iterations, method = method)        # step 2
    o <- stats::optimize(function(ls) -marg(llfun(exp(ls)), a$weights), interval = log(sigma_bounds), tol = 1e-7)  # step 3 (Brent on log sigma)
    s_new <- exp(o$minimum)
    LL <- llfun(s_new)
    cfit <- eb_fit_weights(LL, lambda, pmax(a$weights, 1e-14), max_iterations = max_weight_iterations, method = method)        # step 4
    obj <- pen(LL, cfit$weights)
    d_s <- abs(s_new - sigma); d_w <- max(abs(cfit$weights - w)); d_o <- if (is.finite(prev)) abs(obj - prev) else Inf
    hist[[it]] <- data.frame(iteration = it, sigma = s_new, penalised_objective = obj, d_sigma = d_s, d_weights = d_w, d_objective = d_o)
    sigma <- s_new; w <- cfit$weights; prev <- obj
    if (d_s < tol[["sigma"]] && d_w < tol[["weights"]] && d_o < tol[["objective"]] * (1 + abs(obj))) { converged <- TRUE; break }   # step 5
  }
  list(sigma = sigma, pop = cfit, loglik = LL, converged = converged, trace = do.call(rbind, hist[seq_len(it)]),
       at_bound = min(sigma - sigma_bounds[1L], sigma_bounds[2L] - sigma) < 1e-3)
}

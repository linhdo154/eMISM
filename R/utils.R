# Small numerical helpers. Matrix products are written without BLAS calls
# so results do not depend on the BLAS library.

.eb_row_lse <- function(x) {
  m <- x[cbind(seq_len(nrow(x)), max.col(x, ties.method = "first"))]
  m[!is.finite(m)] <- 0
  m + log(rowSums(exp(x - m)))
}

.eb_col_lse <- function(x) {
  m <- apply(x, 2L, max)
  m[!is.finite(m)] <- 0
  m + log(colSums(exp(x - rep(m, each = nrow(x)))))
}

.eb_add_cols <- function(x, v) x + rep(v, each = nrow(x))

# Weighted quantiles: the smallest x whose cumulative weight reaches p.
.eb_wquantile <- function(x, w, probs) {
  o <- order(x); x <- x[o]; cw <- cumsum(w[o]); cw <- cw / cw[length(cw)]
  vapply(probs, function(p) x[which(cw >= p - 1e-12)[1L]], numeric(1))
}

# Trapezoid weights on a grid.
.eb_trap_weights <- function(t) {
  dt <- diff(t)
  c(dt[1L] / 2, (dt[-1L] + dt[-length(dt)]) / 2, dt[length(dt)] / 2)
}

# Weighted average of curves without %*%: sum_m w_m * C[m, ].
.eb_wmean_rows <- function(C, w) {
  keep <- which(w > 0)
  if (!length(keep)) return(rep(NA_real_, ncol(C)))
  colSums(C[keep, , drop = FALSE] * w[keep]) / sum(w[keep])
}

# Linear interpolation of every curve (rows of C, on grid `times`) at times x.
# Values before times[1] are `pre_value` (no virus before the ODE start);
# values after the last grid point are an error (the grid must cover the data).
.eb_pred <- function(C, times, x, pre_value = NA_real_) {
  nt <- length(times)
  if (any(x > times[nt] + 1e-9)) stop("A prediction time (", max(x), ") lies beyond the bank grid (", times[nt], ").", call. = FALSE)
  out <- matrix(NA_real_, nrow(C), length(x))
  inside <- x >= times[1L] - 1e-9
  if (any(inside)) {
    xi <- pmin(pmax(x[inside], times[1L]), times[nt])
    k <- findInterval(xi, times, rightmost.closed = TRUE)
    k <- pmin(k, nt - 1L)
    w <- (xi - times[k]) / (times[k + 1L] - times[k])
    out[, inside] <- C[, k, drop = FALSE] * rep(1 - w, each = nrow(C)) + C[, k + 1L, drop = FALSE] * rep(w, each = nrow(C))
  }
  if (any(!inside)) {
    if (!is.finite(pre_value)) stop("A prediction time lies before the bank grid and no pre_value was given.", call. = FALSE)
    out[, !inside] <- pre_value
  }
  out
}

.eb_par_lapply <- function(X, FUN, cores = 1L) {
  cores <- max(1L, as.integer(cores))
  if (.Platform$OS.type == "windows") cores <- 1L               # forking is not available on Windows
  if (cores == 1L || length(X) < 2L) return(lapply(X, FUN))
  r <- parallel::mclapply(X, FUN, mc.cores = min(cores, length(X)), mc.preschedule = TRUE)
  bad <- vapply(r, function(z) inherits(z, "try-error") || is.null(z), logical(1))
  if (any(bad)) stop("A parallel worker failed (", sum(bad), " of ", length(r), "): ", as.character(r[[which(bad)[1L]]]), call. = FALSE)
  r
}

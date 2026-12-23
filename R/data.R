#' Prepare observations for eMISM
#'
#' @param data a data frame.
#' @param id,time,value column names. `value` must be on the analysis scale
#'   (e.g. log10 viral load).
#' @param censored column name of a 0/1 (or logical) left-censoring flag, or `NULL`.
#' @param lod column name or single number: the censoring limit l_ij on the
#'   analysis scale (manuscript eq. 7). Required when any row is censored.
#' @return an `eb_data` data frame: `patient_id`, `time`, `observed`, `detected`, `lod`.
#' @examples
#' data <- eb_data(emism_example$data, id = "id", time = "time", value = "log10_vl",
#'                 censored = "censored", lod = "lod")
#' data
#' # values are on the link scale of the model, and censored rows carry their own LOD
#' head(as.data.frame(data))
#' @export
eb_data <- function(data, id, time, value, censored = NULL, lod = NULL) {
  if (!is.data.frame(data)) stop("data must be a data frame.", call. = FALSE)
  need <- c(id, time, value, if (is.character(censored)) censored, if (is.character(lod)) lod)
  if (!all(need %in% names(data))) stop("Missing columns: ", paste(setdiff(need, names(data)), collapse = ", "), call. = FALSE)
  out <- data.frame(patient_id = as.character(data[[id]]), time = suppressWarnings(as.numeric(data[[time]])),
                    observed = suppressWarnings(as.numeric(data[[value]])), stringsAsFactors = FALSE)
  out$detected <- if (is.null(censored)) rep(TRUE, nrow(out)) else !as.logical(as.integer(data[[censored]]))
  out$lod <- if (is.null(lod)) rep(NA_real_, nrow(out)) else if (is.character(lod)) as.numeric(data[[lod]]) else rep(as.numeric(lod), nrow(out))
  if (any(!is.finite(out$time))) stop("time must be finite.", call. = FALSE)
  if (any(out$detected & !is.finite(out$observed))) stop("Detected rows need a finite value.", call. = FALSE)
  if (any(!out$detected & !is.finite(out$lod))) stop("Censored rows need a finite lod.", call. = FALSE)
  out <- out[order(out$patient_id, out$time), , drop = FALSE]
  rownames(out) <- NULL
  structure(out, class = c("eb_data", "data.frame"))
}

# one list entry per patient, in a fixed id order
.eb_split <- function(data) {
  ids <- unique(data$patient_id)
  lapply(stats::setNames(ids, ids), function(i) {
    g <- data[data$patient_id == i, , drop = FALSE]
    list(id = i, t = g$time, y = g$observed, det = g$detected, lod = g$lod)
  })
}

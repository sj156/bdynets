.gls_launcher_selection <- function() {
  rule <- tolower(trimws(Sys.getenv("GLS_SELECTION", "amplitude")))
  if (!rule %in% c("amplitude", "dss"))
    stop("GLS_SELECTION must be amplitude or dss.", call. = FALSE)
  rule
}

#' Screen GLS links by posterior trajectory amplitude
#'
#' Each draw is the root mean square of the full coefficient trajectory
#' over training times. Squaring before averaging preserves sign reversals.
#' Select a link if the fraction of draws strictly exceeding `delta_A` is
#' strictly greater than `c_A`. This structural summary leaves forecasts
#' unchanged. This includes [gls_fit_adaptive()] results. The older GLS
#'   fitting engines also offer [gls_dss()] for a sparse predictive projection.
#'
#' @param fit A GLS fit or a numeric matrix of nonnegative RMS amplitudes
#'   with draws in rows and candidate links in columns.
#' @param delta_A Practical amplitude threshold on the fitted predictor
#'   scale. Defaults to the fit control or 0.01.
#' @param c_A Posterior probability cutoff. Defaults to the fit control or 0.5.
#' @return Data frame in pair order with the mean draw amplitude, exceedance
#'   probability, thresholds and logical selection. Fits include pair metadata.
#' @examples
#' gls_screen(cbind(weak = c(0, 0.02), strong = c(0.02, 0.03)))
#' @export
gls_screen <- function(fit, delta_A = NULL, c_A = NULL) {
  if (is.matrix(fit)) {
    a <- fit
    pairs <- data.frame(pair_id = seq_len(ncol(a)))
    cfg <- list()
  } else {
    if (!inherits(fit, c("gls_fit", "gls_study_fit", "gls_general_fit", "gls_adaptive_fit")))
      stop("Expected a GLS fit or amplitude matrix.", call. = FALSE)
    cfg <- fit$control
    pairs <- fit$pairs
    a <- fit$amplitude
    if (is.null(cfg$c_A)) cfg$c_A <- cfg$pip_cutoff
  }
  if (is.null(delta_A)) delta_A <- if (is.null(cfg$delta_A)) 0.01 else cfg$delta_A
  if (is.null(c_A)) c_A <- if (is.null(cfg$c_A)) 0.5 else cfg$c_A
  .gls_check_screen(delta_A, c_A)
  if (is.null(a) && !is.null(fit$draw_store)) {
    sums <- .gls_screen_sums(pairs, delta_A, c_A)
    .gls_read_disk_draws(fit$chains, .gls_draw_store_path(fit, NULL), cfg,
                         ids = NULL, visit = sums$update)
    return(sums$result())
  }
  .gls_check_amplitudes(a, nrow(pairs))
  .gls_screen_table(pairs, delta_A, c_A, colMeans(a), colMeans(a > delta_A))
}

.gls_check_amplitudes <- function(a, n_pairs, n_draws = nrow(a)) {
  if (!is.matrix(a) || !is.numeric(a) || !length(a) || nrow(a) != n_draws ||
      ncol(a) != n_pairs || any(!is.finite(a)) || any(a < 0))
    stop("Require finite nonnegative amplitude draws for each pair.", call. = FALSE)
}

.gls_screen_table <- function(pairs, delta_A, c_A, means, probabilities) {
  pairs$posterior_amplitude <- unname(means)
  pairs$delta_A <- delta_A
  pairs$c_A <- c_A
  pairs$exceedance_probability <- unname(probabilities)
  pairs$selected <- pairs$exceedance_probability > c_A
  pairs
}

.gls_screen_sums <- function(pairs, delta_A, c_A) {
  total <- exceeded <- numeric(nrow(pairs))
  n <- 0
  update <- function(draws, size) {
    a <- draws$amplitude
    .gls_check_amplitudes(a, nrow(pairs), size)
    total <<- total + colSums(a)
    exceeded <<- exceeded + colSums(a > delta_A)
    n <<- n + size
  }
  result <- function() {
    if (!n) stop("Missing GLS amplitude draws.", call. = FALSE)
    .gls_screen_table(pairs, delta_A, c_A, total / n, exceeded / n)
  }
  list(update = update, result = result)
}

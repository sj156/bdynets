#' Fit a no-GP centered inner-product model
#'
#' Uses independent Gaussian priors for the intercept and raw endpoint effects,
#' and independent uniform-ball priors for raw positions. Position and endpoint
#' proposals change all centered values. Warmup tuning stops before sampling.
#' @param data A validated object from lpr_data().
#' @param sweeps Number of sweeps to execute now, including any warmup.
#' @param warmup Total initial warmup sweeps, fixed across continuation.
#' @param thin Save the first post-warmup state and then every thin sweeps.
#' @param dimension Positive latent dimension.
#' @param radius Positive radius of the raw-position prior ball.
#' @param sd_mu,sd_alpha Positive prior standard deviations.
#' @param seed Random seed. The caller's RNG state is restored.
#' @param provenance Named list identifying input data and experiment.
#' @return lpr_fit list with chain-resolved draws, complete checkpoint, configuration,
#' data, and provenance. Short defaults are execution checks, not converged inference.
#' @export
lpr_fit <- function(data, sweeps=100L, warmup=50L, thin=1L, dimension=2L,
                    radius=1.5, sd_mu=3, sd_alpha=.5, seed=1L, provenance=list()) {
  if (!inherits(data, "lpr_data")) stop("Use lpr_data()")
  for (v in list(sweeps, thin, dimension)) .lpr_integer(v, 1L)
  .lpr_integer(warmup, 0L)
  for (v in list(radius, sd_mu, sd_alpha))
    if (length(v) != 1L || !is.finite(v) || v <= 0) stop("Invalid prior scale")
  .lpr_with_rng(seed, {
    n <- data$n
    config <- list(warmup=warmup, thin=thin, dimension=dimension, radius=radius,
                   sd_mu=sd_mu, sd_alpha=sd_alpha)
    state <- list(raw=.lpr_ball(n, dimension, radius), b=stats::rnorm(n, sd=sd_alpha),
                  mu=stats::rnorm(1))
    cp <- list(target_id=.lpr_identity(list(data=data, config=config)),
               code_id=.lpr_code_id(), state=state, sweep=0L, sampling_sweeps=0L,
               steps=c(z=.3, b=.15, mu=.15), batch=c(z=0, b=0, mu=0), accepted=c(z=0, b=0, mu=0))
    info <- list(engine="bdynets native LPR", R=R.version.string, implementation_id=cp$code_id,
                 package=as.character(utils::packageVersion("bdynets")), seed=seed)
    fit <- structure(list(data=data, config=config, checkpoint=cp,
                          draws=.lpr_draws(0L, n, dimension), provenance=c(info, provenance)),
                     class="lpr_fit")
    .lpr_run(fit, sweeps)
  })
}

#' Continue an LPR chain from its complete checkpoint
#' @param fit Result from lpr_fit() or lpr_continue(). Historical imports without
#' raw endpoint and RNG checkpoints cannot be continued and raise an error.
#' @param sweeps Additional sweeps; warmup is never restarted.
#' @return Updated fit, preserving all previous draws and provenance.
#' @export
lpr_continue <- function(fit, sweeps) {
  cp <- fit$checkpoint
  if (is.null(cp$rng)) stop("No complete restart checkpoint; cannot continue this fit")
  target <- .lpr_identity(list(data=fit$data, config=fit$config))
  if (!identical(cp$target_id, target)) stop("Checkpoint target changed")
  if (!identical(cp$code_id, .lpr_code_id()))
    stop("Checkpoint inference code changed; explicit migration required")
  .lpr_integer(sweeps, 1L)
  .lpr_with_rng(cp$rng, .lpr_run(fit, sweeps), resume=TRUE)
}

.lpr_integer <- function(x, minimum) {
  if (length(x) != 1L || !is.finite(x) || x < minimum || x != floor(x))
    stop("Invalid integer control")
}

.lpr_with_rng <- function(seed, expr, resume=FALSE) {
  old <- get0(".Random.seed", .GlobalEnv, inherits=FALSE)
  on.exit({
    if (!is.null(old)) assign(".Random.seed", old, .GlobalEnv)
    else if (exists(".Random.seed", .GlobalEnv, inherits=FALSE)) rm(".Random.seed", envir=.GlobalEnv)
  })
  if (resume) assign(".Random.seed", seed, .GlobalEnv) else set.seed(seed)
  force(expr)
}

.lpr_draws <- function(size, n, d) {
  list(raw=matrix(0, size, n*d), alpha=matrix(0, size, n), mu=numeric(size), loglik=numeric(size))
}

.lpr_run <- function(fit, sweeps) {
  data <- fit$data
  cfg <- fit$config
  cp <- fit$checkpoint
  offset <- log(data$exposure)
  poisson <- data$family == "poisson"
  edges <- data$edges
  storage.mode(edges) <- "integer"
  n <- data$n
  end <- cp$sweep + sweeps
  kept <- ceiling(max(0, end - cfg$warmup) / cfg$thin) - length(fit$draws$mu)
  saved <- .lpr_draws(kept, n, cfg$dimension)
  idx <- 0L
  for (iteration in seq_len(sweeps)) {
    cp$sweep <- cp$sweep + 1L
    draw <- .lpr_sweep(cp$state, edges, data$y, offset, poisson, cp$steps,
                       cfg$radius, cfg$sd_alpha, cfg$sd_mu)
    cp$state <- draw$state
    cp$batch <- cp$batch + draw$accepted
    if (cp$sweep <= cfg$warmup) {
      if (cp$sweep %% 100L == 0L) {
        rate <- cp$batch / c(100*n, 100*n, 100)
        cp$steps <- cp$steps * exp(.5 * (rate - c(.35, .44, .44)))
        cp$batch[] <- 0
      }
      next
    }
    cp$accepted <- cp$accepted + draw$accepted
    cp$sampling_sweeps <- cp$sampling_sweeps + 1L
    if ((cp$sampling_sweeps - 1L) %% cfg$thin) next
    if (max(abs(draw$eta - .lpr_eta(data, cp$state))) > 1e-8) stop("Predictor cache mismatch")
    idx <- idx + 1L
    saved$raw[idx, ] <- as.vector(t(cp$state$raw))
    saved$alpha[idx, ] <- cp$state$b - mean(cp$state$b)
    saved$mu[idx] <- cp$state$mu
    saved$loglik[idx] <- draw$ll
  }
  if (kept) fit$draws <- Map(function(x,y) if (is.matrix(x)) rbind(x,y) else c(x,y),
                              fit$draws, saved)
  cp$rng <- get(".Random.seed", .GlobalEnv)
  cp$rng_kind <- RNGkind()
  fit$checkpoint <- cp
  fit$status <- if (cp$sampling_sweeps) "sampling completed; convergence not guaranteed" else "warmup only"
  fit
}

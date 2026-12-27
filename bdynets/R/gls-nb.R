.gls_initial_log_size <- function(prior, chain_id) {
  center <- if (identical(prior, "kowal")) 10 else if (identical(prior, "epinow2"))
    (0.25 * stats::qnorm(0.75))^(-2) else prior[["median"]]
  log(center * c(0.25, 1, 4)[(chain_id - 1L) %% 3L + 1L])
}

# Prior density on z = log(r), including the change of variables.
.gls_log_size_prior <- function(z, prior) {
  if (identical(prior, "kowal")) {
    # log(2/pi) + x - log(1 + exp(2*x)), x = z - log(10)
    a <- abs(z - log(10))
    return(log(2 / pi) - a - log1p(exp(-2 * a)))
  }
  if (identical(prior, "epinow2")) {
    # Half-normal on sigma = exp(-z/2); |d sigma/dz| = sigma/2.
    return(stats::dnorm(exp(-z / 2), sd = 0.25, log = TRUE) - z / 2)
  }
  stats::dnorm(z, log(prior[["median"]]), prior[["log_sd"]], log = TRUE)
}

# eta and size must refer to the same posterior draw. No finite working
# size from the Poisson augmentation enters the projection.
.gls_dss_weights <- function(eta, mode, size = NULL, lower = -10, upper = 10,
                             scale = 1) {
  if (mode %in% c("uniform", "equal")) return(rep(1, length(eta)))
  mu <- exp(clamp(eta, lower, upper))
  if (mode == "fisher" && !is.null(size)) {
    if (length(size) != 1L || !is.finite(size) || size <= 0)
      stop("Fisher DSS requires one positive finite NB size per draw.")
    mu <- mu / (1 + mu / size)
  }
  mu / scale
}

# Slice update on log(size), marginal over the previous PG variables. Keep the
# gamma normalisation in dnbinom because it depends on the proposed size.
.gls_log_size_step <- function(z, y, mu, prior, width = 0.06) {
    logp <- function(a) {
        size <- exp(a)
        if (!is.finite(size) || size == 0) return(-Inf)
        sum(stats::dnbinom(y, size = size, mu = mu, log = TRUE)) +
            .gls_log_size_prior(a, prior)
    }
    h <- logp(z) - stats::rexp(1L)
    if (!is.finite(h)) stop("Non-finite NB size log density.")
    left <- z - width * stats::runif(1L)
    right <- left + width
    # Randomly allocate a finite stepping-out budget (Neal, 2003, Fig. 3).
    # Diffuse initial slices can otherwise send the next PG shape beyond
    # numerical range. This limits one move without truncating the prior.
    j <- floor(32 * stats::runif(1L))
    k <- 31 - j
    while (j > 0 && logp(left) > h) {
        left <- left - width
        j <- j - 1
    }
    while (k > 0 && logp(right) > h) {
        right <- right + width
        k <- k - 1
    }
    repeat {
        a <- stats::runif(1L, left, right)
        if (logp(a) >= h) return(a)
        if (a < z) left <- a else right <- a
    }
}

# Invert the posterior mixture CDF, pairing each intensity column with its
# own size. Bound the working set when scoring the 184-detector panel.
.gls_nb_intervals <- function(mu, sizes, probs) {
    limits <- matrix(0, nrow(mu), 2L)
    for (first in seq.int(1L, nrow(mu), by = 512L)) {
        rows <- first:min(first + 511L, nrow(mu))
        x <- mu[rows, , drop = FALSE]
        n <- nrow(x)
        r <- rep(sizes, each = n)
        cdf <- function(q) rowMeans(matrix(stats::pnbinom(q, size = r, mu = x), n))
        avg <- rowMeans(x)
        variance <- avg + rowMeans(x^2 * (1 + 1/r)) - avg^2
        upper <- ceiling(avg + 8 * sqrt(pmax(variance, 0)) + 1)
        repeat {
            short <- cdf(upper) < probs[2L]
            if (!any(short)) break
            upper[short] <- 2 * upper[short] + 1
        }
        for (j in 1:2) {
            lo <- rep(-1, n)
            hi <- upper
            while (any(hi - lo > 1)) {
                mid <- floor((lo + hi) / 2)
                above <- cdf(mid) >= probs[j]
                hi[above] <- mid[above]
                lo[!above] <- mid[!above]
            }
            limits[rows, j] <- hi
        }
    }
    limits
}

# Only paper launchers opt into this setting. Ordinary model calls remain
# independent of the environment. Child Rscript processes inherit the choice.
.gls_launcher_model <- function() {
  model <- tolower(trimws(Sys.getenv("GLS_COUNT_MODEL", unset = "kowal")))
  if (!model %in% c("kowal", "epinow2", "poisson"))
    stop("GLS_COUNT_MODEL must be kowal, epinow2 or poisson.", call. = FALSE)
  model
}

.gls_launcher_prior <- function() {
  model <- .gls_launcher_model()
  if (model != "poisson") model else NULL
}

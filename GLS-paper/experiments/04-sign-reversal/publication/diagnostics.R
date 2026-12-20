# Read only the three compact CSVs of each verified parent fit. The study
# screen is split R-hat <= 1.01 and ESS >= 400. Tail ESS and agreement are
# supplementary. Each design/strength summary weights fits equally.
s4p_diagnostics <- function(jobs, out) {
  keys <- c("design", "rho", "replicate")
  stopifnot(is.data.frame(jobs), all(c(keys, "dir") %in% names(jobs)),
            !anyNA(jobs[c(keys, "dir")]), !anyDuplicated(jobs[keys]))
  stat <- function(x, fun) if (all(is.na(x))) NA_real_ else fun(x, na.rm = TRUE)
  read_table <- function(dir, file, required) {
    path <- file.path(dir, file)
    if (!file.exists(path)) return(NULL)
    x <- tryCatch(read.csv(path, stringsAsFactors = FALSE, fill = FALSE),
                  error = function(e) NULL)
    if (all(required %in% names(x))) x else NULL
  }
  empty <- data.frame(status = "missing", parameters = NA_integer_, flagged = NA_integer_,
    unavailable = NA_integer_, max_rhat = NA_real_, min_ess = NA_real_, min_tail_ess = NA_real_,
    tau_status = "missing", tau_rhat = NA_real_, tau_ess = NA_real_, tau_tail_ess = NA_real_,
    network_status = "missing", network_rhat = NA_real_, network_ess = NA_real_,
    network_tail_ess = NA_real_, gls_signs_min = NA_real_, gls_signs_max = NA_real_,
    glss_signs_min = NA_real_, glss_signs_max = NA_real_, jaccard_pairs = 0L,
    jaccard_mean = NA_real_, jaccard_min = NA_real_)
  one_fit <- function(dir) {
    a <- empty
    d <- read_table(dir, "diagnostics.csv", c("ParameterType", "SplitRhat", "ESS"))
    if (!is.null(d)) d <- d[!d$ParameterType %in% "tau_fixed", , drop = FALSE]
    if (NROW(d)) {
      rh <- suppressWarnings(as.numeric(d$SplitRhat))
      ess <- suppressWarnings(as.numeric(d$ESS))
      tail <- if ("TailESS" %in% names(d)) suppressWarnings(as.numeric(d$TailESS)) else
        rep(NA_real_, nrow(d))
      unknown <- is.na(d$ParameterType) | is.na(rh) | !is.finite(ess)
      failed <- (!is.na(rh) & (rh > 1.01 | rh <= 0)) | (is.finite(ess) & ess < 400)
      for (name in intersect(c("PassRhat", "PassESS", "Converged"), names(d))) {
        pass <- as.logical(d[[name]])
        unknown <- unknown | is.na(pass)
        failed <- failed | (!unknown & !pass)
      }
      # Count incomplete rows separately even when another observed check fails.
      a$parameters <- nrow(d)
      a$flagged <- sum(failed)
      a$unavailable <- sum(unknown)
      a$max_rhat <- stat(rh, max)
      a$min_ess <- stat(ess, min)
      a$min_tail_ess <- stat(tail, min)
      for (name in c("tau", "network")) {
        i <- which(d$ParameterType == if (name == "tau") "tau" else "network_RMS")
        if (length(i) != 1L) next
        a[[paste0(name, "_rhat")]] <- rh[i]
        a[[paste0(name, "_ess")]] <- ess[i]
        a[[paste0(name, "_tail_ess")]] <- tail[i]
        a[[paste0(name, "_status")]] <- if (failed[i]) "flag" else if (unknown[i]) "missing" else "pass"
      }
      gaps <- any(unknown) || a$tau_status == "missing" || a$network_status == "missing"
      a$status <- if (any(failed)) "flag" else if (gaps) "missing" else "pass"
    }
    # Correct signs in BOTH windows among 58 active cross-links. GLSS applies
    # the same pooled support to each chain. These are counts, not precisions.
    s <- read_table(dir, "chain-signs.csv", c("chain", "decision", "cross_total", "cross_both_signs"))
    if (NROW(s)) for (name in c("gls", "glss")) {
      label <- if (name == "gls") "continuous" else "pooled_paired_1se"
      z <- s[s$decision %in% label, ]
      if (nrow(z) == 4L && setequal(z$chain, 1:4) && all(z$cross_total %in% 58L) &&
          all(z$cross_both_signs %in% 0:58)) {
        a[[paste0(name, "_signs_min")]] <- min(as.numeric(z$cross_both_signs))
        a[[paste0(name, "_signs_max")]] <- max(as.numeric(z$cross_both_signs))
      }
    }
    # The six pairwise Jaccards reflect chain-specific validation decisions.
    # Empty-empty support has undefined overlap and stays outside the mean.
    j <- read_table(dir, "support-agreement.csv", c("chain1", "chain2", "jaccard"))
    if (NROW(j) == 6L && all(j$chain1 %in% 1:4 & j$chain2 %in% 1:4 & j$chain1 != j$chain2) &&
        !anyDuplicated(paste(pmin(j$chain1, j$chain2), pmax(j$chain1, j$chain2)))) {
      x <- suppressWarnings(as.numeric(j$jaccard))
      x <- x[is.finite(x) & x >= 0 & x <= 1]
      a$jaccard_pairs <- length(x)
      a$jaccard_mean <- stat(x, mean)
      a$jaccard_min <- stat(x, min)
    }
    a
  }
  rows <- lapply(as.character(jobs$dir), one_fit)
  fits <- cbind(jobs[keys], if (length(rows)) do.call(rbind, rows) else empty[FALSE, ])
  counts <- function(x) data.frame(fits = nrow(x), pass = sum(x$status == "pass"),
    flag = sum(x$status == "flag"), missing = sum(x$status == "missing"),
    tau_flag = sum(x$tau_status == "flag"), tau_missing = sum(x$tau_status == "missing"),
    median_tau_rhat = stat(x$tau_rhat, median), median_tau_ess = stat(x$tau_ess, median),
    network_flag = sum(x$network_status == "flag"), network_missing = sum(x$network_status == "missing"),
    median_network_rhat = stat(x$network_rhat, median), median_network_ess = stat(x$network_ess, median),
    gls_signs_missing = sum(is.na(x$gls_signs_min)), glss_signs_missing = sum(is.na(x$glss_signs_min)),
    gls_signs_min = stat(x$gls_signs_min, min), glss_signs_min = stat(x$glss_signs_min, min),
    jaccard_pairs = sum(x$jaccard_pairs), jaccard_fits = sum(x$jaccard_pairs > 0),
    jaccard_mean = stat(x$jaccard_mean, mean), jaccard_min = stat(x$jaccard_min, min))
  groups <- unique(fits[c("design", "rho")])
  totals <- lapply(seq_len(nrow(groups)), function(i)
    counts(fits[fits$design == groups$design[i] & fits$rho == groups$rho[i], ]))
  totals <- if (length(totals)) do.call(rbind, totals) else counts(fits)[FALSE, ]
  if (!dir.exists(out)) dir.create(out, recursive = TRUE)
  write.csv(fits, file.path(out, "diagnostics-by-fit.csv"), row.names = FALSE)
  write.csv(cbind(groups, totals), file.path(out, "diagnostics-summary.csv"), row.names = FALSE)
  fits
}

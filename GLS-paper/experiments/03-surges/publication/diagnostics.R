# The caller verifies job identities. A diagnostic belongs to the continuous
# parent fit and is counted once, including when several DSS rules use it.
# Only the small diagnostics.csv next to each job.rds is needed.
study3_diagnostics <- function(jobs, out) {
  key <- c("scenario", "replicate", "method")
  stopifnot(is.data.frame(jobs), all(c(key, "dir") %in% names(jobs)),
            !anyNA(jobs[c(key, "dir")]), !anyDuplicated(jobs[key]))
  extreme <- function(x, fun) if (all(is.na(x))) NA_real_ else fun(x, na.rm = TRUE)
  number <- function(x) suppressWarnings(as.numeric(x))
  empty <- data.frame(status = "missing", reason = "no_file", available = FALSE,
    parameters = NA_integer_, flagged = NA_integer_, unavailable = NA_integer_,
    max_rhat = NA_real_, min_ess = NA_real_, min_tail_ess = NA_real_,
    network_status = "missing", network_pass = NA, network_rhat = NA_real_,
    network_ess = NA_real_, network_tail_ess = NA_real_,
    discount_changes = NA_character_, min_discount_changes = NA_integer_)

  one_fit <- function(dir) {
    a <- empty
    path <- file.path(dir, "diagnostics.csv")
    if (!file.exists(path)) return(a)
    d <- tryCatch(read.csv(path, colClasses = "character", na.strings = c("", "NA", "NaN"),
                           fill = FALSE, check.names = FALSE, strip.white = TRUE),
                  error = function(e) NULL)
    if (is.null(d) || anyDuplicated(names(d)) ||
        !all(c("ParameterType", "SplitRhat", "ESS") %in% names(d))) {
      a$reason <- "invalid_file"
      return(a)
    }
    d <- d[!d$ParameterType %in% "tau_fixed", , drop = FALSE]
    n <- nrow(d)
    if (!n) {
      a$reason <- "no_monitored_parameters"
      return(a)
    }
    rh <- number(d$SplitRhat)
    ess <- number(d$ESS)
    tail <- if ("TailESS" %in% names(d)) number(d$TailESS) else rep(NA_real_, n)
    # Apply the study cutoffs to the recorded values. Also retain explicit
    # failure flags in the CSV. A frozen chain can have infinite R-hat or ESS 0.
    incomplete <- is.na(d$ParameterType) | is.na(rh) | !is.finite(ess)
    failed <- (!is.na(rh) & (rh > 1.01 | rh <= 0)) | (is.finite(ess) & ess < 400)
    for (field in intersect(c("PassRhat", "PassESS"), names(d))) {
      pass <- as.logical(d[[field]])
      incomplete <- incomplete | is.na(pass)
      failed <- failed | (!is.na(pass) & !pass)
    }
    a$available <- TRUE
    a$parameters <- n
    a$flagged <- sum(failed)
    a$unavailable <- sum(incomplete)
    a$max_rhat <- extreme(rh, max)
    a$min_ess <- extreme(ess, min)
    # The historical pass rule uses R-hat and ESS. Newer exports also have
    # tail ESS and per-chain discount changes, reported separately below.
    a$min_tail_ess <- extreme(tail, min)
    net <- which(d$ParameterType == "network_RMS")
    if (length(net) == 1L) {
      a$network_rhat <- rh[net]
      a$network_ess <- ess[net]
      a$network_tail_ess <- tail[net]
      a$network_status <- if (failed[net]) "flag" else if (incomplete[net]) "missing" else "pass"
      if (a$network_status != "missing") a$network_pass <- !failed[net]
    }
    disc <- which(d$ParameterType == "discount")
    if (length(disc) == 1L && "DiscountChanges" %in% names(d)) {
      a$discount_changes <- d$DiscountChanges[disc]
      if (isTRUE(grepl("^[0-9]+([|][0-9]+)*$", a$discount_changes)))
        a$min_discount_changes <- min(number(strsplit(a$discount_changes, "|", fixed = TRUE)[[1L]]))
    }
    # A known failure takes precedence over gaps. flagged and unavailable
    # can overlap when one metric fails and the other is absent.
    gaps <- length(net) != 1L || any(incomplete)
    a$status <- if (any(failed)) "flag" else if (gaps) "missing" else "pass"
    a$reason <- paste(c(if (any(failed)) "failed_check",
                        if (any(incomplete)) "incomplete_rows",
                        if (!length(net)) "missing_network_RMS",
                        if (length(net) > 1L) "duplicate_network_RMS"), collapse = "|")
    a
  }

  rows <- lapply(as.character(jobs$dir), one_fit)
  fits <- cbind(jobs[key], if (length(rows)) do.call(rbind, rows) else empty[FALSE, ])
  rownames(fits) <- NULL
  summarize <- function(x) {
    data.frame(fits = nrow(x), pass = sum(x$status == "pass"), flag = sum(x$status == "flag"),
      missing = sum(x$status == "missing"), incomplete_rows = sum(x$unavailable > 0, na.rm = TRUE),
      network_pass = sum(x$network_status == "pass"), network_flag = sum(x$network_status == "flag"),
      network_missing = sum(x$network_status == "missing"),
      max_network_rhat = extreme(x$network_rhat, max), min_network_ess = extreme(x$network_ess, min),
      low_tail_ess = sum(x$min_tail_ess < 400, na.rm = TRUE),
      tail_ess_missing = sum(is.na(x$min_tail_ess)),
      discount_chain_stuck = sum(x$min_discount_changes == 0, na.rm = TRUE),
      discount_changes_missing = sum(is.na(x$min_discount_changes)))
  }
  groups <- unique(fits[c("scenario", "method")])
  totals <- lapply(seq_len(nrow(groups)), function(i) {
    summarize(fits[fits$scenario == groups$scenario[i] & fits$method == groups$method[i], ])
  })
  totals <- if (length(totals)) do.call(rbind, totals) else summarize(fits)[FALSE, ]
  if (!dir.exists(out)) dir.create(out, recursive = TRUE)
  write.csv(fits, file.path(out, "diagnostics-by-fit.csv"), row.names = FALSE)
  write.csv(cbind(groups, totals), file.path(out, "diagnostics-summary.csv"), row.names = FALSE)
  fits
}

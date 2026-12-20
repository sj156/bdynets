# One observation per replicate, design, fit and strength. Pair before
# estimating standard errors, including for links that occur in both designs.
s4p_tables <- function(scores, out) {
  key <- c("design", "rho", "replicate", "method")
  steady <- c("steady_correct", "false_reversal", "steady_pre", "steady_post",
              "wrong_steady_sign", "steady_retained")
  forecast <- c("mae", "rmse", "nlp", "coverage90", "width90")
  shared <- c("matched_reverse_correct", "excluded", "selected", forecast)
  metrics <- c("reverse_correct", "reversal_retained", "reverse_pre", "reverse_post",
               steady, shared)
  need <- c(key, metrics)
  if (!is.data.frame(scores) || anyDuplicated(names(scores)) || !all(need %in% names(scores)))
    stop("Invalid Study 4 columns. Missing: ", paste(setdiff(need, names(scores)), collapse = ", "))
  s <- scores[need]
  s$design <- as.character(s$design)
  s$method <- as.character(s$method)
  mixed <- s$design == "mixed"
  if (anyNA(s[key]) || anyDuplicated(s[key]) ||
      !all(s$design %in% c("common", "mixed")) || !all(s$method %in% c("GLS", "GLSS")) ||
      !is.numeric(s$rho) || !all(s$rho %in% c(.15, .20, .25, .30)) || any(s$rho[mixed] != .25) ||
      !is.numeric(s$replicate) || !all(s$replicate %in% 1:50))
    stop("Invalid or duplicate design, strength, replicate or method.")
  if (!all(vapply(s[metrics], is.numeric, logical(1))))
    stop("Study 4 metrics must be numeric.")
  for (m in metrics) {
    applicable <- mixed | !(m %in% steady)
    if (any(!is.finite(s[[m]][applicable])) || any(!is.na(s[[m]][!applicable])) ||
        any(is.nan(s[[m]]))) stop("Invalid or missing values for ", m)
  }
  rates <- c("reverse_correct", "matched_reverse_correct", "steady_correct", "false_reversal",
             "excluded", "coverage90", "wrong_steady_sign", "reversal_retained", "steady_retained")
  if (any(unlist(s[rates]) < 0 | unlist(s[rates]) > 1, na.rm = TRUE) ||
      !all(s$selected %in% 0:812) || any(unlist(s[forecast]) < 0))
    stop("Out-of-range rates, selected cross-link counts or losses.")
  if (any(abs(s$reverse_correct[mixed] - s$matched_reverse_correct[mixed]) > 1e-10))
    stop("Matched reversal recovery must use the 28 reversing downstream links in the mixed design.")

  # All included arms must have exactly the same 50 IDs. The common design
  # may supply additional strengths, which are tabulated only in the CSVs.
  rows <- function(design, rho, method) {
    z <- s[s$design == design & s$rho == rho & s$method == method, ]
    ix <- match(1:50, z$replicate)
    if (anyNA(ix)) stop("Incomplete Study 4 arm: ", design, ", ", rho, ", ", method)
    z[ix, , drop = FALSE]
  }
  summarize <- function(d, fields) {
    data.frame(metric = fields, n = nrow(d),
      mean = vapply(d[fields], mean, numeric(1)),
      se = vapply(d[fields], sd, numeric(1)) / sqrt(nrow(d)), row.names = NULL)
  }
  means <- contrasts <- list()
  for (design in c("common", "mixed")) {
    strengths <- if (design == "common") sort(unique(c(.25, s$rho))) else .25
    fields <- if (design == "common") setdiff(metrics, steady) else metrics
    for (rho in strengths) {
      a <- rows(design, rho, "GLS")
      b <- rows(design, rho, "GLSS")
      for (method in c("GLS", "GLSS")) {
        z <- if (method == "GLS") a else b
        means[[length(means) + 1L]] <- data.frame(design, rho, method, summarize(z, fields))
      }
      contrasts[[length(contrasts) + 1L]] <- data.frame(contrast = "GLSS minus GLS",
        design, rho, method = NA_character_, summarize(b[fields] - a[fields], fields))
    }
  }
  for (method in c("GLS", "GLSS")) {
    # Only the matched subset has the same reversal denominator across designs.
    delta <- rows("mixed", .25, method)[shared] - rows("common", .25, method)[shared]
    contrasts[[length(contrasts) + 1L]] <- data.frame(contrast = "mixed minus common",
      design = NA_character_, rho = .25, method, summarize(delta, shared))
  }
  means <- do.call(rbind, means)
  contrasts <- do.call(rbind, contrasts)
  if (!all(is.finite(unlist(c(means[c("mean","se")], contrasts[c("mean","se")])))))
    stop("Nonfinite Study 4 summary.")

  fmt <- function(x, digits) sprintf(paste0("%.", digits, "f"), ifelse(abs(x) < .5 * 10^(-digits), 0, x))
  cell <- function(x, field, delta = FALSE) {
    z <- x[x$metric == field, ]
    if (!nrow(z)) return("---")
    stopifnot(nrow(z) == 1L)
    scale <- if (field %in% rates) 100 else 1
    digits <- if (field == "mae") 3L else 1L
    paste0("$", fmt(scale * z$mean, digits), "$", if (delta) paste0(" (", fmt(scale * z$se, digits), ")"))
  }
  show <- c("reverse_correct", "steady_correct", "false_reversal", "excluded", "selected", "mae")
  line <- function(x) paste0(paste(x, collapse = " & "), " \\\\")
  block <- function(design) {
    z <- means[means$rho == .25 & means$design == design, ]
    d <- subset(contrasts, contrast == "GLSS minus GLS" & rho == .25)
    d <- d[d$design == design, ]
    cells <- function(x, delta = FALSE) vapply(show, function(m) cell(x, m, delta), "")
    c(line(c(if (design == "common") "Common" else "Mixed", "GLS", cells(z[z$method == "GLS", ]))),
      line(c("", "GLSS", cells(z[z$method == "GLSS", ]))),
      line(c("", "$\\Delta$", cells(d, TRUE))))
  }
  between <- subset(contrasts, contrast == "mixed minus common")
  matched <- function(method)
    cell(between[between$method == method, ], "matched_reverse_correct", TRUE)
  tex <- c("\\begin{table}[tbp]", "\\centering\\footnotesize\\setlength{\\tabcolsep}{1.8pt}",
    "\\caption{Sign recovery and one-step forecasts at $\\rho=0.25$ over 50 paired replicates.}",
    "\\label{tab:study4-mixed-reversal}",
    "\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}llrrrrrr@{}}", "\\toprule",
    line(c("Design", "Fit", "Reversing", "Steady", "False flip", "Excluded", "Kept", "MAE")),
    "\\midrule", block("common"), "\\addlinespace[4pt]", block("mixed"),
    "\\bottomrule", "\\end{tabular*}", "\\par\\smallskip\\begin{minipage}{\\linewidth}\\footnotesize",
    "Link scores use 812 cross-series pairs targeting series 3--30. Reversing and Steady give percentages",
    "retained with both training signs correct. All 56 active links reverse in Common. In Mixed, 28 reverse",
    "and 28 stay steady. False flip is the percentage of steady links retained with opposite estimated signs.",
    "Excluded is the percentage of 756 inactive links dropped. Kept counts selected links.",
    "MAE measures forecast error after the switch. $\\Delta$ is GLSS minus GLS.",
    "Parentheses give paired standard errors across replicates.",
    paste0("On the same 28 reversing links, recovery in Mixed minus Common was ",
      matched("GLS"), " percentage points for GLS and ", matched("GLSS"), " for GLSS."),
    "\\end{minipage}", "\\end{table}")
  if (!dir.exists(out)) dir.create(out, recursive = TRUE)
  s <- s[order(s$rho, s$design, s$replicate, s$method), ]
  write.csv(s, file.path(out, "study4-by-replicate.csv"), row.names = FALSE)
  write.csv(means, file.path(out, "study4-summary.csv"), row.names = FALSE)
  write.csv(contrasts, file.path(out, "study4-contrasts.csv"), row.names = FALSE)
  writeLines(tex, file.path(out, "study4-table.tex"))
  invisible(list(by_replicate = s, summary = means, contrasts = contrasts))
}

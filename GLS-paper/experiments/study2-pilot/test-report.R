# Run as Rscript --vanilla GLS-paper/experiments/study2-pilot/test-report.R
# Append --render to exercise the HTML report as well. No model code is loaded.
here <- dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)), fixed = TRUE)))
source(file.path(here, "report.R"))
out <- tempfile("pilot-report-")
jobs <- expand.grid(profile = "pilot", case_id = c("static", "partial"), replicate = 1:3,
                    model = paste0("M", 1:6), stringsAsFactors = FALSE)
jobs$status <- "complete"
jobs <- jobs[order(seq_len(nrow(jobs)) %% 5L), ]
results <- lapply(seq_len(nrow(jobs)), function(i) {
  z <- as.list(jobs[i, ])
  j <- as.integer(sub("M", "", z$model))
  z$panel_hash <- paste(z$case_id, z$replicate)
  z$metrics <- data.frame(count_MAE = z$replicate * j, trajectory_RMSE_active = j / 100,
    active_AP = 1 / j, dynamic_active_AP = if (z$case_id == "static") NA_real_ else j / 10,
    elapsed_seconds = 1.5, diagnostic_failures = as.integer(j == 2L))
  z$diagnostics <- data.frame(case_id = z$case_id, method = "dynamic_physical",
    Parameter = c("scale", "slope"), SplitRhat = c(1, 1 + (j == 2L) / 10),
    ESS = 600, Converged = c(TRUE, j != 2L))
  z
})
render <- function() {
  if ("--render" %in% commandArgs(TRUE)) {
    html <- rmarkdown::render(file.path(here, "report.Rmd"),
      params = list(report_dir = normalizePath(out)), output_dir = normalizePath(out),
      intermediates_dir = normalizePath(out), quiet = TRUE)
    stopifnot(file.exists(html), file.size(html) > 1024)
  }
}

full <- pilot_report(jobs, results, out)
stopifnot(nrow(full$diagnostics_by_replicate) == 72L,
  all(full$coverage$completed == 3L), nrow(full$paired_by_replicate) == 54L,
  all(file.exists(file.path(out, paste0(names(full), ".csv")))))
s <- subset(full$paired_summary, case_id == "partial" & metric == "count_MAE")
d <- as.numeric(sub("M", "", s$model)) - as.numeric(sub("M", "", s$reference))
stopifnot(nrow(s) == 9L, all(s$mean == 2 * d), max(abs(s$se - d / sqrt(3))) < 1e-12,
  setequal(paste(s$model, s$reference, sep = "-"), c("M2-M1", "M4-M3", "M6-M5",
    "M5-M3", "M6-M4", "M3-M1", "M4-M2", "M6-M1", "M6-M2")),
  all(subset(full$model_summary, case_id == "static" & metric == "dynamic_active_AP")$status == "unavailable"))
render()

bad <- results
bad[[1]]$panel_hash <- "wrong"
stopifnot(inherits(try(pilot_report(jobs, bad, out), silent = TRUE), "try-error"),
  inherits(try(pilot_report(jobs, rev(results), out), silent = TRUE), "try-error"),
  inherits(try(pilot_report(rbind(jobs, jobs[1, ]), c(results, results[1]), out),
               silent = TRUE), "try-error"))

i <- with(jobs, case_id == "partial" & model == "M6" & replicate != 2)
jobs$status[i] <- c("failed", "pending")
results[i] <- list(NULL)
partial <- pilot_report(jobs, results, out)
s <- subset(partial$paired_summary, case_id == "partial" & metric == "count_MAE" &
            model == "M6" & reference == "M4")
stopifnot(nrow(s) == 1L, s$planned == 3L, s$completed == 1L, s$finite_n == 1L,
          s$status == "incomplete", s$mean == 4, is.na(s$se),
          sum(partial$coverage$failed) == 1L, sum(partial$coverage$pending) == 1L)
render()

jobs$status <- "pending"
jobs$profile <- "smoke"
empty <- pilot_report(jobs, vector("list", nrow(jobs)), out)
stopifnot(nrow(empty$model_summary) == 0L, all(empty$coverage$completed == 0L),
          all(empty$paired_by_replicate$status == "incomplete"))
render()
message("Paired report fixtures passed.")

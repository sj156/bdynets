# Score the four reported sign-reversal panels on the same 30 series and 75 times.
# Rscript --vanilla score_paper_forecasts.R REP_DIR [output_directory]
source_file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "study_io.R"))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "driver-options.R"))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2)
rep_dir <- normalizePath(args[1], winslash = "/")
manifest <- read.csv(file.path(rep_dir, "panels.csv"))
rep_label <- basename(rep_dir)
stopifnot(grepl("^(rep|pilot)-[0-9]{3}$", rep_label))
rep_id <- as.integer(sub("^(rep|pilot)-", "", rep_label))
stopifnot(rep_id >= 1L, all(manifest$replicate == rep_id))
strengths <- c(0.15, 0.20, 0.25, 0.30)
labels <- c(GLS = "Full GLS", GLSS = "GLSS", "poisson-lasso" = "Poisson lasso",
            "graph-wavenet" = "Graph WaveNet", "pnar-1" = "PNAR(1)",
            "pnar-2" = "PNAR(2)", "sa-pgss" = "sa-PGSS")
if (bdynets:::.gls_launcher_selection()=="amplitude") labels <- labels[names(labels)!="GLSS"]
test_times <- 376:450
by_time <- totals <- list()

read_matrix <- function(path) unname(as.matrix(read.csv(path, header = FALSE)))
for (rho in strengths) {
  row <- manifest[manifest$rho == rho,]
  stopifnot(nrow(row) == 1L)
  panel_dir <- s4_case(rep_dir,row$case)
  panel_path <- file.path(panel_dir,s4_data_name())
  stopifnot(study_sha256(panel_path) == row$panel_sha256)
  panel <- readRDS(panel_path)
  stopifnot(identical(dim(panel$Y), c(450L,30L)),
            identical(as.integer(panel$split$train), 1:300),
            identical(as.integer(panel$split$validation), 301:375),
            identical(as.integer(panel$split$test), test_times))
  y <- unname(panel$Y[test_times,,drop = FALSE])
  stopifnot(all(is.finite(y)), all(y >= 0), all(y == floor(y)))
  methods_dir <- s4_methods(panel_dir)
  gls <- s4_gls_dir(panel_dir,Sys.getenv("BDYNETS_REVERSAL_METHODS","methods"))
  fit <- readRDS(file.path(gls, "scored.rds"))
  gls_scores <- read.csv(file.path(gls, "scores.csv"))
  panel_md5 <- unname(tools::md5sum(panel_path))
  stopifnot(fit$panel_md5 == panel_md5, identical(as.integer(fit$test), test_times),
            readRDS(file.path(methods_dir, "poisson-lasso", "fit.rds"))$panel_md5 == panel_md5,
            identical(read_matrix(file.path(methods_dir, "graph-wavenet/input/Y.csv")) * 1,
                      unname(panel$Y) * 1))
  for (key in names(labels)) {
    if (key %in% c("GLS", "GLSS")) {
      decision <- if (key == "GLS") "continuous" else "paired_1se"
      index <- as.character(unname(fit$decisions[decision]))
      mu <- unname(fit$predictions[[index]])
      recorded <- gls_scores[gls_scores$decision == decision,,drop = FALSE]
      expected <- c(recorded$test_MAE, recorded$test_deviance)
    } else {
      method_dir <- file.path(methods_dir, key)
      mu <- read_matrix(file.path(method_dir, "test-mean.csv"))
      recorded <- read.csv(file.path(method_dir, "metrics.csv"))
      stopifnot(recorded$test_cells == length(y))
      if ("panel_sha256" %in% names(recorded)) stopifnot(recorded$panel_sha256 == row$panel_sha256)
      expected <- c(recorded$mae, recorded$deviance)
    }
    stopifnot(nrow(recorded) == 1L, length(expected) == 2L,
              identical(dim(y), dim(mu)), is.numeric(mu), all(is.finite(mu)), all(mu >= 0))
    # Twice the saturated minus fitted log-likelihood. At y=0 this equals 2*mu.
    D <- 2 * (dpois(y, y, log = TRUE) - dpois(y, mu, log = TRUE))
    A <- abs(y - mu)
    overall <- c(mean(A), mean(D))
    if (!isTRUE(all.equal(expected, overall, tolerance = 1e-7)))
      stop("Recorded scores differ from per-cell forecast scores for ", row$case, "/", key)
    time_row <- data.frame(replicate = row$replicate, rho, method = key, panel_sha256 = row$panel_sha256,
                           time = test_times, MAE = rowMeans(A), deviance = rowMeans(D))
    stopifnot(isTRUE(all.equal(overall, c(mean(time_row$MAE), mean(time_row$deviance)))))
    by_time[[length(by_time) + 1L]] <- time_row
    totals[[length(totals) + 1L]] <- data.frame(replicate = row$replicate, rho, method = key, panel_sha256 = row$panel_sha256,
      test_cells = length(y), MAE = overall[1], deviance = overall[2])
  }
}
forecasts <- do.call(rbind, totals)
by_time <- do.call(rbind, by_time)
stopifnot(nrow(forecasts) == 4L*length(labels), nrow(by_time) == 300L*length(labels))
out <- if (length(args) == 2L) args[2] else file.path(rep_dir, "paper-evaluation")
dir.create(out, recursive=TRUE, showWarnings = FALSE)
write.csv(forecasts, file.path(out, "forecasts.csv"), row.names = FALSE)
write.csv(by_time, file.path(out, "by-time.csv"), row.names = FALSE)

# Body rows match the paper's deviance-first layout and bold each column's minimum.
score_columns <- lapply(c("deviance","MAE"), function(metric) {
  columns <- lapply(strengths, function(rho) {
    f <- forecasts[forecasts$rho == rho,]
    z <- f[[metric]][match(names(labels), f$method)]
    cells <- sprintf("%.4f", z)
    cells[z == min(z)] <- paste0("\\textbf{", cells[z == min(z)], "}")
    cells
  })
  do.call(cbind, columns)
})
body <- do.call(cbind, c(list(unname(labels)),score_columns))
rows <- paste0(apply(body, 1L, paste, collapse = " & "), " \\\\")
writeLines(rows, file.path(out, "forecast-rows.tex"))
cat("Verified", nrow(forecasts), "panel/method results and", nrow(by_time), "time-specific scores.\n")

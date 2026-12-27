# Rscript --vanilla GLS-paper/experiments/study2-pilot/test-metrics.R
# Deterministic posterior fixtures, no fitting or data files required.
pilot_test_metrics <- function(here) {
  source(file.path(here, "metrics.R"), local = TRUE)
  source(file.path(here, "..", "directed-grid", "paired-panel", "scripts", "grid_recovery.R"),
         local = TRUE)
  eq <- function(x, y) stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-12)))
  chain <- rep(1:4, c(800L, 1200L, 1000L, 900L))
  ids <- pilot_interval_ids(chain)
  stopifnot(!anyDuplicated(ids), all(table(chain[ids]) == 500L))
  eq(pilot_average_precision(c(TRUE, FALSE, TRUE), c(1, 1, 2)), (1 + 2/3) / 2)
  eq(pilot_average_precision(c(FALSE, TRUE, TRUE), c(1, 1, 2)), (1 + 2/3) / 2)
  eq(pilot_average_precision(c(FALSE, TRUE, TRUE), c(0, 0, 0)), 2/3)
  stopifnot(is.na(pilot_average_precision(c(FALSE, FALSE), c(1, 2))),
            is.na(pilot_average_precision(c(TRUE, TRUE), c(1, 2))))

  # A nontrivial final block, deliberate factor sign switches and a large
  # initial state test the time and draw indices used for posterior intervals.
  tr <- 1:66
  te <- 68:69
  pairs <- expand.grid(source = 1:3, target = 1:3)
  pairs$hop <- as.integer(pairs$source != pairs$target)
  pairs$pair_class <- ifelse(pairs$hop == 0L, "self", "one-hop")
  kind <- c("self", "persistent", "dynamic", "both", "self",
            "inactive", "inactive", "inactive", "self")
  base <- c(9, 2, 0, -1, 9, 0, 0, 0, 9)
  loading <- c(0, 0, 1, -1, 0, 0, 0, 0, 0)
  beta <- rep(c(1, -1), length.out = 69)
  truth <- base + outer(loading, beta)
  input <- list(case_id = "partial", truth_theta = truth, truth_type = kind,
                pairs = pairs, split = list(train = tr, validation = 67L, test = te),
                Y = matrix(3, 69L, 3L), truth_lambda = matrix(2, 69L, 3L))
  chain_sign <- rep(c(1, -1), each = 4)
  fit <- list(method = "dynamic_physical", pairs = pairs, chain_id = rep(1:2, each = 4),
              theta_bar = matrix(base, 8L, 9L, byrow = TRUE) + rep(c(-.1, .1), 4),
              L = array(outer(chain_sign, loading), c(8L, 9L, 1L)),
              beta_path = array(outer(chain_sign, c(99, beta[tr])), c(8L, 67L, 1L)))
  fit$amplitude <- sqrt(fit$theta_bar^2 + fit$L[, , 1L]^2)
  make_score <- function(fit, input, selected) {
    estimate <- grid_training_estimate(fit, length(tr))
    recovery <- grid_recovery(input, estimate,
      list(continuous = rep(1, 9), paired_1se = as.numeric(selected)),
      list(continuous = rep(TRUE, 9), paired_1se = selected))
    c(recovery, list(training_rows = tr, test_rows = te,
        scores = data.frame(method = fit$method, case_id = input$case_id,
          summary = c("paired_1se", "continuous"), count_MAE = c(0, 1),
          count_RMSE = c(0, 1), mean_neg_log_prob = 1.5, coverage95 = 1, width95 = 6),
        predictions = list(continuous = list(mean = matrix(2, 2, 3)),
                           paired_1se = list(mean = matrix(3, 2, 3)))))
  }
  keep <- seq_len(9L) %in% c(1, 2, 3, 5, 6, 9)
  score <- make_score(fit, input, keep)
  out <- pilot_metrics(input, fit, score)
  m <- out$metrics
  stopifnot(nrow(m) == 1L, all(vapply(m, is.numeric, logical(1))),
            nrow(out$links) == 6L, all(out$links$source != out$links$target),
            m$dss_TP == 2L, m$dss_FP == 1L, m$dss_FN == 1L, m$dss_selected == 3L,
            m$active_AP == 1, m$persistent_AP == 1, m$dynamic_AP == 1,
            m$dynamic_screen_F1 == 1, m$dynamic_screen_FP == 0, m$dynamic_active_AP == 1, m$persistent_active_AP == 1,
            m$comovement_sign_accuracy == 1, m$coefficient_coverage95_active == 1,
            all(is.na(out$links$coefficient_coverage95[!out$links$active])),
            m$count_MAE == 1, m$dss_count_MAE == 0,
            m$intensity_RMSE == 0, m$dss_intensity_RMSE == 1)
  eq(m$dss_precision, 2/3)
  eq(m$dss_recall, 2/3)
  eq(m$dss_F1, 2/3)
  eq(m$coefficient_width95_active, .2)
  eq(m$comovement_RMSE, 0)
  eq(m$trajectory_RMSE_active, 0)
  eq(m$false_variation_static, 0)

  screened <- score
  screened$screen <- bdynets::gls_screen(fit$amplitude)
  screened$pair_recovery$selected[screened$pair_recovery$summary == "continuous"] <- screened$screen$selected
  screened$predictions$paired_1se <- NULL
  screened$scores <- subset(screened$scores, summary == "continuous")
  primary <- pilot_metrics(input, fit, screened)
  stopifnot(primary$metrics$amplitude_F1 == primary$metrics$screen_F1,
            !any(startsWith(names(primary$metrics),"dss_")))

  # An empty sparse decision does not change the continuous estimates.
  empty <- make_score(fit, input, rep(FALSE, 9))
  z <- pilot_metrics(input, fit, empty)$metrics
  stopifnot(is.na(z$dss_precision), z$dss_recall == 0, z$dss_F1 == 0)
  eq(m[!startsWith(names(m), "dss_")], z[!startsWith(names(z), "dss_")])

  # A rank-zero fit on changing truth loses both varying links but retains
  # the right training means. Its tied dynamic scores have baseline AP.
  fit$method <- "static_physical"
  fit$L[] <- fit$beta_path[] <- 0
  fit$amplitude <- abs(fit$theta_bar)
  z <- pilot_metrics(input, fit, make_score(fit, input, keep))$metrics
  eq(z$dynamic_screen_recall, 0)
  eq(z$dynamic_AP, 2/6)
  eq(z$dynamic_active_AP, 2/3)
  eq(z$coefficient_coverage95_active, 1/3)
  eq(z$trajectory_RMSE_active, sqrt(2/3))
  eq(z$centered_RMSE_active, sqrt(2/3))
  eq(z$centered_RMSE_dynamic, 1)
  eq(z$mean_RMSE_active, 0)
  eq(z$comovement_RMSE, sqrt(1/3))
  eq(z$comovement_sign_accuracy, 0)

  input$case_id <- "static"
  input$truth_type[3:4] <- "persistent"
  input$truth_theta[3, ] <- 1
  input$truth_theta[4, ] <- -1
  z <- pilot_metrics(input, fit, make_score(fit, input, keep))$metrics
  stopifnot(is.na(z$dynamic_AP), is.na(z$dynamic_active_AP),
            is.na(z$centered_RMSE_dynamic), is.na(z$comovement_sign_accuracy))
  eq(z$false_variation_static, 0)
  eq(z$comovement_RMSE, 0)
  message("Study 2 pilot metric checks passed.")
}

if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  pilot_test_metrics(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE))))
}

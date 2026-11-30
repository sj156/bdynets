# Exercise both full neural architectures on one small chronological panel.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
shared <- dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE))))
source(file.path(shared, "01-graph-error", "neural-models.R"))
source(file.path(shared, "01-graph-error", "neural-training.R"))
set.seed(230L)
counts <- matrix(rpois(48L * 4L, 3), 48L, 4L)
counts[, 4L] <- 2L
adjacency <- matrix(0, 4L, 4L)
adjacency[cbind(c(2, 3, 3), c(1, 1, 2))] <- 1
panel <- list(Y = counts, graph = list(A = adjacency), covariates = cbind(sin(1:48)),
              split = list(train = 1:28, validation = 29:40, test = 41:48))
changed <- panel
changed$Y[41L, 1L] <- 99L
samples <- study1_neural_samples(panel)
perturbed <- study1_neural_samples(changed)
first_test <- samples$split$test[1L]
stopifnot(samples$scale[4L] == 1, identical(samples$center, perturbed$center),
          identical(samples$scale, perturbed$scale),
          identical(samples$x[seq_len(first_test), , , ], perturbed$x[seq_len(first_test), , , ]),
          perturbed$x[first_test + 1L, 1L, 1L, 12L] == (99 - samples$center[1L]) / samples$scale[1L])

out <- tempfile("study1-neural-training-")
dir.create(out)
for (method in c("stgcn", "graph-wavenet")) {
  pred <- study1_neural_forecast(method, panel, "smoke", 1234L, out)$mean
  path <- file.path(out, method)
  csv <- as.matrix(read.csv(paste0(path, "-mean.csv"), header = FALSE))
  meta <- jsonlite::read_json(paste0(path, ".json"), simplifyVector = TRUE)
  history <- meta$validation_mae_by_epoch
  expected <- if (history[2L] < history[1L] - 1e-4) 2L else 1L
  stopifnot(length(history) == 2L, meta$selected_epoch == expected,
            meta$validation_mae == history[expected], identical(dim(pred), c(8L, 4L)),
            all(pred > 0), max(abs(csv - pred)) < 1e-10)

  model <- study1_neural_model(method, dim(samples$x)[2L], adjacency)
  model$load_state_dict(torch::torch_load(paste0(path, "-weights.pt")))
  model$eval()
  predict_rows <- function(rows) {
    x <- torch::torch_tensor(samples$x[rows, , , , drop = FALSE], dtype = torch::torch_float())
    z <- torch::with_no_grad(as.array(model(x)[, 1L, , 1L]))
    sweep(sweep(z, 2L, samples$scale, "*"), 2L, samples$center, "+")
  }
  mae <- mean(abs(predict_rows(samples$split$validation) - panel$Y[panel$split$validation, ]))
  stopifnot(abs(mae - meta$validation_mae) < 1e-6,
            max(abs(pmax(predict_rows(samples$split$test), 1e-6) - pred)) < 1e-6)

  changed_pred <- study1_neural_forecast(method, changed, "smoke", 1234L, out)$mean
  changed_meta <- jsonlite::read_json(paste0(path, ".json"), simplifyVector = TRUE)
  stopifnot(identical(changed_meta$validation_mae_by_epoch, history),
            identical(changed_meta$selected_epoch, meta$selected_epoch),
            identical(changed_pred[1L, ], pred[1L, ]))
}
cat("Study 1 neural validation, weight reload, rolling test inputs and artifacts passed.\n")

# Source in the launcher's environment, where root is the absolute bundle path.
source(file.path(root, "count", "engine.R"), local = TRUE)
source(file.path(root, "neural", "engine.R"), local = TRUE)

study_neural <- c("mlp", "stgcn", "gwn")
study_refs <- c("seasonal", "persistence")

# Use the actual ordered application offsets. E.g. PeMS PNAR(2) uses 1 and 480.
count_methods <- function(d) {
  lags <- if (!is.null(d$lag_counts)) names(d$lag_counts) else
    strsplit(as.character(d$lags), "/", fixed = TRUE)[[1L]]
  stopifnot(length(lags) %in% 1:6, all(is.finite(as.integer(lags))),
            all(as.integer(lags) > 0L), all(diff(as.integer(lags)) > 0L))
  tag <- paste0("pnar", seq_along(lags))
  c("pnar", paste0(tag, "-pool"), paste0(tag, "-site"),
    "ridge", "lasso", "own-pool", "baseline-pool")
}

# Neural diagnostics are opt-in. Neither Bayesian jobs nor the deterministic
# count and historical controls need Python, NumPy or PyTorch.
competitor_check <- function(root, methods) {
  models <- intersect(methods, study_neural)
  if (!length(models)) return(invisible(TRUE))
  python <- .neural_python()
  path <- normalizePath(file.path(root, "neural"), mustWork = TRUE)
  stopifnot(all(file.exists(file.path(path, c("train.py", "architectures.py", "gwn.py")))))
  # A failed NumPy/PyTorch bridge can be invisible to a simple version check.
  check <- paste(c(
    "import sys",
    "sys.path.insert(0, sys.argv[1])",
    "import numpy as np, torch, architectures",
    "def ver(v): return tuple(int(z) for z in v.split('.')[:2])",
    "if ver(np.__version__) < (1,24) or ver(torch.__version__) < (2,1): raise RuntimeError('Upgrade NumPy or PyTorch')",
    "torch.set_num_threads(1)",
    "x = torch.from_numpy(np.ones((2, 3), dtype=np.float32))",
    "if x.numpy().sum() != 6: raise RuntimeError('NumPy and PyTorch bridge failed')",
    "print('NumPy', np.__version__, 'PyTorch', torch.__version__)"
  ), collapse = "\n")
  output <- suppressWarnings(system2(python, c("-B", "-c", shQuote(check), shQuote(path)),
                                     stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(output, "status")))
    stop("Neural preflight failed for ", python,
         ". Install neural/requirements.txt and set BDYNETS_PYTHON to its interpreter.\n",
         paste(tail(output, 8L), collapse = "\n"), call. = FALSE)
  message(python, "  ", paste(output, collapse = "\n"))
  invisible(TRUE)
}

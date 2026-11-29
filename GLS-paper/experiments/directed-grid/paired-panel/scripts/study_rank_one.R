# Local accelerator for the rank-one directed-grid study sampler. The copied
# functions resolve the two numerical kernels in a private environment.
grid_study_chain_kernel <- function() {
  ns <- asNamespace("bdynets")
  local <- new.env(parent = ns)
  source_code <- r"---(
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <math.h>

/* Port of the scalar branch of .gls_study_reference_update_one, including
   its capped objective, step-stopping tolerance and backtracking rule. */
SEXP grid_study_ref(SEXP counts, SEXP design, SEXP offsets, SEXP settings) {
    int times = Rf_nrows(counts), nodes = Rf_ncols(counts);
    if (XLENGTH(design) != (R_xlen_t)times*nodes ||
        XLENGTH(offsets) != XLENGTH(design) ||
        (XLENGTH(settings) != 4 && XLENGTH(settings) != 6))
        Rf_error("Invalid dimensions for rank-one study update.");
    const double *hmat = REAL(design), *offset = REAL(offsets);
    const double *yreal = TYPEOF(counts) == REALSXP ? REAL(counts) : NULL;
    const int *yint = yreal ? NULL : INTEGER(counts);
    double delta = REAL(settings)[0], limit = REAL(settings)[1];
    double tolerance = REAL(settings)[2];
    int maxiter = (int)REAL(settings)[3];
    SEXP result = PROTECT(Rf_allocMatrix(REALSXP, times + 1, 2));
    double *means = REAL(result), *cov = means + times + 1;
    double *h = (double *)R_alloc(nodes, sizeof(double));
    double *o = (double *)R_alloc(nodes, sizeof(double));
    double *y = (double *)R_alloc(nodes, sizeof(double));
    /* Rolling forecasts can continue a previously filtered path. */
    means[0] = XLENGTH(settings) == 6 ? REAL(settings)[4] : 0;
    cov[0] = XLENGTH(settings) == 6 ? REAL(settings)[5] : 1;
    for (int t = 0; t < times; ++t) {
        if (t % 256 == 0) R_CheckUserInterrupt();
        for (int j = 0; j < nodes; ++j) {
            R_xlen_t k = ((R_xlen_t)j)*times + t;
            h[j] = hmat[k];
            o[j] = offset[k];
            y[j] = yreal ? yreal[k] : yint[k];
        }
        double a = means[t], b = a, precision = 1.0/(cov[t]/delta);
        for (int iter = 0; ; ++iter) {
            long double obs_grad = 0, obs_hess = 0, obs_loss = 0;
            for (int j = 0; j < nodes; ++j) {
                double eta = o[j] + h[j]*b;
                if (eta > limit) Rf_error("Reference-filter linear predictor exceeded its numerical limit.");
                double mu = exp(fmax(eta, -limit));
                obs_grad += h[j]*(mu-y[j]);
                obs_hess += (h[j]*h[j])*mu;
                obs_loss += mu - y[j]*eta;
            }
            double grad = precision*(b-a) + (double)obs_grad;
            double hess = precision + (double)obs_hess;
            if (iter == maxiter || fabs(grad/hess) < tolerance) {
                if (iter == maxiter && fabs(grad) > 1e-5)
                    Rf_error("Reference-filter Newton iteration did not converge.");
                means[t+1] = b;
                cov[t+1] = 1.0/hess;
                break;
            }
            double old = 0.5*precision*((b-a)*(b-a)) + (double)obs_loss;
            double scale = 1.0, step = grad/hess;
            for (;;) {
                double candidate = b - scale*step;
                long double trial_loss = 0;
                for (int j = 0; j < nodes; ++j) {
                    double eta = o[j] + h[j]*candidate;
                    if (eta > limit) { trial_loss = INFINITY; break; }
                    trial_loss += exp(fmax(eta, -limit)) - y[j]*eta;
                }
                double value = 0.5*precision*((candidate-a)*(candidate-a)) + (double)trial_loss;
                if (R_FINITE(value) && value <= old + 1e-10) { b = candidate; break; }
                scale *= 0.5;
                if (scale < 0x1p-20) Rf_error("Reference-filter Newton line search failed.");
            }
        }
    }
    UNPROTECT(1);
    return result;
}
)---"
  # The library is private to this R process; subsequent calls reuse it.
  build <- file.path(tempdir(), "grid-study-kernel")
  dll <- file.path(build, paste0("grid_study_ref", .Platform$dynlib.ext))
  if (!file.exists(dll)) {
    dir.create(build, showWarnings = FALSE)
    old_dir <- setwd(build)
    on.exit(setwd(old_dir), add = TRUE)
    writeLines(source_code, "grid_study_ref.c")
    rexec <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "R.exe" else "R")
    if (.Platform$OS.type == "windows" && nzchar(Sys.which("gcc"))) {
      # Portable R installations may be outside the Rtools default prefix.
      # Link this plain C routine to the running R's DLL with its Rtools GCC.
      bin <- dirname(rexec)
      status <- system2("gcc", c("-O2", "-shared", shQuote(paste0("-I", R.home("include"))),
        "grid_study_ref.c", shQuote(paste0("-L", bin)), "-lR", "-o", basename(dll)),
        stdout = "build.log", stderr = "build.log")
    } else {
      status <- system2(rexec, c("CMD", "SHLIB", "grid_study_ref.c"),
                        stdout = "build.log", stderr = "build.log")
    }
    if (status != 0L || !file.exists(dll))
      stop(paste(readLines("build.log", warn = FALSE), collapse = "\n"))
    setwd(old_dir)
  }
  lib <- dyn.load(dll)
  local$grid_ref <- getNativeSymbolInfo("grid_study_ref", lib)$address
  reference_filter <- function(Y, X, Q, pairs, alpha, gamma, theta_bar, L,
                               discount, cfg, d = NULL, H = NULL, offset = NULL) {
    if (ncol(L) != 1L)
      stop("Grid acceleration requires a rank-one study.")
    if (is.null(H) || is.null(offset)) {
      comp <- .gls_study_pair_components(X, pairs, theta_bar, L, ncol(Y), 1L, d)
      H <- comp$H
      offset <- .gls_study_baseline_matrix(alpha, gamma, Q) + comp$static
    }
    path <- .Call(grid_ref, Y, H, offset,
                  c(discount, cfg$reference_eta_limit, cfg$reference_newton_tolerance,
                    cfg$reference_newton_max_iterations))
    n <- nrow(Y)
    list(m = path[, 1L, drop = FALSE], C = array(path[, 2L], c(1L, 1L, n+1L)),
         W = array((1 / discount - 1) * path[seq_len(n), 2L], c(1L, 1L, n)),
         offset = offset, H = H)
  }
  ffbs <- function(ystar, omega, offset, H, W) {
    draw <- .gls_ffbs_rank1_cpp(ystar - offset, H, omega, W)
    # Both samplers generate the entire path jointly, including the diffuse
    # time-zero state. Match the study's C0 - B R B' variance with jitter.
    R0 <- 1 + W[1L]
    B0 <- (1 / sqrt(R0 + 1e-10))^2
    mean0 <- B0 * draw[1L]
    init <- attr(draw, "initial")
    scale <- sqrt((1 - (B0*R0)*B0 + 1e-10) / (1 - B0 + 1e-10))
    matrix(c(mean0 + scale * (init - mean0), as.numeric(draw)), ncol = 1L)
  }
  environment(reference_filter) <- local
  environment(ffbs) <- local
  local$.gls_study_reference_filter <- reference_filter
  local$.gls_study_ffbs_factor_discount <- ffbs
  for (name in c(".gls_study_discount_grid_probabilities",
                 ".gls_study_update_static_with_reference_correction",
                 ".gls_study_loading_factor_interweave_move", ".gls_study_fit_chain")) {
    f <- get(name, envir = ns, inherits = FALSE)
    environment(f) <- local
    assign(name, f, envir = local)
  }
  local$.gls_study_fit_chain
}

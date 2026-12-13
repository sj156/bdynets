# Generate one or more independent manuscript-size panels using CRAN simu.SEPP.
# Rscript --vanilla generate.R OUTPUT_ROOT FIRST_REPLICATE LAST_REPLICATE
source_file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "study_io.R"))
source(file.path(dirname(normalizePath(gsub("~+~", " ", source_file_arg, fixed=TRUE))), "driver-options.R"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, all(grepl("^[0-9]{1,3}$", args[2:3])))
out <- normalizePath(args[1], winslash = "/", mustWork = FALSE)
ids <- as.integer(args[2:3])
stopifnot(ids[1] >= 1L, ids[2] >= ids[1], ids[2] <= 100L)
strengths <- c(.15, .20, .25, .30)
master_seed <- 20261129L
archive_url <- "https://cloud.r-project.org/src/contrib/changepoints_1.1.0.tar.gz"
archive_hash <- "73b7e389d8d5590d91ecb369f57b80f605b3c9f231da04be54a650b9b9c593f1"
source_hash <- "809aeac003495950059395de388ff61ecdeee48dc5162618f2e44740d1d1c4f7"
prov <- file.path(out, "provenance")
dir.create(prov, recursive = TRUE, showWarnings = FALSE)
archive <- file.path(prov, basename(archive_url))
if (!file.exists(archive)) {
  tmp <- tempfile(tmpdir = prov)
  success <- tryCatch({ utils::download.file(archive_url, tmp, mode = "wb"); TRUE },
                      error = function(e) FALSE)
  if (!success || !identical(study_sha256(tmp), archive_hash)) {
    utils::download.file(sub("contrib/", "contrib/Archive/changepoints/", archive_url), tmp, mode = "wb")
  }
  stopifnot(identical(study_sha256(tmp), archive_hash), file.rename(tmp, archive))
}
stopifnot(identical(study_sha256(archive), archive_hash))
source_file <- file.path(prov, "changepoints", "R", "SEPP.R")
if (!file.exists(source_file)) utils::untar(archive, files = "changepoints/R/SEPP.R", exdir = prov)
stopifnot(identical(study_sha256(source_file), source_hash))
native <- new.env(parent = globalenv())
sys.source(source_file, native)

K <- 30L
labels <- sprintf("series_%02d", seq_len(K))
full_A <- 1 - diag(K)
dimnames(full_A) <- list(labels, labels)
graph <- bdynets::gls_graph(data.frame(name = labels), A = full_A)
split <- list(train = 1:300, validation = 301:375, test = 376:450)
v <- rep(c(1, -1), K / 2L)
pilot <- file.path(dirname(normalizePath(gsub("~+~"," ",source_file_arg,fixed=TRUE))),
                   "reference","pilot-001")
keep_rds <- function(x, path, original=NULL) {
  # File headers carry the writer's R version and encoding. Preserve the
  # original pilot bytes only after the pinned generator reproduces its values.
  if (!is.null(original) && !identical(x,readRDS(original)))
    stop("Regenerated data differ from the original pilot: ", original)
  if (file.exists(path)) {
    if (!identical(readRDS(path), x)) stop("Frozen file differs: ", path)
  } else if (!is.null(original)) {
    bdynets::bdynets_atomic_write(path,function(dest) {
      if (!file.copy(original,dest,overwrite=TRUE)) stop("Unable to stage original pilot: ",original)
    })
  } else {
    bdynets::bdynets_atomic_write(path, function(dest) saveRDS(x, dest, version = 3))
  }
}
RNGkind("L'Ecuyer-CMRG")
set.seed(master_seed)
stream <- .Random.seed
for (id in seq_len(ids[2])) {
  records <- list()
  for (j in seq_along(strengths)) {
    seed <- stream
    stream <- parallel::nextRNGStream(stream)
    if (id < ids[1]) next
    .Random.seed <- seed
    rho <- strengths[j]
    A <- matrix(0, K, K, dimnames = list(labels, labels))
    A[, 1:2] <- rho * cbind(v, -v)
    y0 <- stats::rpois(K, .5)
    first <- native$simu.SEPP(.5, 150L, A, 6, vzero = y0)
    last <- native$simu.SEPP(.5, 300L, -A, 6, vzero = first[, 150L])
    Y <- t(cbind(first, last))
    storage.mode(Y) <- "double"
    colnames(Y) <- labels
    pre <- matrix(as.double(y0), nrow = 1L, dimnames = list(NULL, labels))
    stopifnot(identical(dim(Y), c(450L, K)), all(is.finite(Y)), all(Y >= 0 & Y == floor(Y)),
              sum(A[row(A) != col(A)] != 0) == 58L, sum(diag(A) != 0) == 2L)
    panel <- list(Y = Y, pre_history = pre, split = split,
                  covariates = matrix(numeric(0), nrow = 450L, ncol = 0L), graph = graph)
    truth <- list(A_pre = A, A_post = -A, change_response = 151L, rho = rho)
    rep_dir <- s4_rep(out,id)
    case <- sprintf("rho-%03d", round(rho * 100))
    folder <- s4_case(rep_dir,case)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    input <- file.path(folder,s4_data_name())
    original <- function(name) if(id==1L) file.path(pilot,case,name) else NULL
    keep_rds(panel, input, original("panel.rds"))
    keep_rds(truth, file.path(folder, "truth.rds"), original("truth.rds"))
    keep_rds(seed, file.path(folder, "rng-stream.rds"), original("rng-stream.rds"))
    records[[j]] <- data.frame(replicate = id, rho = rho, case = case, panel_sha256 = study_sha256(input),
      truth_sha256 = study_sha256(file.path(folder, "truth.rds")), master_seed = master_seed,
      stream_number = 5L * (id - 1L) + j, stringsAsFactors = FALSE)
  }
  # The published pilot allocated five streams per replicate. Reserve the
  # unused fifth stream so every retained panel has its original identity.
  stream <- parallel::nextRNGStream(stream)
  if (id >= ids[1]) {
    dir.create(rep_dir,recursive=TRUE,showWarnings=FALSE)
    manifest <- do.call(rbind, records)
    bdynets::bdynets_atomic_write(file.path(rep_dir, "panels.csv"),
      function(dest) write.csv(manifest, dest, row.names = FALSE))
    print(manifest[c("replicate", "rho", "panel_sha256")], row.names = FALSE)
  }
}

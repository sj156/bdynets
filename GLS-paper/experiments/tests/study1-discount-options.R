# Exercise the public driver and the four sampler chains on frozen panels.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
paper <- dirname(dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))))
check_discount_options <- function() {
  root <- tempfile("study1 discount ")
  on.exit(unlink(root, recursive = TRUE))
  panels <- file.path(root, "panels")
  result <- file.path(root, "custom")
  case <- "01-graph-error"
  scenario <- "--scenario=T100-error0"
  cli <- function(action, ..., output = result, driver = "study1-gls.R", fail = FALSE) {
    args <- c("--vanilla", file.path(paper, "tools", driver), paste0("--action=", action),
              "--profile=smoke", "--cores=1", paste0("--output=", output),
              paste0("--data-root=", panels), ...)
    run <- processx::run(file.path(R.home("bin"), "Rscript"), args, error_on_status = FALSE,
                         stderr_to_stdout = TRUE)
    if ((run$status != 0L) != fail) stop(paste(args, collapse = " "), "\n", run$stdout)
    run$stdout
  }
  range <- "--discount-range=0.85,0.98"
  discrete <- "--discount-grid=0.85,0.90,0.97"
  for (flags in list("--discount-grid=", "--discount-grid=0.9,", "--discount-grid=0.9,0.90",
                     "--discount-grid=0.9,1", "--discount-grid=0.9,NaN", "--discount-range=0.9",
                     "--discount-range=0.95,0.85", "--discount-range=0,0.91", c(range, discrete)))
    cli("plan", flags, fail = TRUE)
  cli("data", range, fail = TRUE)
  cli("plan", range, driver = "study1-competitors.R", fail = TRUE)
  plan <- cli("plan", scenario, range)
  stopifnot(grepl("0.85", plan, fixed = TRUE), grepl("0.98", plan, fixed = TRUE), !dir.exists(root))

  cli("data", "--scenario=T100-error0,T100-error25")
  files <- list.files(panels, "^panel[.]rds$", recursive = TRUE, full.names = TRUE)
  original <- tools::md5sum(files)
  stopifnot(length(original) == 2L)
  rep_dir <- function(output, condition, method)
    file.path(output, case, condition, "rep-00001", method)
  check_fit <- function(path, expected) {
    job <- readRDS(file.path(path, "job.rds"))
    stopifnot(identical(job$status, "complete"))
    if (job$method == "gls-flat") path <- readLines(file.path(path, "shared-fit.txt"))
    fit <- readRDS(file.path(path, "fit.rds"))
    draws <- bdynets::gls_read_general_draws(fit, "discount")
    grid <- fit$control$discount_grid
    stopifnot(isTRUE(all.equal(grid, expected)), setequal(draws$chain_id, 1:4),
              all(draws$discount %in% grid), identical(fit$control$discount_update, "collapsed"),
              isTRUE(all.equal(fit$control$discount_prior, rep(1/length(grid), length(grid)))))
    job$fit_id
  }
  cli("run", scenario, range)
  methods <- c("gls", "gls-restricted", "gls-flat")
  for (m in methods)
    check_fit(rep_dir(result, "T100-error0", m), seq(.85, .98, length.out = 10L))
  gls_job <- file.path(rep_dir(result, "T100-error0", "gls"), "job.rds")
  before <- tools::md5sum(gls_job)
  cli("run", scenario, "--method=gls", range)
  cli("run", scenario, "--method=gls", discrete, fail = TRUE)
  stopifnot(identical(tools::md5sum(gls_job), before))
  # Emulate interruption between the four completed chains and result collection.
  interrupted <- readRDS(gls_job)
  interrupted$status <- "running"
  saveRDS(interrupted, gls_job)
  fit_dir <- dirname(gls_job)
  unlink(file.path(fit_dir, c("fit.rds", "scored-posterior.rds")))
  chunks <- list.files(file.path(fit_dir, "checkpoint"), "^chunk-.*[.]rds$",
                       recursive = TRUE, full.names = TRUE)
  checksums <- tools::md5sum(chunks)
  cli("run", scenario, "--method=gls", discrete, fail = TRUE)
  cli("run", scenario, "--method=gls", range)
  resumed <- readRDS(gls_job)
  stopifnot(length(checksums) > 0L, identical(checksums, tools::md5sum(chunks)),
            identical(resumed$status, "complete"), identical(resumed$scores, interrupted$scores))

  # The same count panel and seed can be used at another graph-error level.
  # A different prior must create a distinct shared flat fit.
  cli("run", "--scenario=T100-error25", "--method=gls-flat", discrete)
  flat <- rep_dir(result, "T100-error25", "gls-flat")
  check_fit(flat, c(.85, .90, .97))
  a <- readLines(file.path(flat, "shared-fit.txt"))
  b <- readLines(file.path(rep_dir(result, "T100-error0", "gls-flat"), "shared-fit.txt"))
  stopifnot(!identical(a, b))
  stopifnot(grepl("Incompatible saved method versions", cli("report", fail = TRUE), fixed = TRUE))
  one <- file.path(root, "single")
  cli("run", scenario, "--method=gls", "--discount-grid=0.81", output = one)
  check_fit(rep_dir(one, "T100-error0", "gls"), .81)

  default <- file.path(root, "paper")
  cli("run", scenario, "--method=gls", output = default)
  path <- rep_dir(default, "T100-error0", "gls")
  check_fit(path, (90:99)/100)
  saved <- tools::md5sum(file.path(path, "job.rds"))
  cli("run", scenario, "--method=gls", "--discount-range=0.90,0.99", output = default)
  cli("run", scenario, "--method=gls", paste0("--discount-grid=", paste((90:99)/100, collapse = ",")),
      output = default)
  stopifnot(identical(saved, tools::md5sum(names(saved))), identical(original, tools::md5sum(files)))
}
check_discount_options()
cat("Study 1 discount options, sampler draws, frozen panels, shared flat fits and resume checks passed.\n")

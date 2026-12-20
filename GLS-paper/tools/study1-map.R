#!/usr/bin/env Rscript
# The worker's exact bytes are part of the 50 saved fit identities.
file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
paper <- dirname(dirname(normalizePath(gsub("~+~", " ", file, fixed=TRUE))))
worker <- file.path(paper, "experiments", "study1-map.R")
args <- commandArgs(TRUE)
if (!length(args) || startsWith(args[1L], "--")) {
  keys <- sub("=.*", "", sub("^--", "", args))
  opts <- list(action="plan", `results-dir`="~/bdynets-results", cores="12", replicate="1:50")
  if (any(!grepl("^--[a-z-]+=.+$", args)) || anyDuplicated(keys) || any(!keys %in% names(opts)))
    stop("Use --action=plan|check|run|report --results-dir=PATH [--cores=12] [--replicate=1:50].")
  opts[keys] <- as.list(sub("^--[^=]+=", "", args))
  if (!opts$action %in% c("plan","check","run","report") ||
      !grepl("^[1-9][0-9]*$", opts$cores) || as.numeric(opts$cores) > .Machine$integer.max ||
      !grepl("^[1-9][0-9]?(:[1-9][0-9]?)?$", opts$replicate))
    stop("Invalid map action, number of cores or replicate range.")
  if (opts$action == "check" && "replicate" %in% keys && opts$replicate != "1")
    stop("The archived replay uses replicate 1.")
  args <- c(opts$action, opts[["results-dir"]], opts$replicate, opts$cores)
}
# Keep accepting the original positional calls. Only the worker starts chains.
status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c("--vanilla", worker, args)),
                  env=paste0("R_LIBS=", shQuote(paste(.libPaths(), collapse=.Platform$path.sep))))
if (status != 0L) quit(status=status)

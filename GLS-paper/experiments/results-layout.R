# An explicit results parent selects the shared four-study layout. Historical
# split-root commands keep their original path and provenance checks.
study_names <- c("study1-graph-error", "study2-directed-grid",
                 "study3-upstream-surges", "study4-sign-reversal")
flat_results <- function() nzchar(Sys.getenv("BDYNETS_FLAT_STUDY_ROOT"))
study_entry <- function(study, args, run) {
  select <- startsWith(args, "--results-dir=")
  if (sum(select) > 1L) stop("Repeated --results-dir")
  old <- any(grepl("^--(output|data-root|gls-root|competitors-root)=", args))
  if (old && any(select)) stop("Choose a results parent or the original split roots.")
  if (old || any(startsWith(args, "--task="))) return(run(args))
  parent <- if (any(select)) sub("^--results-dir=", "", args[select]) else "~/bdynets-results"
  parent <- path.expand(parent)
  if (!grepl("^(/|[A-Za-z]:/)",parent)) stop("--results-dir must be absolute.")
  if (!any(select) && study %in% c(2L,4L) &&
      any(dir.exists(file.path(parent, paste0("study",study,c("","-gls","-competitors","-data"))))))
    return(run(args))
  root <- file.path(sub("/+$","",parent), study_names[study])
  old_root <- Sys.getenv("BDYNETS_FLAT_STUDY_ROOT", unset = NA_character_)
  on.exit(if (is.na(old_root)) Sys.unsetenv("BDYNETS_FLAT_STUDY_ROOT") else
    Sys.setenv(BDYNETS_FLAT_STUDY_ROOT = old_root))
  Sys.setenv(BDYNETS_FLAT_STUDY_ROOT = root)
  message("Study results: ", root)
  run(c(args[!select], paste0("--output=", root)))
}

study_case_root <- function(root, case) if (flat_results()) root else file.path(root, case)
study_rep_path <- function(case, scenario, replicate) {
  if (!flat_results()) return(file.path(scenario, sprintf("rep-%05d", replicate)))
  rep <- sprintf("rep-%03d", replicate)
  if (case != "01-graph-error") return(file.path(scenario, rep))
  map <- ifelse(scenario == "T50-error0", "map-error-00", sub("^T50-error25","map-error-25",scenario))
  file.path(rep, map)
}
study_input <- function(folder, case, scenario) {
  if (!flat_results()) return(file.path(folder,"panel.rds"))
  if (case == "01-graph-error") folder <- ifelse(endsWith(scenario,"-strong"), folder, dirname(folder))
  file.path(folder,"data.rds")
}
study_map_file <- function(folder, case, scenario) {
  if (flat_results() && case == "01-graph-error" && !endsWith(scenario,"-strong"))
    file.path(folder, "map.rds")
}
study_read_input <- function(path, map) {
  panel <- readRDS(path)
  if (length(map)) panel <- c(panel, readRDS(map))
  panel
}
study_save_input <- function(panel, path, map) {
  if (!length(map)) return(save_atomic(panel, path))
  fields <- c("graph","graph_error","requested_error")
  lock <- job_lock(dirname(path), timeout = Inf)
  on.exit(filelock::unlock(lock))
  shared <- panel[setdiff(names(panel), fields)]
  if (!file.exists(path)) save_atomic(shared, path)
  else if (!identical(readRDS(path), shared)) stop("Map conditions disagree on their shared counts: ", path)
  save_atomic(panel[fields], map)
}

# Existing checkpoint identities include byte-level source hashes. Only the
# exact reviewed storage-only revisions below are interchangeable in legacy mode.
layout_legacy_ids <- function(hashes, experiments) {
  if (flat_results()) return(hashes)
  versions <- read.csv(file.path(experiments,"layout-source-ids.csv"),colClasses="character")
  i <- match(unname(hashes),versions$current)
  hashes[!is.na(i)] <- versions$previous[i[!is.na(i)]]
  hashes
}

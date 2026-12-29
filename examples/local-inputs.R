require_local_inputs <- function(base, group) {
  if (any(commandArgs(TRUE) %in% c("--help", "-h"))) return(invisible(NULL))
  root <- file.path(base, "..", "..")
  inventory <- read.csv(file.path(root, "data", "local-files.csv"), stringsAsFactors = FALSE)
  required <- inventory$path[inventory$group == group]
  if (!length(required) || !all(file.exists(file.path(root, required)))) {
    command <- paste("python3 data/setup.py", group)
    if (group == "pems") command <- paste(command, "--from-dir /path/to/authorized-copy")
    stop("Missing local inputs. From the repository root, run:\n  ", command,
         "\nSee data/raw/README.md for access and setup.", call. = FALSE)
  }
}

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
expected <- jsonlite::read_json(file.path(root, "manifest_sha256.json"))
stopifnot(length(expected) > 0)
for (name in names(expected)) {
  if (digest::digest(file=file.path(root,name),algo="sha256") != expected[[name]])
    stop("Unexpected checksum for ", name)
}
message("Verified ", length(expected), " Chicago data and provenance files.")

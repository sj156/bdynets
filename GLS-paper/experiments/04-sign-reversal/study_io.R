# SHA-256 of the on-disk bytes, also available on R versions before tools::sha256sum.
study_sha256 <- function(path) {
  if ("sha256sum" %in% getNamespaceExports("tools")) return(unname(tools::sha256sum(path)))
  digest::digest(readBin(path, what = "raw", n = file.size(path)), algo = "sha256", serialize = FALSE)
}

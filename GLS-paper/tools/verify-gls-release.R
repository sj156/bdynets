#!/usr/bin/env Rscript
# Run from a clean checkout to check the standalone and linked package sources.
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))
base <- dirname(dirname(script))
four <- file.path(base,"applications","four-models")
chicago <- file.path(base,"applications","chicago-workstations")
pkg <- file.path(dirname(base),"bdynets")
version <- read.dcf(file.path(pkg,"DESCRIPTION"))[1,"Version"]
bundle <- file.path(four,"engine",paste0("bdynets-",version,".tar.gz"))
source(file.path(four,"launch.R"))
study_hash <- study_code(four) # checks the pinned archive checksum
stopifnot(nchar(study_hash)==64L,
          identical(sha(file.path(four,"diagnostics.R")),sha(file.path(chicago,"diagnostics.R"))))
tmp <- tempfile("engine-")
stopifnot(dir.create(tmp))
utils::untar(bundle,exdir=tmp,tar="internal")
# Keep the checksum-pinned engine and its checkpoint keys stable across guide edits.
# Compare every file except the text of the top-level package README.
unpacked <- file.path(tmp,"bdynets")
manifest <- function(path) sort(list.files(path,all.files=TRUE,recursive=TRUE,no..=TRUE),method="radix")
files <- manifest(pkg)
stopifnot("README.md" %in% files,identical(files,manifest(unpacked)))
files <- setdiff(files,"README.md")
hashes <- function(path) vapply(file.path(path,files),sha,"",USE.NAMES=FALSE)
changed <- files[hashes(pkg)!=hashes(unpacked)]
if(length(changed))stop("Bundled package differs in ",paste(changed,collapse=", "))

full_ids <- function() {
  b <- study_budget("full")
  stopifnot(b$chains==8L,b$forecasts==2000L)
  b$forecasts <- b$chains*b$forecasts
  study_forecast_ids(b)
}
four_ids <- full_ids()
source(file.path(chicago,"launch.R"))
stopifnot(identical(full_ids(),four_ids),identical(four_ids,seq.int(5L,159995L,10L)),
          identical(normalizePath(file.path(chicago,"bdynets")),normalizePath(pkg)),
          any(grepl(study_code(chicago),readLines(file.path(four,"score-chicago.R")),fixed=TRUE)))
cat("Verified bdynets",version,"archive, package link, common diagnostics, eight-chain draw IDs and Chicago scorer fingerprint.\n")

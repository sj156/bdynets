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
source(file.path(four,"setup.R"))
study_hash <- study_code(four) # checks the pinned archive checksum
stopifnot(nchar(study_hash)==64L,
          identical(sha(file.path(four,"diagnostics.R")),sha(file.path(chicago,"diagnostics.R"))))
tmp <- tempfile("engine-")
stopifnot(dir.create(tmp))
utils::untar(bundle,exdir=tmp,tar="internal")
stopifnot(identical(.study_tree_hash(file.path(tmp,"bdynets")),.study_tree_hash(pkg)))
source(file.path(chicago,"launch.R"))
stopifnot(identical(normalizePath(file.path(chicago,"bdynets")),normalizePath(pkg)),
          any(grepl(study_code(chicago),readLines(file.path(four,"score-chicago.R")),fixed=TRUE)))
cat("Verified bdynets",version,"archive, package link, common diagnostics and Chicago scorer fingerprint.\n")

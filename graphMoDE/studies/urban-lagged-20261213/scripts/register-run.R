# Preparation only. This command does not launch a sampler.
args <- commandArgs(TRUE);stopifnot(length(args)==3L)
study <- normalizePath(args[1]); method <- args[2];out <- args[3]
stopifnot(method %in% c("graph","mode"),
          !file.exists(out),dir.create(out,recursive=TRUE))
reg <- jsonlite::read_json(file.path(study,"config",paste0(method,".json")),simplifyVector=TRUE)
repo <- normalizePath(file.path(study,"../../.."))
files <- c(list.files(file.path(repo,"bdynets/R"),full.names=TRUE),
           list.files(file.path(repo,"bdynets/src"),full.names=TRUE),
           list.files(file.path(study,"data"),full.names=TRUE),
           list.files(file.path(study,"scripts"),full.names=TRUE),
           file.path(study,"config",paste0(method,".json")))
files <- files[!dir.exists(files)]
reg$runtime_sha256 <- setNames(lapply(files,function(f)digest::digest(file=f,algo="sha256")),substring(files,nchar(repo)+2L))
reg$publication_commit <- system2("git",c("-C",shQuote(repo),"rev-parse","HEAD"),stdout=TRUE)
reg$scientific_role <- "User-requested reproduction of a published configuration; fresh output only"
reg$registered_at_utc <- format(Sys.time(),tz="UTC",usetz=TRUE)
reg$destination <- normalizePath(out)
jsonlite::write_json(reg,file.path(out,"registration.json"),pretty=TRUE,auto_unbox=TRUE,digits=16)
cat("Registered",method,"at",normalizePath(out),"; no sampler started.\n")

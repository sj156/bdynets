# Optional adapter for completed fresh portable fits. No fitting.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
study <- normalizePath(args[1])
root <- normalizePath(args[2])
out <- args[3]
stopifnot(!file.exists(out),dir.create(out))
writeLines("{}",file.path(out,"registration.json"))
for(m in c("graph","mode")){
    dest <- file.path(out,m)
    stopifnot(dir.create(file.path(dest,"recovery"),recursive=TRUE))
    arm <- file.path(root,m)
    reg <- jsonlite::read_json(file.path(arm,"registration.json"),simplifyVector=TRUE)
    reg$dataset <- normalizePath(file.path(study,"../urban-lagged-20261213"))
    jsonlite::write_json(reg,file.path(dest,"registration.json"),digits=16,auto_unbox=TRUE)
    parts <- list()
    for(ch in 1:4){
        folder <- file.path(arm,paste0("chain-",ch))
        stopifnot(readRDS(file.path(folder,"done.rds"))$completed==4000L,
                  file.symlink(folder,file.path(dest,basename(folder))))
        for(last in seq.int(50L,4000L,50L)){
            b <- readRDS(file.path(folder,sprintf("block-%04d.rds",last)))
            parts[[length(parts)+1L]] <- data.frame(chain=ch,b$trace)
        }
    }
    write.csv(do.call(rbind,parts),file.path(dest,"recovery/traces.csv"),row.names=FALSE)
}

# Plot archived baseline draws only. A temporary cache lives outside the repository.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
study <- normalizePath(args[1])
root <- normalizePath(args[2])
out <- args[3]
source(file.path(study,"../../../bdynets/R/gmde-urban-parameter-traces.R"))
for(m in c("graph","mode")){
    cfg <- jsonlite::read_json(file.path(root,m,"registration.json"),simplifyVector=TRUE)$config
    stopifnot(cfg$first_lag==1L,cfg$rho==5,all(cfg$discount_bounds==c(.8,.999)))
}
cache <- tempfile(fileext=".rds")
saveRDS(.gmde_urban_trace_extract(root),cache,compress=FALSE)
countdlm_urban_parameter_traces(root,out,cache)
status <- system2(file.path(R.home("bin"),"Rscript"),
    c("--vanilla",shQuote(file.path(study,"scripts/plot-paper-traces.R")),shQuote(c(study,cache,out))))
stopifnot(status==0L)

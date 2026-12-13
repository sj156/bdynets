# Load the matching repository source and a locally built native library.
load_urban_core <- function(study,dll,env=.GlobalEnv) {
    repo <- normalizePath(file.path(study,"../../.."))
    invisible(loadNamespace("Rcpp"))
    symbols <- getDLLRegisteredRoutines(dyn.load(normalizePath(dll)))$.Call
    for(nm in names(symbols)) assign(nm,symbols[[nm]],env)
    files <- c("RcppExports.R","gmde-validation.R","gmde-allocation.R",
        "gmde-discount.R","gmde-dynamic.R","paper-hmc.R",
        "gmde-selector-design.R","gmde-first-count-start.R",
        "gmde_expw_conditional_hmc.R","gmde_expw_graph_hmc.R",
        "gmde-urban-sweep.R","gmde-urban-mode.R","gmde-urban-fullscore.R")
    for(f in files) sys.source(file.path(repo,"bdynets/R",f),env)
    invisible(files)
}

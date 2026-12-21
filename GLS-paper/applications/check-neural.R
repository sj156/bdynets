# Run from the repository root. Only temporary checkpoints are written.
source("GLS-paper/applications/neural.R")
source("bdynets/R/rolling-neural-models.R")
local({
  root <- tempfile()
  on.exit(unlink(root,recursive=TRUE))
  set.seed(41)
  panel <- list(Y=matrix(rpois(160,4),40,4),covariates=matrix(1,40,1),
                graph=list(A=1-diag(4)),split=list(train=1:26,validation=27:32,test=33:40))
  changed <- panel
  changed$Y[33:40,] <- 900
  stopifnot(identical(neural_inputs(panel)$batch(33),neural_inputs(changed)$batch(33)))
  fit <- function(dir) train_network(panel,"graph-wavenet",17L,file.path(root,dir),"smoke",1L)
  ref <- fit("reference")
  interrupted <- tryCatch(withCallingHandlers(fit("resume"),message=function(m) {
    if (grepl("epoch 1 validation",conditionMessage(m))) stop("interrupt test")
  }),error=function(e) conditionMessage(e))
  stopifnot(identical(interrupted,"interrupt test"),isTRUE(all.equal(ref,fit("resume"))))
})

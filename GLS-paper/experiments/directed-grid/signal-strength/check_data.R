# Exercise the full data generator for all signals before fitting any model.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
cfg <- bdynets::gls_study_control("full", seed = as.integer(args[1L]))
design <- bdynets::gls_study_design(cfg)
for (q in cfg$signal_grid) {
  message("Generating signal ", q, " with seed ", cfg$seed)
  tryCatch(bdynets::gls_simulate_grid(q, design, cfg), error = function(e) {
    if (conditionMessage(e) != "Unstable GLS simulation DGP; reduce the signal or baseline.") stop(e)
    message(conditionMessage(e))
    quit(status = 42L)
  })
}

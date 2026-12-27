# Same adapter interface as the static grid model. The dynamic chain and
# compiled recursions now come from the installed package on every worker.
grid_study_chain_kernel <- function() {
  ns <- asNamespace("bdynets")
  if (!exists(".count_newton_path", ns, inherits = FALSE))
    stop("Install bdynets from the same checkout before running the grid study.")
  ns$.gls_study_fit_chain
}

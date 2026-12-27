# Examine chain agreement for full-edge GLS and its pooled structural decision.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", script, fixed=TRUE))), "driver-options.R"))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:3)
type <- if(length(args)==3L) match.arg(args[3],c("dynamic","adaptive")) else "dynamic"
cases <- c("rho-015", "rho-020", "rho-025", "rho-030")
if (length(args) >= 2L) cases <- match.arg(args[2], cases)
cases <- s4_gls_dir(s4_case(args[1],cases),Sys.getenv("BDYNETS_REVERSAL_METHODS","methods"),type)
for (folder in cases) {
  stopifnot(file.exists(file.path(folder, "scored.rds")))
  fit <- bdynets::gls_load_draws(readRDS(file.path(folder, "fit.rds")))
  pooled <- read.csv(file.path(folder, "pairs.csv"))
  amplitude <- identical(fit$control$selection, "amplitude")
  pooled <- pooled[pooled$decision == (if (amplitude) "continuous" else "paired_1se"), ]
  pairs <- fit$pairs
  stopifnot(identical(pooled$target, pairs$target), identical(pooled$source, pairs$source))
  truth <- readRDS(file.path(if(s4_flat()) dirname(folder) else dirname(dirname(folder)), "truth.rds"))
  before <- fit$split$train < truth$change_response
  chain_ids <- sort(unique(fit$chain_id))
  stopifnot(identical(as.integer(chain_ids),seq_len(fit$control$n_chains)))
  effects <- vector("list",length(chain_ids))
  stopifnot(identical(fit$method, paste0(type,"_physical")))
  for (i in seq_along(chain_ids)) {
    chain <- chain_ids[i]
    s <- which(fit$chain_id == chain)
    center <- colMeans(fit$theta_bar[s,,drop=FALSE])
    state <- fit$beta_path[s,-1L,1L]
    loading <- fit$L[s,,1L]
    pre <- center + as.vector(crossprod(loading, rowMeans(state[,before,drop=FALSE]))) / length(s)
    post <- center + as.vector(crossprod(loading, rowMeans(state[,!before,drop=FALSE]))) / length(s)
    active <- pooled$true_pre != 0
    right <- sign(pre) == sign(pooled$true_pre) & sign(post) == sign(pooled$true_post)
    cross <- pairs$source != pairs$target
    do_decision <- function(selected, decision) {
      data.frame(method=fit$method, chain=chain, decision=decision, retained_draws=length(s),
        cross_both_signs=sum(cross & active & selected & right), cross_total=sum(cross & active),
        self_both_signs=sum(!cross & active & selected & right),
        self_total=sum(!cross & active), tau_mean=mean(fit$tau[s]),
        network_RMS_mean=mean(fit$network_rms[s]))
    }
    effects[[i]] <- rbind(do_decision(rep(TRUE,nrow(pairs)), "continuous"),
                               do_decision(pooled$selected, if (amplitude) "pooled_amplitude" else "pooled_paired_1se"))
  }
  write.csv(do.call(rbind,effects), file.path(folder, "chain-signs.csv"),row.names=FALSE)
  rm(fit)
  invisible(gc())
}

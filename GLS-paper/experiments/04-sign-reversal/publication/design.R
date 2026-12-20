# The first four streams reproduce the Wang panels. The fifth stream, reserved
# by generate.R, chooses the steady rows and generates their post-break counts.
s4p_roster <- function(parent, grid = "paired", profile = "full") {
  root <- file.path(parent, if (profile == "full") "study4-sign-reversal" else "study4-publication-smoke")
  z <- expand.grid(index=1:5, replicate=if (profile=="full") 1:50 else 1L)
  z$design <- ifelse(z$index==5L, "mixed", "common")
  z$rho <- c(.15,.20,.25,.30,.25)[z$index]
  z$required <- z$rho==.25 | grid=="full"
  z$case <- sprintf("rho-%03d", round(100*z$rho))
  z$dir <- file.path(ifelse(z$design=="mixed",file.path(root,"mixed"),root),
                     z$case, sprintf("rep-%03d",z$replicate), "adaptive-gls")
  z
}

s4p_streams <- function() {
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  set.seed(20261129L)
  streams <- vector("list",250L)
  streams[[1L]] <- .Random.seed
  for (i in 2:250) streams[[i]] <- parallel::nextRNGStream(streams[[i-1L]])
  streams
}

s4p_steady <- function(stream) {
  assign(".Random.seed", stream, envir=.GlobalEnv)
  sort(c(sample(seq(3L,29L,2L),7L),sample(seq(4L,30L,2L),7L)))
}

s4p_panel <- function(row, streams, reference) {
  j <- if (row$design=="mixed") 3L else row$index
  offset <- (row$replicate-1L)*5L
  seed <- streams[[offset+j]]
  template <- file.path(reference,row$case)
  truth <- readRDS(file.path(template,"truth.rds"))
  panel <- readRDS(file.path(template,"panel.rds"))
  stopifnot(truth$rho==row$rho,truth$change_response==151L,
            identical(truth$A_pre,-truth$A_post),all(truth$A_pre[,3:30]==0),
            all(truth$A_pre[,1:2]==row$rho*cbind(rep(c(1,-1),15L),rep(c(-1,1),15L))))
  # Same capped Poisson equation and random-number order as simu.SEPP.
  assign(".Random.seed",seed,envir=.GlobalEnv)
  y <- stats::rpois(30L,.5)
  counts <- panel$Y
  for (t in 1:450) {
    A <- if (t < 151L) truth$A_pre else truth$A_post
    last <- if (t==1L) y else counts[t-1L,]
    counts[t,] <- stats::rpois(30L,exp(.5 + A %*% pmin(last,6)))
  }
  if (row$replicate==1L) stopifnot(identical(panel$Y,counts),all(panel$pre_history==y),
                                   identical(seed,readRDS(file.path(template,"rng-stream.rds"))))
  panel$pre_history[1,] <- y
  panel$Y <- counts
  if (row$design=="mixed") {
    seed <- streams[[offset+5L]]
    steady <- s4p_steady(seed)
    truth$A_post[steady,] <- truth$A_pre[steady,]
    # Only series 1 and 2 are parents. All unchanged equations, including
    # the two source equations, can therefore retain their exact realizations.
    rates <- exp(.5 + pmin(counts[150:449,1:2],6) %*% t(truth$A_post[steady,1:2]))
    panel$Y[151:450,steady] <- stats::rpois(length(rates),rates)
  }
  list(data.rds=panel, truth.rds=truth, `rng-stream.rds`=seed)
}

s4p_inputs <- function(row, ctx, create=FALSE) {
  paths <- file.path(dirname(row$dir),c("data.rds","truth.rds","rng-stream.rds"))
  if (!create && !any(file.exists(paths)) && !file.exists(file.path(row$dir,"job.rds"))) return(FALSE)
  expected <- s4p_panel(row, ctx$streams, ctx$reference)
  for (i in seq_along(paths)) {
    p <- paths[i]
    if (!file.exists(p)) {
      if (!create || file.exists(file.path(row$dir,"job.rds"))) stop("Missing input for existing panel: ",p)
      dir.create(dirname(p),recursive=TRUE,showWarnings=FALSE)
      bdynets::bdynets_atomic_write(p,function(tmp) {
        if (row$replicate==1L && row$design=="common") {
          original <- file.path(ctx$reference,row$case,if (i==1L) "panel.rds" else basename(p))
          if (!file.copy(original,tmp,overwrite=TRUE)) stop("Cannot copy the original pilot.")
        } else saveRDS(expected[[i]],tmp,version=3)
      })
    }
    if (!identical(readRDS(p),expected[[i]])) stop("Unexpected panel contents: ",p)
  }
  TRUE
}

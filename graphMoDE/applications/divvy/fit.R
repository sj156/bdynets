source("gate.R")
panel <- readRDS("input/panel.rds")
K <- 10L
Y <- panel$Y[,1:192]
storage.mode(Y) <- "double"
train <- Y[,25:192]
m0 <- log(mean(train))-.005
const <- sum(lgamma(1+train))
stopifnot(sum(train)==58429,length(unique(rownames(train)))==100L)
init <- function(id,graph){
  set.seed(261209900+id)
  # Shared, dispersed, training-only starts, including all ten orders.
  z <- as.integer(kmeans(sqrt(train),K,iter.max=100,nstart=1)$cluster)
  d <- (.8^19+runif(K)*(.999^19-.8^19))^(1/19)
  a <- t(log((rowsum(train,z)+.35)/tabulate(z,K)))
  g <- if(graph)gate_init(panel$C,panel$D,z) else NULL
  set.seed(261211900+id)
  list(z=z,d=d,a=a,g=g)
}
step <- function(st){
  z <- st$z
  graph <- !is.null(st$g)
  if(graph){
    g <- gate_step(st$g,z)
    gate <- g$field
  } else {
    g <- NULL
    w <- rgamma(K,tabulate(z,K)+.1)
    gate <- matrix(log(w/sum(w)),nrow(Y),K,byrow=TRUE)
  }
  s <- one_sweep(Y,z,st$a,st$d,gate,m0)
  if(graph){
    g$field <- g$field[,s$perm,drop=FALSE]
    g$white <- g$white[,s$perm,drop=FALSE]
    g$ll <- .gate_loglik(g$field,s$z)
    gate_ll <- g$ll
  }else gate_ll <- sum(gate[1L,s$perm[s$z]])
  s$stats['logLik'] <- s$stats['logLik']-const
  s$stats <- c(s$stats,gateLL=gate_ll,meanD=mean(s$d[unique(s$z)]),
               if(graph)c(logKappa=g$u,logH=g$v))
  list(z=s$z,a=s$a,d=s$d,g=g,stats=s$stats)
}

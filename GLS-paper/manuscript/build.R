#!/usr/bin/env Rscript
# Render frozen tables without reading the paper, refitting, or touching live results.
args <- commandArgs(TRUE)
if (length(args)!=1L) stop("Usage: Rscript GLS-paper/manuscript/build.R NEW_OUTPUT")
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(gsub("~+~"," ",script,fixed=TRUE),mustWork=TRUE))
root <- dirname(here)
source(file.path(here,"replicates.R"))
bundle <- Sys.getenv("GLS_LINUX_INPUTS","")
# A machine may have only one study. An explicit path must never silently
# fall back to the rounded summary when it is missing or malformed.
grid_file <- Sys.getenv("GLS_GRID_SCORES","")
surge_dir <- Sys.getenv("GLS_SURGE_JOBS","")
if(nzchar(bundle)) {
  if(nzchar(grid_file) || nzchar(surge_dir)) stop("Choose bundle or individual study paths.")
  if(!identical(readLines(file.path(bundle,"specification.txt")),"adaptive-hierarchical-calendar-v3"))
    stop("Expected the hierarchical December handoff.")
  grid_file <- file.path(bundle,"study2-directed-grid/reports/gls-family/forecast_by_replicate.csv")
  surge_dir <- file.path(bundle,"study3/adaptive/03-surges")
}
if(nzchar(grid_file) && !file.exists(grid_file)) stop("Grid scores missing: ",grid_file)
if(nzchar(surge_dir) && !file.exists(file.path(surge_dir,"config.rds"))) stop("Missing surge configuration: ",surge_dir)
out <- args[1]
if(file.exists(out)) stop("Choose a new output directory")
# Stage the build so a failed validation cannot leave a partial table set.
# The frozen manuscript still needs the original PeMS tables.
archive <- Sys.getenv("GLS_PEMS_ARCHIVE", "")
frozen_input <- function(name) {
  if (!startsWith(name,"applications/pems/pilot-results/")) return(file.path(root,name))
  if (nzchar(archive)) return(file.path(archive,basename(name)))
  out <- file.path(tempdir(),basename(name))
  revision <- "295fb9b3f8cfed69630116dc74f1ea4ec8d47f08"
  args <- c("-C",dirname(root),"show",paste0(revision,":GLS-paper/",name))
  if (!file.exists(out) && system2("git",shQuote(args),stdout=out)!=0)
    stop("Fetch full Git history or set GLS_PEMS_ARCHIVE to the frozen PeMS directory.")
  out
}
manifest <- read.csv(file.path(here,"checksums.csv"))
for(i in seq_len(nrow(manifest))) {
  f <- frozen_input(manifest$file[i])
  if(!file.exists(f) || !identical(digest::digest(file=f,algo="sha256"),manifest$sha256[i]))
    stop("Missing or changed frozen input: ",f)
}
target <- out
dir.create(dirname(target),recursive=TRUE,showWarnings=FALSE)
out <- tempfile(".tables-",tmpdir=dirname(target))
dir.create(out)
out <- normalizePath(out,mustWork=TRUE)
options(stringsAsFactors=FALSE, warn=2)
invisible(Sys.setlocale("LC_NUMERIC","C"))
read <- function(file) read.csv(file.path(here,"inputs",file))
save_rows <- function(name,lines) writeLines(lines,file.path(out,paste0(name,".tex")))
csv <- function(x,name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE)
row <- function(...) paste0(paste(c(...),collapse=" & ")," \\\\")
fmt <- function(x,d=3) sprintf("%.*f",d,x)
bold <- function(x) paste0("\\textbf{",x,"}")
se <- function(x) sd(x)/sqrt(length(x))
check <- function(x,n) {
  stopifnot(nrow(x)==n,identical(sort(x$replicate),seq_len(n)))
  x[order(x$replicate),]
}
# Standard deviations are across panels. Highlight ties at printed precision.
panel_rows <- function(label,frames) {
  digits <- c(3,3,3,1,3)
  m <- t(vapply(frames,colMeans,numeric(5)))
  s <- t(vapply(frames,function(x) vapply(x,sd,numeric(1)),numeric(5)))
  stopifnot(all(is.finite(m)),all(is.finite(s)))
  loss <- t(apply(m,1,round,digits=digits))
  loss[,4] <- round(abs(loss[,4]-95),1)
  best <- sweep(loss,2,apply(loss,2,min),"==")
  best[,5] <- FALSE
  vapply(seq_along(label),function(i) {
    val <- fmt(m[i,],digits)
    val[best[i,]] <- bold(val[best[i,]])
    row(label[i],paste0(val," (",fmt(s[i,],digits),")"))
  },character(1))
}
x <- read("study1-scores.csv")
methods <- c(gls="GLS","gls-dss"="GLSS","poisson-lasso"="Poisson lasso","pooled-pnar"="Pooled PNAR",
             pnar1="PNAR(1)",pnar2="PNAR(2)","sa-pgss"="sa-PGSS",stgcn="STGCN","graph-wavenet"="Graph WaveNet")
s1 <- function(map,id,metric_id,win="all") {
  y <- x[x$scenario==map & x$method==id & x$window==win & x$metric==metric_id,]
  if(win=="all") stopifnot(all(y$cells==400))
  check(y,50L)$value
}
maps <- c("T50-error0","T50-error25")
for(j in seq_along(maps)) {
  f <- lapply(names(methods),function(id) {
    a <- sapply(c("mae","rmse","mean_neg_log_prob","coverage","mean_width"),
                function(k) s1(maps[j],id,k))
    a[,4] <- 100*a[,4]
    as.data.frame(a)
  })
  save_rows(paste0("map",j),panel_rows(methods,f))
}
diffs <- t(sapply(names(methods),function(id) {
  d <- s1(maps[2],id,"mae")-s1(maps[1],id,"mae")
  c(mean=mean(d),SE=se(d))
}))
csv(data.frame(method=methods,diffs),"map-change")
support <- expand.grid(model=c("gls","gls-dss"),window=c("pairs-removed","pairs-inserted","pairs-cross"))
support$rate <- mapply(function(id,w) mean(s1(maps[2],id,if(w=="pairs-cross") "recall" else "selection_rate",w)),
                       support$model,support$window)
csv(support,"support")
z <- read("signal.csv")
for(j in 1:3) {
  signals <- c(0,.1,.15)
  f <- lapply(c("GLS","GLSS"),function(id) {
    a <- check(z[z$signal==signals[j] & z$Model==id,],10L)
    data.frame(a$mae,a$rmse,a$mean_neg_log_prob,100*a$coverage,a$mean_width)
  })
  save_rows(paste0("signal",j),panel_rows(c("GLS","GLSS"),f))
}
g <- read("study2-scores.csv")
r <- read("study2-recovery.csv")
cases <- as.vector(outer(c("mixed_dynamic","mixed_static","physical_dynamic","physical_static"),c("","_q015"),paste0))
grid <- do.call(rbind,lapply(cases,function(id) {
  models <- c("static_physical","dynamic_constant","dynamic_physical")
  mae <- sapply(models,function(m) check(g[g$method==m & g$case_id==id & g$summary=="continuous",],10L)$count_MAE)
  f1 <- sapply(models,function(m) mean(check(r[r$method==m & r$case_id==id & r$summary=="paired_1se" & r$group=="all",],10L)$F1))
  delta <- mae[,3]-mae[,1]
  data.frame(case=id,model=models,F1=f1,MAE=colMeans(mae),delta=mean(delta),SE=se(delta))
}))
csv(grid,"grid")
stopifnot(all(grid$F1[grid$model=="dynamic_physical"]>grid$F1[grid$model=="dynamic_constant"]))
# Study 4: published aggregates only. Never infer replicate draws from these.
panels <- read("study4/panels.csv")
rho <- sprintf("rho-%03d",seq(15,30,5))
stopifnot(all(panels$matches_original_panel[panels$replicate==1]),all(is.na(panels$matches_original_panel[panels$replicate>1])),!anyDuplicated(panels$panel_sha256),nrow(panels)==200)
for(id in rho) invisible(check(panels[panels$case==id,],50L))
st <- read("study4/structure.csv")
for(k in c("signed","excluded")) {
  a <- lapply(c("GLS","GLSS"),function(m) {
    v <- st[st$metric==k & st$method==m,]
    stopifnot(nrow(v)==5,setequal(v$case,c(rho,"Overall")))
    v[match(c(rho,"Overall"),v$case),]
  })
  save_rows(k,sapply(1:2,function(i) {
    v <- a[[i]]
    lab <- fmt(v$mean,1)
    win <- v$mean>=a[[3-i]]$mean
    lab[win] <- bold(lab[win])
    row(v$method[1],paste0(lab," (",fmt(v$sd,1),")"))
  }))
}
# Only the frozen December table needs the retired Chicago shared-slope row.
archived_chicago_row <- function() {
  archive <- Sys.getenv("GLS_CHICAGO_ARCHIVE", "")
  if (nzchar(archive)) {
    path <- file.path(archive, "annual.csv")
  } else {
    path <- tempfile("chicago-annual-", fileext = ".csv")
    rev <- "5f2d2a7db3b1c58fb11d8394eb72056ed33d069f"
    args <- c("-C", dirname(root), "show", paste0(rev, ":GLS-paper/manuscript/inputs/annual.csv"))
    if (system2("git", shQuote(args), stdout = path) != 0L)
      stop("Fetch the Git history or set GLS_CHICAGO_ARCHIVE to the archived inputs directory.")
  }
  expected <- "2cc6ec541ed8c8c147bd6813cac2caa52b7b67454880aa895c51a1de1371368f"
  if (!file.exists(path) || !identical(digest::digest(file = path, algo = "sha256"), expected))
    stop("Missing or changed archived Chicago input: ", path)
  row <- subset(read.csv(path), year == 2015 & model == "adaptive_gls")
  stopifnot(nrow(row) == 1L)
  row
}
chi <- rbind(subset(read("annual.csv"),year==2015), archived_chicago_row())
ids <- c("gls","PNAR2-pooled","PNAR2-pooled-history","adaptive_gls")
stopifnot(!anyDuplicated(chi$model),all(ids %in% chi$model),all(chi$cells==6624))
chi <- chi[match(ids,chi$model),]
save_rows("chicago",sapply(1:4,function(i) {
  v <- chi[i,]
  row(c("Vanilla GLS","Pooled PNAR(2)","Pooled PNAR(2) with trailing mean","Adaptive GLS (shared slopes)")[i],
      fmt(v$MAE),fmt(v$RMSE),fmt(v$NLPD),fmt(100*v$coverage95,1),fmt(v$interval_width95,2))
}))
# Reconstruct pooled RMSE from summed squared errors, not an average of RMSEs.
pilot <- function(file) read.csv(frozen_input(file.path("applications/pems/pilot-results",file)))
p <- pilot("comparison95.csv")
p <- p[order(p$Method,decreasing=TRUE),]
stopifnot(identical(p$Method,c("Vanilla GLS","Adaptive GLS (5wd)")),all(p$Cells==3455))
for(file in c("by_date.csv","by_station.csv")) {
  a <- pilot(file)
  stopifnot(length(unique(a$group))==if(file=="by_date.csv") 3 else 12,all(table(a$group,a$Method)==1))
  for(i in 1:2) {
    u <- a[a$Method==p$Method[i],]
    stopifnot(sum(u$Cells)==3455)
    for(key in names(p)[3:7]) {
      power <- if(key=="RMSE") 2 else 1
      pooled <- weighted.mean(u[[key]]^power,u$Cells)^(1/power)
      stopifnot(abs(pooled-p[[key]][i])<1e-8)
    }
  }
  for(id in unique(a$group)) {
    v <- a[a$group==id,]
    stopifnot(all(v[v$Method==p$Method[1],c("RMSE","MAE")]>v[v$Method==p$Method[2],c("RMSE","MAE")]))
  }
}
save_rows("pems",sapply(1:2,function(i) row(c("Vanilla GLS","Adaptive GLS")[i],fmt(p$MAE[i],2),
    fmt(p$RMSE[i],2),fmt(p$NLPD[i]),fmt(p$Coverage95_pct[i],2),fmt(p$Width95[i],2))))
csv(subset(pilot("diagnostics.csv"),parameter=="network_rms"),"pems-mixing")
# The pinned report is a rounded export. The optional Linux input directory independently
# recomputes it when the Linux job directory is available.
lines <- readLines(file.path(root,"reports/adaptive-gls-results.md"))
records <- function(pat,n) {
  lines <- grep(pat,lines,value=TRUE)
  stopifnot(length(lines)==n)
  a <- do.call(rbind,lapply(strsplit(lines,"|",fixed=TRUE),function(x) trimws(x[-1])))
  gsub("%","",a,fixed=TRUE)
}
a <- records("^\\| (Paired|Signal) ",8)
key <- paste(a[,1],a[,2],a[,3])
stopifnot(!anyDuplicated(key))
reference <- read("study2-saved.csv")
raw_grid <- if(nzchar(grid_file)) read.csv(grid_file) else reference
for(model_id in if(nzchar(grid_file)) c("vanilla","adaptive") else "vanilla") {
  v <- grid_means(raw_grid,reference,model_id)
  ii <- match(rownames(v),key)
  stopifnot(length(ii)==4,all(v==a[ii,4:8]))
  a[ii,4:8] <- v
}
save_rows("adaptive-grid",sapply(1:8,function(i) {
  design <- if(i<=4) "Paired" else "Signal"
  decision <- if(i%%4 %in% 1:2) "Continuous" else "DSS (1 SE)"
  model <- if(i%%2) "adaptive" else "vanilla"
  values <- function(model) a[match(paste(design,decision,model),key),4:8]
  v <- values(model)
  losses <- function(x) c(as.numeric(x[1:3]),abs(as.numeric(x[4])-95),Inf)
  win <- losses(v)<losses(values(if(model=="adaptive") "vanilla" else "adaptive"))
  v[win] <- bold(v[win])
  row(if(i==1) design else if(i%%2) paste("\\midrule",design) else "", if(i%%2) decision else "",
      if(i%%2) "Adaptive" else "Vanilla",v)
}))
surge <- records("^\\| gls",6)
ids <- c("gls","gls-dss","gls-tolerance","gls-own","gls-own-dss","gls-own-tolerance")
stopifnot(setequal(ids,surge[,1]))
surge <- surge[match(ids,surge[,1]),]
if(nzchar(surge_dir)) {
  recomputed <- surge_means(read_jobs(surge_dir,read("surge-panels.csv")))
  stopifnot(identical(rownames(recomputed$pooled),ids),all(recomputed$pooled==surge[,2:7]))
  surge[,2:7] <- recomputed$pooled
}
save_rows("surge",sapply(1:6,function(i) {
  v <- surge[i,2:7]
  v[4] <- sub("^-","$-$",v[4])
  for(j in 1:5) {
    w <- as.numeric(surge[,j+1])
    if(j==4) w <- -w
    if(j==5) w <- abs(w-95)
    if(w[i]==min(w)) v[j] <- bold(v[j])
  }
  row(c("Network","Network DSS","Network tolerance","Own history","Own DSS","Own tolerance")[i],v)
}))
contrasts <- records("^\\| local-",3)
stopifnot(identical(contrasts[,1],c("local-off-transmit-off","local-off-transmit-on","local-on-transmit-off")),
          all(contrasts[,2]=="50"))
if(nzchar(surge_dir)) {
  stopifnot(identical(rownames(recomputed$pairs),contrasts[,1]),all(recomputed$pairs==contrasts[,2:4]))
  contrasts[,2:4] <- recomputed$pairs
}
save_rows("surge-pairs",sapply(1:3,function(i) {
  v <- contrasts[i,]
  on <- function(token) if(grepl(token,v[1])) "On" else "Off"
  row(on("local-on"),on("transmit-on"),v[2],paste0("$",v[3],"$"),v[4],
      bold(if(as.numeric(v[3])<0) "Network" else "Own history"))
}))
# Study 4. Bold loss minima for GLS/GLSS only where they beat all
# reported benchmark rows. Coverage highlighting stays with benchmark rows.
scores <- read("study4/forecasts.csv")
for(i in seq_along(rho)) {
  v <- scores[scores$case==rho[i],]
  stopifnot(identical(v$method,c("GLS","GLSS")))
  save_rows(paste0("reversal",i),sapply(1:2,function(j) {
    digits <- c(3,3,3,1,3)
    means <- as.numeric(v[j,seq(3,11,2)])
    label <- fmt(means,digits)
    win <- c(means[1:3]<=as.numeric(v[3-j,c(3,5,7)]),FALSE,FALSE)
    label[win] <- bold(label[win])
    row(v$method[j],paste0(label," (",fmt(as.numeric(v[j,seq(4,12,2)]),digits),")"))
  }))
}
stopifnot(!anyNA(a),!anyNA(surge),!anyNA(contrasts))
# Supplementary comparisons with the same matched panels.
best_low <- function(x) {
  j <- as.numeric(x)==min(as.numeric(x))
  x[j] <- bold(x[j])
  x
}
calendar <- read("calendar.csv")
cal <- function(ids) {
  loss <- t(sapply(c("Vanilla","hierarchical"),function(m) unlist(lapply(ids,function(id) {
    u <- calendar[calendar$id==id & calendar$model==m,c("mae","rmse","nlp")]
    stopifnot(nrow(u)==1)
    as.numeric(u)
  }))))
  v <- apply(loss,2,function(z) best_low(fmt(z)))
  c(row("Vanilla",v[1,]),row("Adaptive",v[2,]))
}
save_rows("calendar-grid",cal(c("grid0.00","grid0.15")))
full <- read("divvy-full.csv")
overall <- subset(full,block==0)
stopifnot(nrow(overall)==18L,all(overall$cells==4032L),
          !anyDuplicated(overall[c("horizon","model")]))
csv(overall,"divvy-full")
# Keep both horizons on the same workstation draw budget.
save_rows("divvy-full",vapply(c("GLSS","Adaptive GLS/GLSS"),function(method) {
  v <- overall[overall$model==method,]
  stopifnot(nrow(v)==2L,setequal(v$horizon,c("one-step","24h")))
  v <- v[match(c("one-step","24h"),v$horizon),c("count_MAE","count_RMSE","mean_neg_log_prob")]
  row(method,fmt(as.vector(t(v))))
},character(1)))
source(file.path(here,"divvy.R"))
first <- subset(read("surge-pilot.csv"),window=="first" & metric=="mae")
stopifnot(nrow(first)==16,all(first$cells==40))
for(k in c("continuous","dss")) {
  body <- sapply(sort(unique(first$scenario)),function(id) {
    v <- first[first$rule==k & first$scenario==id,]
    stopifnot(nrow(v)==2,setequal(v$method,c("gls-own","gls")))
    means <- as.vector(t(as.matrix(v[match(c("gls-own","gls"),v$method),7:8])))
    row(if(grepl("local-on",id)) "On" else "Off",if(grepl("transmit-on",id)) "On" else "Off",
        best_low(fmt(means,2)))
  })
  save_rows(paste0("first-",k),body)
}
for(j in 1:2) {
  metrics <- t(sapply(names(methods)[1:3],function(id) {
    get <- function(metric) s1(maps[j],id,metric,"pairs-cross")
    n <- get("selected")
    recall <- get("recall")
    precision <- get("precision")
    stopifnot(all(is.na(precision)==(n==0)))
    c(100*mean(precision,na.rm=TRUE),100*mean(recall),mean(40*recall/(20+n)),mean(n))
  }))
  labels <- c("GLS amplitude screen","GLSS","Poisson lasso")
  ranked <- sapply(1:3,function(i) {
    v <- fmt(metrics[,i],c(1,1,3)[i])
    win <- as.numeric(v)==max(as.numeric(v))
    v[win] <- bold(v[win])
    v
  })
  save_rows(paste0("support",j),sapply(1:3,function(i) row(labels[i],ranked[i,],fmt(metrics[i,4],1))))
}
clean <- function(v) sub("^-0\\.000$","0.000",fmt(v))
save_rows("change",sapply(seq_along(methods),function(i) row(methods[i],clean(diffs[i,]))))
abl <- unlist(lapply(1:4,function(i) {
  label <- c("Mixed, dynamic","Mixed, static","Physical, dynamic","Physical, static")[i]
  c(if(i>1) "\\addlinespace[3pt]",sapply(c(i,i+4),function(j) {
    v <- grid[grid$case==cases[j],]
    row(if(j==i) label else "",if(j==i) "0.10" else "0.15",best_low(fmt(v$MAE)),
        paste0(clean(v$delta[1])," (",fmt(v$SE[1]),")"))
  }))
}))
save_rows("ablation",abl)

sources <- data.frame(study=c("Adaptive grid","Adaptive surges"),
  evidence=c(if(nzchar(grid_file)) "Replicate scores" else "Archived summary",
             if(nzchar(surge_dir)) "Matched job records" else "Archived summary"))
csv(sources,"adaptive-evidence")
print(sources,row.names=FALSE)
stopifnot(!file.exists(target),file.rename(out,target))
message("Built ",length(list.files(target,"[.]tex$"))," TeX fragments in ",target)

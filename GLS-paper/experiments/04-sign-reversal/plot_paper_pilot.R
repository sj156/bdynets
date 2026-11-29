# Rscript plot_paper_pilot.R results/pilot/rep-001 /path/to/paper/figure/GLS-sign-reversal-pilot.pdf
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
rep_dir <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
rho <- c(.15, .20, .25, .30)
methods <- c("continuous", "paired_1se")
fit_dirs <- file.path(rep_dir, sprintf("rho-%03d", as.integer(round(100*rho))),
                      "methods", "gls-dynamic")

effects <- paths <- vector("list", length(rho))
for (i in seq_along(rho)) {
  pairs <- read.csv(file.path(fit_dirs[i], "pairs.csv"))
  paths[[i]] <- path <- read.csv(file.path(fit_dirs[i], "validation-path.csv"))
  cross <- pairs$target != pairs$source
  active <- cross & abs(pairs$true_pre) > 0
  effects[[i]] <- lapply(methods, function(m) {
    x <- pairs[active & pairs$decision == m, ]
    stopifnot(nrow(x) == 58L, !anyDuplicated(x[c("source","target")]),
              all(abs(x$true_pre) == rho[i]), all(x$true_post == -x$true_pre))
    cbind(before = x$estimated_pre, after = x$estimated_post) * sign(x$true_pre)
  })
  # Check the published decision from independent columns before drawing it.
  best <- order(path$validation_deviance, path$n_selected, path$candidate)[1L]
  passed <- path$validation_deviance - path$validation_deviance[best] <= path$paired_se
  chosen <- which(path$one_se_choice)
  stopifnot(length(chosen) == 1L, all(is.finite(path$validation_deviance)),
            range(path$n_selected)[1] == 0L, max(path$n_selected) == 900L,
            path$n_selected[chosen] == min(path$n_selected[passed]),
            path$n_selected[chosen] == sum(pairs$selected[pairs$decision == "paired_1se"]))
  paths[[i]]$passed <- passed
  paths[[i]]$best <- seq_len(nrow(path)) == best
}

ink <- "#222A30"
muted <- "#526066"
grid <- "#DCE1E3"
blue <- "#265775"
orange <- "#AD4D1F"
method_col <- c(blue, orange)
method_fill <- c("#E3EDF4", "#F3D2BA")
cairo_pdf(out, width = 6.7, height = 5.75, pointsize = 9, family = "sans")
layout(matrix(1:2), heights = c(1.35, 1))
par(mar = c(2.8, 4, 3.1, .5), mgp = c(2.5, .4, 0), tcl = -.24,
    fg = ink, col.axis = ink, col.lab = ink, xaxs = "i", yaxs = "i")
centres <- c(1.25, 3.75, 6.25, 8.75)
plot.new()
plot.window(xlim = c(.1, 9.9), ylim = c(-.87,.68))
abline(h = c(-.8,-.4,.4), col = grid, lwd = .55)
abline(h = 0, col = "#8C969C", lwd = .7)
abline(v = c(2.5,5,7.5), col = grid, lwd = .55)
axis(2, at = c(-.8,-.4,0,.4), las = 1, cex.axis = .87, lwd = .55)
mtext("Sign-aligned log-mean effect", 2, line = 2.55)
mtext("A   Effects on the 58 true cross-series edges", 3, adj = 0, line = 2.0,
      cex = 1.06, font = 2)
legend("topleft", inset = c(0,-.12), xpd = NA, x.intersp = .65, xjust = 0,
       bty = "n", horiz = TRUE, cex = .88, seg.len = 1.8, y.intersp = .82,
       legend = c("Full GLS","GLSS","True effect"), pch = c(22,22,NA),
       col = c(method_col,ink), pt.bg = c(method_fill,NA),
       pt.cex = 1.25, lty = c(NA,NA,2), lwd = 1.15)

for (i in seq_along(rho)) {
  for (j in 1:2) {
    centre <- centres[i] + c(-.47,.47)[j]
    for (k in 1:2) {
      vals <- effects[[i]][[k]][,j]
      q <- unname(quantile(vals, c(0,.25,.5,.75,1)))
      x <- centre + c(-.16,.16)[k]
      segments(x,q[1],x,q[5],col=method_col[k],lwd=.76)
      segments(x-.055,q[c(1,5)],x+.055,q[c(1,5)],col=method_col[k],lwd=.76)
      rect(x-.125,q[2],x+.125,q[4],col=method_fill[k],border=method_col[k],lwd=.95)
      segments(x-.125,q[3],x+.125,q[3],col=method_col[k],lwd=1.4)
    }
    truth <- c(1,-1)[j]*rho[i]
    segments(centre-.41,truth,centre+.41,truth,lty=2,lwd=.95,col=ink)
    axis(1,at=centre,labels=c("Pre","Post")[j],lwd=0,lwd.ticks=0,cex.axis=.87)
  }
  mtext(sprintf("Strength %.2f",rho[i]),side=1,line=1.5,at=centres[i],cex=.89)
}

par(mar = c(2.9,4,3.0,.5))
plot.new()
plot.window(xlim=c(-12,914),ylim=c(.52,4.65))
mtext("B   Candidate graphs on the validation window", 3, adj=0, line=2.05,
      cex=1.06,font=2)
axis(1,at=c(0,150,300,450,600,750,900), cex.axis=.88, lwd=.55)
mtext("Retained directed pairs, including self-lags", 1, line=1.75)
axis(2,at=4:1,labels=format(rho,nsmall=2),las=1,lwd=0,lwd.ticks=0,cex.axis=.9)
mtext("Signal strength", 2, line=2.6)
abline(v=c(0,150,300,450,600,750,900),col=grid,lwd=.5)
legend("topleft", inset=c(0,-.24), xpd=NA, bty="n", horiz=TRUE,
       legend=c("Outside 1 SE","Within 1 SE","GLSS","Lowest deviance"),
       pch=c(124,124,23,21), pt.bg=c(NA,NA,orange,"white"),
       col=c("#9BA4A8",blue,orange,ink), pt.cex=c(1.3,1.5,1.2,1.2),
       pt.lwd=c(1.05,1.6,1.2,1.15), cex=.88, x.intersp=.65)
for (i in seq_along(rho)) {
  y <- 5-i
  path <- paths[[i]]
  abline(h=y, col=grid, lwd=.55)
  for (ok in c(FALSE, TRUE)) {
    x <- path$n_selected[path$passed==ok]
    segments(x,y-.12,x,y+.12, col=if(ok) blue else "#9BA4A8",
             lwd=if(ok) 1.05 else .75)
  }
  points(path$n_selected[path$best],y,pch=21,col=ink,bg="white",lwd=1.05,cex=1.03)
  x <- path$n_selected[path$one_se_choice]
  points(x,y,pch=23,col=orange,bg=orange,cex=1.1)
  text(x,y+.30,x,col=orange,cex=.77)
}
invisible(dev.off())

# Rscript plot_forecast_benchmarks.R paper-evaluation/by-time.csv /path/to/figure.pdf
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
library(grid)
scores <- read.csv(args[1])
strengths <- c(.15, .20, .25, .30)
metrics <- c("MAE" = "Mean absolute error", "deviance" = "Poisson deviance")
methods <- c("GLSS" = "GLSS", "graph-wavenet" = "Graph WaveNet",
             "pnar-1" = "PNAR(1)", "pnar-2" = "PNAR(2)",
             "poisson-lasso" = "Poisson lasso", "sa-pgss" = "sa-PGSS")
stopifnot(length(unique(scores$replicate)) == 1L, all(is.finite(scores$replicate)),
          identical(sort(unique(scores$rho)), strengths),
          setequal(scores$method, c("GLS", names(methods))),
          setequal(scores$time, 376:450), !anyDuplicated(scores[c("rho","time","method")]))
reference <- scores[scores$method == "GLS", c("rho","time",names(metrics))]
stopifnot(nrow(reference) == length(strengths)*75L)
paired <- merge(scores[scores$method != "GLS", ], reference, by = c("rho","time"),
                suffixes = c("","_full"))
stopifnot(nrow(paired) == length(strengths)*length(methods)*75L)

summarize_ratios <- function(rho, metric) {
  t(vapply(names(methods), function(method) {
    x <- paired[paired$rho == rho & paired$method == method, ]
    ratio <- x[[metric]] / x[[paste0(metric,"_full")]]
    stopifnot(length(ratio) == 75L, all(is.finite(ratio)), all(ratio > 0))
    quantile(ratio, c(.25,.50,.75), names = FALSE)
  }, numeric(3)))
}

ink <- "#1D2A33"
muted <- "#455864"
accent <- "#A3431A"
teal <- "#216270"
row_color <- c(accent, rep(teal, length(methods)-1L))
label <- function(text, x, y, size, color = ink, face = "plain", just = "centre") {
  grid.text(text, x=x, y=y, just=just,
            gp=gpar(fontsize=size, col=color, fontface=face))
}
rule <- function(x0,y0,x1,y1,color,width,style=1) {
  grid.segments(x0,y0,x1,y1,gp=gpar(col=color,lwd=width,lty=style,lineend="butt"))
}

draw_panel <- function(q, left, right, y, axis_y) {
  # The scale encloses every displayed quartile in this panel and the reference.
  limits <- extendrange(range(log(c(q,1))), f=.045)
  project <- function(value) left+(right-left)*(log(value)-limits[1])/diff(limits)
  ticks <- sort(unique(c(1, axisTicks(limits/log(10), log=TRUE, nint=4))))
  if (exp(limits[1]) < .78) ticks <- sort(unique(c(.75,ticks)))
  ticks <- ticks[log(ticks) >= limits[1] & log(ticks) <= limits[2]]
  if (all(ticks >= 1)) {
    left_ticks <- c(.8,.9,.95,.98)
    left_ticks <- left_ticks[log(left_ticks) > limits[1] &
                             -log(left_ticks) > .085 * diff(limits)]
    if (length(left_ticks)) ticks <- c(min(left_ticks), ticks)
  }
  axis_x <- project(ticks)
  top <- max(y) + .011
  rule(axis_x, axis_y, axis_x, top, "#E0E5E8", .45)
  rule(project(1), axis_y, project(1), top, "#53656D", .90, "dashed")
  rule(left,axis_y,right,axis_y,"#A7B1B5",.55)
  rule(axis_x,axis_y,axis_x,axis_y-.005, "#849197",.55)
  for (j in seq_along(ticks)) {
    is_ref <- ticks[j] == 1
    label(as.character(signif(ticks[j],4)),axis_x[j],axis_y-.018,7.15,
          color=if(is_ref) ink else muted, face=if(is_ref) "bold" else "plain")
  }
  xlo <- project(q[,1]); xmid <- project(q[,2]); xhi <- project(q[,3])
  rule(xlo,y,xhi,y,row_color,1.9)
  rule(xlo,y-.0038,xlo,y+.0038,row_color,.65)
  rule(xhi,y-.0038,xhi,y+.0038,row_color,.65)
  grid.points(x=unit(xmid,"npc"), y=unit(y,"npc"),
              pch=c(23,rep(21,length(y)-1L)), size=unit(2.15,"mm"),
              gp=gpar(col="white",fill=row_color,lwd=.55))
}

cairo_pdf(args[2], width=6.75, height=6.0, family="sans", pointsize=9)
grid.newpage()
left <- c(.218,.625)
right <- c(.581,.988)
for (j in seq_along(metrics)) {
  label(unname(metrics[j]), (left[j]+right[j])/2, .970, 11, face="bold")
}
label("Forecast method",.012,.970,9,face="bold",just="left")
for (i in seq_along(strengths)) {
  top <- .912 - (i-1L)*.218
  y <- top-.029-(seq_along(methods)-1L)*.0223
  rule(.012,top+.025,.988,top+.025,"#CDD6D9",.70)
  label(bquote(rho == .(sprintf("%.2f",strengths[i]))),.011,top+.002,9.25,just="left")
  for (k in seq_along(methods)) {
    label(unname(methods[k]),.012,y[k],8.3,color=if(k==1L) accent else ink,
          face=if(k==1L) "bold" else "plain",just="left")
  }
  for (j in seq_along(metrics)) {
    draw_panel(summarize_ratios(strengths[i], names(metrics)[j]),
               left[j], right[j], y, min(y)-.015)
  }
}
label("Error ratio to full GLS at the same forecast origin",.59,.024,9.25)
invisible(dev.off())

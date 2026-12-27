# Rscript summarize_replicates.R ROOT FIRST LAST OUT
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(dirname(normalizePath(gsub("~+~", " ", script, fixed=TRUE))), "driver-options.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L || any(!grepl("^[0-9]{1,3}$", args[2:3])))
  stop("Usage: Rscript summarize_replicates.R ROOT FIRST LAST OUT")
root <- normalizePath(args[1], mustWork = TRUE)
first <- as.integer(args[2])
last <- as.integer(args[3])
if (first < 1L || first > last || last > 100L) stop("Expected 1 <= FIRST <= LAST <= 100")
ids <- seq.int(first, last)
single_dir <- file.exists(file.path(root, "panels.csv"))
if (single_dir && length(ids) != 1L) stop("For a range, supply the parent of the rep-NNN directories")

strengths <- c(.15, .20, .25, .30)
methods <- c(GLS="Full GLS", GLSS="GLSS", "poisson-lasso"="Poisson lasso",
             "graph-wavenet"="Graph WaveNet", "pnar-1"="PNAR(1)",
             "pnar-2"="PNAR(2)", "sa-pgss"="sa-PGSS")
if (bdynets:::.gls_launcher_selection()=="amplitude") methods <- methods[names(methods)!="GLSS"]
metrics <- c(deviance="Poisson deviance", MAE="Count MAE")
sha256 <- function(path) {
  if ("sha256sum" %in% getNamespaceExports("tools")) return(unname(tools::sha256sum(path)))
  digest::digest(file=path, algo="sha256")
}

read_replicate <- function(id) {
  dir <- if (single_dir) root else s4_rep(root,id)
  manifest <- read.csv(file.path(dir,"panels.csv"))
  scores <- read.csv(file.path(dir,"paper-evaluation","forecasts.csv"))
  times <- read.csv(file.path(dir,"paper-evaluation","by-time.csv"))
  require_condition <- function(ok, reason) {
    if (!isTRUE(ok)) stop(sprintf("rep-%03d: %s", id, reason), call.=FALSE)
  }
  keys <- c("replicate","rho","method","panel_sha256",names(metrics))
  require_condition(all(c("replicate","rho","case","master_seed","stream_number","panel_sha256") %in% names(manifest)) &&
    all(c(keys,"test_cells") %in% names(scores)) && all(c(keys,"time") %in% names(times)),
    "missing panel or scoring columns; regenerate with the study's data generator and score_paper_forecasts.R")
  manifest <- manifest[manifest$rho %in% strengths,,drop=FALSE]
  manifest <- manifest[order(manifest$rho),,drop=FALSE]
  require_condition(nrow(manifest)==4L && all(manifest$replicate==id) &&
    identical(manifest$rho,strengths) &&
    identical(manifest$case,sprintf("rho-%03d",round(100*strengths))) &&
    all(is.finite(manifest$master_seed)) && all(is.finite(manifest$stream_number)),
    "invalid four-panel manifest")
  compare <- function(x) all(x$replicate==id) && all(x$rho %in% strengths) &&
    all(x$method %in% names(methods)) &&
    all(vapply(x[names(metrics)],function(v) is.numeric(v) && all(is.finite(v) & v>=0),logical(1)))
  require_condition(compare(scores) && nrow(scores)==4L*length(methods) &&
    !anyDuplicated(scores[c("rho","method")]) && all(scores$test_cells==2250L),
    "expected finite scores for each method per strength, each from 2,250 held-out counts")
  require_condition(compare(times) && nrow(times)==300L*length(methods) &&
    all(times$time %in% 376:450) && !anyDuplicated(times[c("rho","method","time")]),
    "expected all methods on the same 75 test times for every strength")
  hashes <- vapply(manifest$case, function(case) sha256(file.path(s4_case(dir,case),s4_data_name())), character(1))
  require_condition(all(hashes==manifest$panel_sha256), "frozen panel checksum mismatch")
  for (data in list(scores, times)) {
    require_condition("panel_sha256" %in% names(data) &&
      all(data$panel_sha256==hashes[match(data$rho,strengths)]),
      "score file does not match the frozen panel; rerun score_paper_forecasts.R")
  }
  calculated <- aggregate(times[names(metrics)],times[c("rho","method")],mean)
  paired <- merge(scores,calculated,by=c("rho","method"),suffixes=c("",".check"))
  for (metric in names(metrics)) {
    require_condition(isTRUE(all.equal(paired[[metric]],paired[[paste0(metric,".check")]],
                                       tolerance=1e-9)), "panel and test-time scores disagree")
  }
  scores <- scores[order(scores$rho,match(scores$method,names(methods))),]
  list(scores=scores, manifests=manifest)
}
records <- lapply(ids, read_replicate)
panels <- do.call(rbind,lapply(records,"[[","manifests"))
if (anyDuplicated(panels$panel_sha256) || anyDuplicated(panels[c("master_seed","stream_number")]))
  stop("Replicates must have distinct frozen panels and generator RNG streams")
scores <- do.call(rbind,lapply(records,"[[","scores"))

# Each observation here is one panel's mean over the 75 x 30 test counts.
groups <- expand.grid(metric=names(metrics),method=names(methods),rho=strengths,
                      stringsAsFactors=FALSE)
group_values <- function(metric,method,rho) scores[[metric]][scores$rho==rho & scores$method==method]
distribution <- do.call(rbind,lapply(seq_len(nrow(groups)),function(i) {
  g <- groups[i,]
  x <- group_values(g$metric,g$method,g$rho)
  # Match the hinges and median drawn by R's boxplot(), including even sample sizes.
  qs <- grDevices::boxplot.stats(x)$stats[2:4]
  spread <- sd(x)
  data.frame(g,n=length(x),mean=mean(x),sd=spread,MCSE=spread/sqrt(length(x)),
             Q1=qs[1],median=qs[2],Q3=qs[3])
}))

out <- args[4]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if (!dir.exists(out)) stop("Could not create output directory: ",out)

write_plot <- function(path) {
  # Work in PDF points at the manuscript's full text width.
  fig_width <- 431
  fig_height <- 394
  grDevices::cairo_pdf(path, width=fig_width/72, height=fig_height/72, family="sans")
  on.exit(grDevices::dev.off())
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(xscale=c(0, fig_width), yscale=c(fig_height, 0)))

  ink <- "#24272A"
  secondary <- "#495055"
  guide <- "#DEE1E3"
  box_lwd <- .8
  strokes <- c("#30556B", "#984927", rep("#525A60", length(methods)-2L))
  fills <- c("#B7C9D3", "#E2B99F", rep("#D3D8DB", length(methods)-2L))
  label <- function(x, y, text, size, just="centre", face="plain", color=ink) {
    grid::grid.text(text, x=x, y=y, default.units="native", just=c(just,"centre"),
                    gp=grid::gpar(fontfamily="sans", fontsize=size, fontface=face, col=color))
  }
  line <- function(x0, y0, x1, y1, color, weight) {
    grid::grid.segments(x0, y0, x1, y1, default.units="native",
                        gp=grid::gpar(col=color, lwd=weight, lineend="butt"))
  }

  left <- c(105, 278)
  right <- c(253, 426)
  label(15, 8.5, "\u03c1", 10, face="bold")
  label(34, 8.5, "Method", 10, "left", "bold")
  label((left+right)/2, 8.5, unname(metrics), 10, face="bold")
  line(2, 17, fig_width-2, 17, secondary, .7)

  for (i in seq_along(strengths)) {
    first_y <- 28 + (i-1)*93
    y <- first_y + c(0, 10, 22, 32, 42, 52, 62)
    axis_y <- first_y + 69
    label(15, y[1], sprintf("%.2f", strengths[i]), 9, face="bold")
    label(34, y, unname(methods), 7.5, "left")
    if (i < length(strengths)) line(2, first_y+85, fig_width-2, first_y+85, guide, .65)

    for (j in seq_along(metrics)) {
      metric <- names(metrics)[j]
      values <- scores[[metric]][scores$rho==strengths[i]]
      limits <- grDevices::extendrange(values, f=.04)
      if (diff(limits)==0) limits <- limits + c(-1,1)*max(abs(limits[1])*.05,.01)
      map_x <- function(v) left[j] + (v-limits[1])/diff(limits)*(right[j]-left[j])
      major <- pretty(limits, n=4)
      low <- max(major[major<=limits[1]])
      if (limits[1]-low < .04*diff(limits)) limits[1] <- low
      ticks <- major[major>=limits[1] & major<=limits[2]]
      # Keep a readable tick near the low-error methods in a wide panel.
      fine <- pretty(limits, n=12)
      anchor <- min(fine[fine>=limits[1]])
      if (ticks[1]-anchor > .16*diff(limits)) ticks <- c(anchor, ticks)
      tick_x <- map_x(ticks)
      line(tick_x, first_y-4, tick_x, axis_y, guide, .45)
      line(left[j], axis_y, right[j], axis_y, secondary, .55)
      line(tick_x, axis_y, tick_x, axis_y+2, secondary, .55)
      label(tick_x, axis_y+8, format(ticks, trim=TRUE, scientific=FALSE), 8.25, color=secondary)

      for (k in seq_along(methods)) {
        x <- group_values(metric, names(methods)[k], strengths[i])
        if (length(x)>1L) {
          b <- grDevices::boxplot.stats(x)
          at <- map_x(b$stats)
          # Draw each whisker only outside the box, including its end cap.
          tips <- at[c(1,5)]
          hinges <- at[c(2,4)]
          visible <- tips != hinges
          if (any(visible)) {
            line(tips[visible], y[k], hinges[visible], y[k], strokes[k], box_lwd)
            line(tips[visible], y[k]-1.6, tips[visible], y[k]+1.6, strokes[k], box_lwd)
          }
          grid::grid.rect(x=(at[2]+at[4])/2, y=y[k],
                          width=grid::unit(at[4]-at[2], "native"), height=grid::unit(4.8, "bigpts"),
                          default.units="native", gp=grid::gpar(fill=fills[k], col=strokes[k], lwd=box_lwd))
          if (at[3] > at[2] && at[3] < at[4])
            line(at[3], y[k]-2.4, at[3], y[k]+2.4, strokes[k], box_lwd)
          points <- b$out
        } else {
          points <- x
        }
        if (length(points)) {
          grid::grid.circle(x=map_x(points), y=y[k], default.units="native",
                            r=grid::unit(if (length(x)==1L) 1.7 else 1.05, "bigpts"),
                            gp=grid::gpar(col=NA, fill=strokes[k]))
        }
      }
    }
  }
  grid::popViewport()
}

write_color_plot <- function(path) {
  # The four columns share the same method order. Numeric scales are local
  # to a strength and metric so the low-strength distributions remain visible.
  width <- 431
  height <- 252
  grDevices::cairo_pdf(path, width=width/72, height=height/72,
                       family="sans", pointsize=10)
  on.exit(grDevices::dev.off())
  palette <- c(GLS="#427EAB", GLSS="#CF6746", "poisson-lasso"="#359982",
               "graph-wavenet"="#B578A6", "pnar-1"="#7DBDD6",
               "pnar-2"="#DBA13A", "sa-pgss"="#90939C")
  fill <- unname(palette[names(methods)])
  edge <- grDevices::adjustcolor(fill, red.f=.65, green.f=.65, blue.f=.65)
  ink <- "#25313A"
  left <- 35 + 104*(seq_along(strengths)-1)
  right <- left + 78
  bottom <- c(139, 29)
  top <- bottom + 88
  par(mar=rep(0,4), oma=rep(0,4), xaxs="i", yaxs="i", family="sans",
      lend="butt", fg=ink, col.axis=ink)

  for (i in seq_along(metrics)) for (j in seq_along(strengths)) {
    values <- lapply(names(methods), function(m) group_values(names(metrics)[i], m, strengths[j]))
    limits <- grDevices::extendrange(unlist(values), f=.055)
    if (diff(limits)==0) limits <- limits + c(-1,1)*max(.01, abs(limits[1])*.05)
    ticks <- pretty(limits, n=4)
    ticks <- ticks[ticks>=limits[1] & ticks<=limits[2]]
    # Mark the lower end when a wide gap would otherwise precede the first tick.
    fine <- pretty(limits, n=12)
    anchor <- min(fine[fine>=limits[1]])
    if (ticks[1]-anchor > .15*diff(limits)) ticks <- c(anchor,ticks)
    par(fig=c(left[j]/width, right[j]/width, bottom[i]/height, top[i]/height),
        new=(i!=1L || j!=1L))
    plot.new()
    plot.window(xlim=c(.35,length(methods)+.65), ylim=limits)
    abline(h=ticks, col="#E1E5E7", lwd=.45)
    axis(2, at=ticks, labels=format(ticks, trim=TRUE, scientific=FALSE), las=1,
         mgp=c(0,.28,0), tcl=-.16, cex.axis=.8, lwd=0, lwd.ticks=.55, col.ticks="#829098")
    if (length(ids)==1L) {
      points(seq_along(methods), unlist(values), pch=21, bg=fill, col=edge, lwd=.8, cex=.85)
    } else {
      boxes <- boxplot(values, plot=FALSE)
      bxp(boxes, add=TRUE, axes=FALSE, frame.plot=FALSE, show.names=FALSE,
          boxwex=.66, staplewex=.55, boxfill=fill, boxcol=edge, medcol=edge,
          whiskcol=edge, staplecol=edge, outcol=edge, outpch=16, outcex=.43,
          boxlwd=.8, medlwd=.8, whisklwd=.8, staplelwd=.8, whisklty=1)
    }
  }
  # Use a single figure-wide legend in the same left-to-right order as the boxes.
  par(fig=c(0,1,0,1), new=TRUE)
  plot.new()
  plot.window(xlim=c(0,width), ylim=c(0,height))
  text((left+right)/2, 241, sprintf("\u03c1 = %.2f", strengths), font=2, cex=.95, col=ink)
  text(5.5, (bottom+top)/2, unname(metrics), srt=90, font=2, cex=.95, col=ink)
  key <- 5
  label_gap <- 2.6
  item_gap <- 9
  item_width <- key + label_gap + strwidth(unname(methods), cex=.75)
  start <- (width - sum(item_width) - (length(methods)-1)*item_gap)/2
  key_x <- start + c(0, cumsum(head(item_width,-1) + item_gap))
  rect(key_x, 10-key/2, key_x+key, 10+key/2, col=fill, border=edge, lwd=.8)
  text(key_x+key+label_gap, 10, unname(methods), adj=c(0,.5), cex=.75, col=ink)
}

# Validate every replicate before publishing any file. Render to temporary
# files in the destination so an incomplete PDF is never exposed.
temp_files <- vapply(c("scores","summary","plot","color"),function(tag) tempfile(tag,tmpdir=out),character(1))
publish <- function() {
  on.exit(unlink(temp_files))
  write.csv(scores,temp_files[1],row.names=FALSE,na="")
  write.csv(distribution,temp_files[2],row.names=FALSE,na="")
  write_plot(temp_files[3])
  write_color_plot(temp_files[4])
  dest <- file.path(out,c("panel-scores.csv","distribution.csv","forecast-boxplots.pdf",
                          "forecast-boxplots-by-method.pdf"))
  for (i in seq_along(dest)) if (!file.rename(temp_files[i],dest[i]))
    stop("Could not publish ",dest[i])
}
publish()
message(nrow(scores)," scores across ",length(ids)," independent panels per strength. ",
        if (length(ids)==1L) "The plot uses one point per method, without a distribution estimate." else
        "Boxplots use one test-window mean per panel.")

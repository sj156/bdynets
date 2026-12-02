# Summaries from comparison.csv and jobs.csv; each replicate receives equal weight.
study1_edge_rules <- c("gls" = "GLS (marginal)", "gls-dss" = "GLSS", "gls-restricted" = "Restricted GLS (marginal)",
                       "gls-flat" = "Flat GLS (marginal)", "poisson-lasso" = "Poisson lasso")

study1_predictive_sparsification <- function(scores) {
  methods <- c("gls", "gls-restricted", "gls-flat")
  keys <- c("scenario", "replicate", "method")
  extract <- function(ids, window, metric, field) {
    x <- scores[scores$method %in% ids & scores$window == window & scores$metric == metric,
                c(keys, "value"), drop = FALSE]
    x$method <- sub("-dss$", "", x$method)
    names(x)[4L] <- field
    if (anyDuplicated(x[keys])) stop("Duplicate predictive score for Study 1 panel")
    x
  }
  dss <- paste0(methods, "-dss")
  paired <- merge(extract(methods, "all", "deviance", "full"),
                  extract(dss, "all", "deviance", "projected"), by = keys)
  paired <- merge(paired, extract(dss, "pairs-cross", "selected", "edges"), by = keys)
  paired <- subset(paired, is.finite(full) & is.finite(projected) & is.finite(edges))
  if (!nrow(paired)) return(data.frame())
  groups <- split(paired, interaction(paired$scenario, paired$method, drop = TRUE))
  do.call(rbind, lapply(groups, function(g) data.frame(
    scenario = g$scenario[1L], method = g$method[1L], panels = nrow(g),
    edges = mean(g$edges), full = mean(g$full), projected = mean(g$projected),
    difference = mean(g$projected - g$full))))
}

study1_graph_error <- function(scores, jobs) {
  key <- c("scenario", "replicate")
  panels <- unique(jobs[key])
  panels$strength <- ifelse(panels$scenario == "T100-error25-strong", "strong", "baseline")
  conditions <- ifelse(panels$strength == "strong", "T100-error25", panels$scenario)
  fields <- strcapture("^T([0-9]+)-error([0-9]+)$", conditions,
                       data.frame(training = integer(), target = integer()))
  stopifnot(!anyNA(fields))
  panels <- cbind(panels, fields)
  complete <- jobs[jobs$status == "complete", , drop = FALSE]
  metadata <- unique(complete[c(key, "seed", "graph_error")])
  if (anyDuplicated(metadata[key])) stop("Conflicting seed or graph error on a panel")
  panels <- merge(panels, metadata, by = key, all.x = TRUE)

  dev <- subset(scores, window == "all" & metric == "deviance" &
                   method %in% c("gls", "gls-restricted"))
  if (anyDuplicated(dev[c(key, "method")])) stop("Duplicate test deviance on a panel")
  for (method in c("gls", "gls-restricted")) {
    fit <- dev[dev$method == method, c(key, "value"), drop = FALSE]
    names(fit)[3L] <- method
    panels <- merge(panels, fit, by = key, all.x = TRUE)
  }
  panels$difference <- panels$gls - panels[["gls-restricted"]]

  # Degree-preserving swaps keep the total number of edges fixed. When the
  # original graph is empty, its displacement fraction is undefined. Some older
  # jobs stored zero in that case. Structural scores record supplied one-hop counts.
  structural <- subset(scores, window == "pairs-removed" & metric == "recall")
  one_hop <- subset(scores, window == "pairs-one-hop" & metric == "recall" & cells > 0)
  known <- unique(structural[key])
  nonempty <- unique(one_hop[key])
  nonempty$has_edges <- rep(TRUE, nrow(nonempty))
  known <- merge(known, nonempty, by = key, all.x = TRUE)
  known$has_edges[is.na(known$has_edges)] <- FALSE
  panels <- merge(panels, known, by = key, all.x = TRUE)
  # Positive displacement itself certifies a nonempty true graph.
  observed <- panels$has_edges %in% TRUE | panels$graph_error > 0
  panels$graph_error[!observed | is.na(observed)] <- NA_real_

  contrasts <- do.call(rbind, lapply(sort(unique(panels$training)), function(training) {
    group <- panels[panels$training == training & panels$strength == "baseline", ]
    at <- function(target) group[group$target == target, c("replicate", "seed", "difference")]
    pair <- merge(at(0L), at(50L), by = "replicate", suffixes = c(".0", ".50"))
    if (any(pair$seed.0 != pair$seed.50, na.rm = TRUE))
      stop("The 0% and 50% conditions have different generating seeds for the same replicate")
    delta <- pair$difference.50 - pair$difference.0
    delta <- delta[is.finite(delta) & !is.na(pair$seed.0) & !is.na(pair$seed.50)]
    n <- length(delta)
    data.frame(training, paired_n = n, change = if (n) mean(delta) else NA_real_,
               mcse = if (n > 1L) sd(delta)/sqrt(n) else NA_real_)
  }))

  # Keep undefined rates visible. Each reported mean uses the panels with
  # a nonempty reference set and a finite measured rate for that method.
  chosen <- names(study1_edge_rules)
  rates <- scores[scores$method %in% chosen &
    ((scores$window == "pairs-removed" & scores$metric == "recall") |
     (scores$window == "pairs-inserted" & scores$metric == "selection_rate")), ]
  if (anyDuplicated(rates[c(key, "method", "window")])) stop("Duplicate structural rate on a panel")
  rates$value[is.na(rates$cells) | rates$cells == 0L | !is.finite(rates$value)] <- NA_real_
  groups <- split(rates, interaction(rates$scenario, rates$method, drop = TRUE))
  edges <- do.call(rbind, lapply(groups, function(g) {
    valid <- function(window) g$value[g$window == window & !is.na(g$value)]
    removed <- valid("pairs-removed")
    inserted <- valid("pairs-inserted")
    data.frame(scenario = g$scenario[1L], method = g$method[1L],
               removed_n = length(removed), removed_mean = if (length(removed)) mean(removed) else NA_real_,
               inserted_n = length(inserted), inserted_mean = if (length(inserted)) mean(inserted) else NA_real_)
  }))
  if (is.null(edges)) edges <- data.frame() else {
    edges <- edges[order(edges$scenario, match(edges$method, chosen)), ]
    edges$method <- unname(study1_edge_rules[edges$method])
  }
  list(panels = panels, contrasts = contrasts, edges = edges)
}

# Compute structural summaries on each panel before averaging across replicates.
study1_neighbor_tables <- function(scores, panels) {
  scores <- scores[scores$method %in% names(study1_edge_rules), ]
  scores$method <- unname(study1_edge_rules[scores$method])
  map <- panels[is.finite(panels$graph_error), c("scenario", "replicate", "graph_error")]
  cross <- subset(scores, window == "pairs-cross" & metric %in% c("recall", "precision"))
  cross <- cross[c("scenario", "replicate", "method", "metric", "value")]
  if (nrow(map)) {
    for (metric in c("recall", "precision"))
      cross <- rbind(cross, data.frame(scenario = map$scenario, replicate = map$replicate,
        method = "Supplied map", metric = metric, value = 1 - map$graph_error))
  }
  by_degree <- subset(scores, startsWith(window, "incoming-degree-") &
                        metric %in% c("recall", "false_positives"))
  by_degree$degree <- as.integer(sub("^incoming-degree-", "", by_degree$window))
  summarize <- function(rows, keys, metrics) {
    if (!nrow(rows)) return(data.frame())
    if (anyDuplicated(rows[c(keys, "replicate", "metric")])) stop("Duplicate neighbor-recovery score.")
    groups <- split(rows, interaction(rows[keys], drop = TRUE))
    out <- do.call(rbind, lapply(groups, function(group) {
      result <- group[1L, keys, drop = FALSE]
      for (metric in metrics) {
        v <- group$value[group$metric == metric & is.finite(group$value)]
        result[[metric]] <- if (length(v)) mean(v) else NA_real_
        result[[paste0(metric, "_n")]] <- length(v)
      }
      result
    }))
    out[do.call(order, unname(as.list(out[keys]))), , drop = FALSE]
  }
  list(cross = summarize(cross, c("scenario", "method"), c("recall", "precision")),
       degree = summarize(by_degree, c("scenario", "degree", "method"), c("recall", "false_positives")))
}

# Extract the training-only portion of the installed general DSS engine.
# Stop at a checked expression so package changes cannot silently move the cut.
divvy_dss_raw_path <- function(fit, draw_dir = NULL) {
    stopifnot(inherits(fit, "gls_general_fit"))
    raw_engine <- getFromNamespace("run_general_dss", "bdynets")
    statements <- as.list(body(raw_engine))
    boundary <- quote(support <- D > cfg$dss_zero_tolerance)
    cut <- which(vapply(statements, identical, logical(1L), y = boundary))
    if (length(cut) != 1L) stop("Could not locate the original DSS path in this package.")
    body(raw_engine) <- as.call(c(statements[seq_len(cut - 1L)],
        list(quote(list(objective = objective, D = D, lambdas = lambdas,
                        type = type, draws = draws)))))
    loaded <- bdynets::gls_load_draws(fit, draw_dir = draw_dir)
    raw_engine(loaded, loaded$X[loaded$train_rows, , drop = FALSE],
        loaded$covariates[loaded$train_rows, , drop = FALSE], loaded$X,
        loaded$covariates, loaded$Y, integer(), loaded$signal, loaded$control)
}

# Minimize d'Gd - 2c'd for one target, only on the selected coordinates.
# The path solver is the same one used for the penalized fit. Certify its
# zero-penalty answer, and search the faces of this small cone if required.
divvy_dss_refit_target <- function(G, cv, path_solver) {
    m <- length(cv)
    residual <- function(d) {
        gradient <- drop(G %*% d) - cv
        violation <- ifelse(d > 0, abs(gradient), pmax(0, -gradient))
        max(violation / (1 + abs(cv) + drop(abs(G) %*% d)))
    }
    d <- as.numeric(path_solver(G, cv, 0))
    kkt <- residual(d)
    if (is.finite(kkt) && kkt <= 1e-8) return(list(d = d, kkt = kkt))
    if (m > 8L) stop("The restricted path solver failed the KKT check for a large support.")
    for (size in 0:m) {
        faces <- if (size) utils::combn(seq_len(m), size, simplify = FALSE) else list(integer())
        for (active in faces) {
            d <- numeric(m)
            if (size) {
                solution <- tryCatch(solve(G[active, active, drop = FALSE], cv[active]),
                    error = function(e) NULL)
                if (is.null(solution) || any(!is.finite(solution)) || any(solution < 0)) next
                d[active] <- solution
            }
            kkt <- residual(d)
            if (is.finite(kkt) && kkt <= 1e-8) return(list(d = d, kkt = kkt))
        }
    }
    stop("Could not certify a nonnegative projection on the original DSS support.")
}

divvy_dss_variant_path <- function(raw, baseline, zero_tolerance = 1e-8) {
    D <- raw$D
    stopifnot(is.matrix(D), all(is.finite(D)), all(D >= 0),
        ncol(D) == length(raw$lambdas), ncol(D) == length(raw$type),
        length(baseline$d) == nrow(D), !anyNA(baseline$d),
        isTRUE(all.equal(as.logical(baseline$selected), baseline$d > zero_tolerance)),
        identical(sort(unname(unlist(lapply(raw$objective, "[[", "ii")))), seq_len(nrow(D))))
    sizes <- colSums(D > zero_tolerance)
    # Reconstruct the legacy support deduplication and verify the archived pick.
    support_id <- apply(D > zero_tolerance, 2L, paste0, collapse = "")
    legacy <- which(!duplicated(support_id, fromLast = TRUE))
    legacy <- legacy[order(sizes[legacy], -raw$lambdas[legacy])]
    path <- baseline$path
    stopifnot(length(legacy) == nrow(path), sum(path$chosen) == 1L,
        all(sizes[legacy] == path$n_selected),
        identical(unname(as.character(raw$type[legacy])), as.character(path$candidate_type)),
        isTRUE(all.equal(unname(raw$lambdas[legacy]), unname(path$lambda), tolerance = 1e-10)))
    ref_index <- legacy[path$chosen]
    ref_delta <- max(abs(D[, ref_index] - baseline$d))
    if (ref_delta > 1e-8 || any((D[, ref_index] > zero_tolerance) != baseline$selected)) {
        stop("The recovered path does not reproduce the archived selected coefficients.")
    }

    # Different penalties on one support can yield different forecasts. Only
    # collapse identical multiplier vectors, preferring the archived pick or
    # the explicit zero/full endpoint if an equivalent path column exists.
    preference <- unique(c(ref_index, which(raw$type != "DSS path"), seq_len(ncol(D))))
    columns <- lapply(preference, function(j) unname(D[, j]))
    keep <- sort(preference[!duplicated(columns)])
    candidates <- data.frame(id = sprintf("raw_%03d", keep), raw_index = keep,
        lambda = raw$lambdas[keep], candidate_type = raw$type[keep],
        n_selected = unname(sizes[keep]), stringsAsFactors = FALSE)
    expanded <- D[, keep, drop = FALSE]
    colnames(expanded) <- candidates$id

    path_solver <- getFromNamespace("nnlasso_path", "bdynets")
    fitted <- numeric(nrow(D))
    diagnostics <- vector("list", length(raw$objective))
    for (a in seq_along(raw$objective)) {
        z <- raw$objective[[a]]
        local <- which(baseline$selected[z$ii])
        kkt <- 0
        if (length(local)) {
            solution <- divvy_dss_refit_target(z$G[local, local, drop = FALSE],
                z$cv[local], path_solver)
            fitted[z$ii[local]] <- solution$d
            kkt <- solution$kkt
        }
        loss <- function(d) z$yy - 2 * sum(z$cv * d) + sum(d * (z$G %*% d))
        diagnostics[[a]] <- data.frame(target = a, eligible = length(local),
            retained = sum(fitted[z$ii] > zero_tolerance), kkt = kkt,
            baseline_loss = loss(baseline$d[z$ii]), refit_loss = loss(fitted[z$ii]))
    }
    checks <- do.call(rbind, diagnostics)
    # Since the saved multipliers can be positive below the inclusion threshold,
    # tolerate only roundoff-scale differences in the per-target training loss.
    stopifnot(!any(fitted[!baseline$selected] != 0),
        all(checks$refit_loss <= checks$baseline_loss + 1e-7 * (1 + abs(checks$baseline_loss))))
    list(D = expanded, candidates = candidates, baseline_index = match(ref_index, keep),
        refit_d = fitted, refit_checks = checks, reproduction = list(
            legacy_candidates = length(legacy), legacy_raw_indices = legacy,
            baseline_raw_index = ref_index, max_baseline_d_difference = ref_delta,
            raw_candidates = ncol(D), distinct_candidates = ncol(expanded),
            training_draws = raw$draws))
}

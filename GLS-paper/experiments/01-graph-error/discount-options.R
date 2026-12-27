# The range is shorthand for ten equally weighted points. An explicit grid can
# have any positive number of distinct points, including one fixed discount.
study1_parse_discounts <- function(flags) {
  if (!length(flags)) return(study1_paper_discounts)
  if (length(flags) != 1L)
    stop("Supply either --discount-range or --discount-grid, once.", call. = FALSE)
  fields <- sub("^--discount-(range|grid)=", "", flags)
  if (!nzchar(trimws(fields)) || grepl(",[[:space:]]*$", fields))
    stop("The discount option requires comma-separated numeric values.", call. = FALSE)
  values <- suppressWarnings(as.numeric(trimws(strsplit(fields, ",", fixed = TRUE)[[1L]])))
  if (any(!is.finite(values) | values <= 0 | values >= 1))
    stop("Discount values must be finite numbers strictly between zero and one.", call. = FALSE)
  if (startsWith(flags, "--discount-range=")) {
    if (length(values) != 2L || values[1L] >= values[2L])
      stop("--discount-range requires two increasing endpoints.", call. = FALSE)
    # Construct the published grid exactly, including its floating-point values.
    if (identical(values, range(study1_paper_discounts))) return(study1_paper_discounts)
    values <- seq(values[1L], values[2L], length.out = 10L)
  }
  if (anyDuplicated(values)) stop("Discount grid values must be distinct.", call. = FALSE)
  values
}

study1_discount_identity <- function(source_dir, spec, runtime, fit_sources) {
  original <- study1_native_neural_identity(source_dir, spec, runtime, fit_sources)
  grid <- getOption("bdynets.study1.discount_grid", study1_paper_discounts)
  custom_grid <- !identical(grid, study1_paper_discounts)
  # The collector compares the prior and chain schedule across replicates
  # independently of the core budget and checkpoint frequency.
  sources <- experiment_source_digest(source_dir, c("./methods.R", "01-graph-error/discount-options.R"))
  function(method, profile, method_seed, controls, output) {
    identity <- original(method, profile, method_seed, controls, output)
    if (method %in% c("gls", "gls-restricted", "gls-flat")) {
      identity$details$count_model <- bdynets:::.gls_launcher_model()
      identity$details$selection <- bdynets:::.gls_launcher_selection()
      identity$details$global_scale_interweave <- TRUE
      identity$details$global_scale_transport <- TRUE
      identity$details$dss_keep_own <- TRUE
      if (custom_grid) identity$details$discount_grid <- grid
      if (profile != "smoke")
        identity$details$chain_schedule <- experiment_chain_schedule("01-graph-error", profile)
      identity$details$external$files <- c(identity$details$external$files, sources)
      identity$id <- digest::digest(identity$details, algo = "sha256")
    }
    identity
  }
}

# Chunk boundaries can change the last bit of a floating point sum.
# Thresholds, integer counts, selection and all metadata must stay exact.
expect_gls_screens_equal <- function(actual, expected) {
  expect_equal(actual$posterior_amplitude, expected$posterior_amplitude, tolerance = 1e-13)
  actual$posterior_amplitude <- expected$posterior_amplitude <- NULL
  expect_identical(actual, expected)
}

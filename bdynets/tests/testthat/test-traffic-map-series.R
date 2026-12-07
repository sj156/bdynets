test_that("edge forecasts and nodal counts both render around a supplied map", {
  map <- grid::rectGrob()
  nodes <- data.frame(id = rep(c("A", "B"), each = 3),
                      time = rep(1:3, 2), value = c(3, 2, 1, 1, 2, 4))
  expect_s3_class(traffic_map_series(map, nodes, left = character()), "grob")
  expect_s3_class(traffic_map_series(map, nodes[1:3, ], shared_y = FALSE), "grob")
  edges <- transform(nodes, lower = value - 1, upper = value + 1, outer_lower = value - 2, outer_upper = value + 2, observed = value + 3)
  composed <- traffic_map_series(map, edges, left = "A", right = "B",
                                 side_titles = c("Three hours", "One day"))
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, composed, width = 7, height = 4)
  expect_gt(file.info(file)$size, 0)
  expect_error(traffic_map_series(map, edges, left = "A", right = "A"), "partition")
  expect_error(traffic_map_series(map, rbind(edges, edges[1, ])), "unique")
  expect_error(traffic_map_series(map, transform(edges, upper = lower - 1)), "exceeds")
})

test_that("paired direction and count panels accept repeated IDs across the two sides", {
  x <- data.frame(id = "A", time = 1:3, value = c(1, 2, 3), reference = c(3, 1, 4))
  expect_s3_class(traffic_observed_panels(grid::rectGrob(), x, x), "grob")
  y <- transform(x, observed = c(0, 2, 4), outer_lower = 0, outer_upper = 3)
  expect_s3_class(traffic_predictive_panels(grid::rectGrob(), y, y), "grob")
  expect_error(traffic_predictive_panels(grid::rectGrob(), x, x), "outer bounds")
})

# Compare native R models with the pinned Python implementations from e325d7b.
# The references below use an identical deterministic state and a two-channel
# input. This test only needs R torch; it also checks backpropagation.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- normalizePath(gsub("~+~", " ", script, fixed = TRUE))
source(file.path(dirname(dirname(script)), "01-graph-error", "neural-models.R"))
torch::torch_set_num_threads(1L)

# Node 1 receives from 3 and 4; node 3 has no parents; node 5 is isolated.
adjacency <- matrix(0, 5L, 5L)
adjacency[cbind(c(1, 1, 2, 2, 4), c(3, 4, 1, 3, 2))] <- 1
pattern <- function(key, shape) {
  code <- utf8ToInt(key)
  tag <- sum(seq_along(code) * code)
  i <- as.double(seq_len(prod(shape)))
  array((((i + 17) * (i + tag)) %% 4093) / 2046 - 1, shape)
}
fixed_state <- function(model) {
  state <- model$state_dict()
  for (key in names(state)) {
    if (endsWith(key, "num_batches_tracked") || endsWith(key, ".supports") ||
        key %in% c("forward_map", "reverse_map")) next
    shape <- dim(state[[key]])
    z <- pattern(key, shape)
    if (endsWith(key, "running_var") || endsWith(key, "norm.weight")) {
      values <- 1 + 0.18*z
    } else if (length(shape) == 1L) {
      values <- 0.07*z
    } else if (startsWith(key, "nodevec")) {
      values <- z
    } else {
      fan_in <- if (length(shape) == 4L) prod(shape[-1L]) else prod(shape[1:2])
      values <- z * sqrt(5/fan_in)
    }
    state[[key]] <- torch::torch_tensor(values, dtype = torch::torch_float())
  }
  model$load_state_dict(state)
}
reference <- list(
  stgcn = list(
    prediction = c(.260551959276, .272305607796, .265425205231, .102554798126, .207120418549,
                   .146147400141, .233821749687, .0755454003811, .131953775883, .157590568066),
    gradient = c(.000182291624, -.005654684268, -.000384910032, .010369064286,
                 -.140005871654, -.004613288678)),
  `graph-wavenet` = list(
    prediction = c(-.269300431013, .686045587063, .079958297312, .140312969685, -.910287737846,
                   1.56936335564, .40735527873, 2.36522126198, 1.6356818676, .639139294625),
    gradient = c(-.000046290123, -.177840784192, -.058541059494, -.279921263456,
                 .110008679330, -.153352200985))
)
for (method in names(reference)) {
  model <- study1_neural_model(method, 2L, adjacency)
  fixed_state(model)
  model$eval()
  x <- torch::torch_tensor(pattern("input", c(2L, 2L, 5L, 12L)), requires_grad = TRUE)
  y <- model(x)
  stopifnot(identical(dim(y), c(2L, 1L, 5L, 1L)))
  direction <- torch::torch_tensor(pattern("direction", dim(y)))
  (y * direction)$sum()$backward()
  pred <- as.numeric(torch::as_array(y$detach()))
  grad <- torch::as_array(x$grad)[c(1L, 221L, 93L, 203L, 179L, 224L)]
  stopifnot(max(abs(pred - reference[[method]]$prediction)) < 2e-5,
            max(abs(grad - reference[[method]]$gradient)) < 2e-5)
}
cat("STGCN and Graph WaveNet reproduce reference predictions and gradients on a directed graph with an isolate.\n")

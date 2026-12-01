# Native R torch modules for the fixed Study 1 benchmark configurations.
# Each forward pass uses [batch, channel, node, time]. Define the modules inside
# their builders so sourcing the Study 1 workflow does not load torch.
.rolling_neural_model <- function(method, channels, adjacency) {
  switch(match.arg(method, c("stgcn", "graph-wavenet")),
    stgcn = .rolling_stgcn(channels, adjacency),
    `graph-wavenet` = .rolling_graph_wavenet(channels, adjacency))
}

# STGCN follows the two-block benchmark in directed-grid/benchmarks. Its three
# graph operators are I, S and 2 S^2 - I for the normalized undirected graph S.
.rolling_stgcn <- function(channels, adjacency) {
  temporal_glu <- torch::nn_module(".rolling_temporal_glu",
    initialize = function(channels_in, channels_out, kernel) {
      self$kernel <- kernel
      self$conv <- torch::nn_conv2d(channels_in, 2L * channels_out, c(1L, kernel))
      self$residual <- if (channels_in == channels_out) torch::nn_identity() else
        torch::nn_conv2d(channels_in, channels_out, 1L)
    },
    forward = function(x) {
      residual <- self$residual(x)$narrow(4L, self$kernel, x$size(4L) - self$kernel + 1L)
      gates <- self$conv(x)$chunk(2L, dim = 2L)
      (gates[[1L]] + residual) * torch::torch_sigmoid(gates[[2L]])
    }
  )
  graph_conv <- torch::nn_module(".rolling_chebyshev_conv",
    initialize = function(width, supports) {
      self$supports <- torch::nn_buffer(supports)
      self$weight <- torch::nn_parameter(torch::torch_empty(c(3L, width, width)))
      self$bias <- torch::nn_parameter(torch::torch_zeros(width))
      torch::nn_init_xavier_uniform_(self$weight)
    },
    forward = function(x) {
      out <- 0
      for (k in seq_len(3L)) {
        spread <- torch::torch_einsum("nm,bcmt->bcnt", list(self$supports$select(1L, k), x))
        out <- out + torch::torch_einsum("bcnt,co->bont", list(spread, self$weight$select(1L, k)))
      }
      out + self$bias$view(c(1L, -1L, 1L, 1L))
    }
  )
  st_block <- torch::nn_module(".rolling_st_block",
    initialize = function(channels_in, channels_out, supports) {
      self$temporal_in <- temporal_glu(channels_in, 32L, 3L)
      self$graph <- graph_conv(32L, supports)
      self$temporal_out <- temporal_glu(32L, channels_out, 3L)
      self$norm <- torch::nn_batch_norm2d(channels_out)
      self$dropout <- torch::nn_dropout(0.30)
    },
    forward = function(x) {
      x <- torch::torch_relu(self$graph(self$temporal_in(x)))
      self$dropout(self$norm(self$temporal_out(x)))
    }
  )
  stgcn <- torch::nn_module(".rolling_stgcn",
    initialize = function(channels_in, supports) {
      self$block1 <- st_block(channels_in, 64L, supports)
      self$block2 <- st_block(64L, 128L, supports)
      # Each block removes four of the twelve input times.
      self$output_temporal <- temporal_glu(128L, 128L, 4L)
      self$output_norm <- torch::nn_batch_norm2d(128L)
      self$output_gate <- torch::nn_conv2d(128L, 128L, 1L)
      self$output <- torch::nn_conv2d(128L, 1L, 1L)
    },
    forward = function(x) {
      x <- self$block2(self$block1(x))
      x <- self$output_norm(self$output_temporal(x))
      self$output(torch::torch_sigmoid(self$output_gate(x)))
    }
  )
  identity <- diag(nrow(adjacency))
  undirected <- (adjacency + t(adjacency) > 0) + identity
  degree <- rowSums(undirected)
  support <- undirected / sqrt(outer(degree, degree))
  operators <- list(identity, support, 2 * support %*% support - identity)
  supports <- torch::torch_stack(lapply(operators, torch::torch_tensor, dtype = torch::torch_float()))
  stgcn(channels, supports)
}

# Graph WaveNet follows the graph-convolution / adaptive-adjacency path in
# nnzhan/Graph-WaveNet at 6b162e8, using both directions of the supplied map.
.rolling_graph_wavenet <- function(channels, adjacency) {
  diffusion <- torch::nn_module(".rolling_diffusion",
    initialize = function() {
      # The identity plus two diffusion orders on each of three supports.
      self$projection <- torch::nn_conv2d(7L * 32L, 32L, 1L)
      self$dropout <- torch::nn_dropout(0.30)
    },
    forward = function(x, supports) {
      terms <- list(x)
      for (support in supports) {
        once <- torch::torch_einsum("ncvl,vw->ncwl", list(x, support))
        twice <- torch::torch_einsum("ncvl,vw->ncwl", list(once, support))
        terms <- c(terms, list(once, twice))
      }
      self$dropout(self$projection(torch::torch_cat(terms, dim = 2L)))
    }
  )
  wave_layer <- torch::nn_module(".rolling_wave_layer",
    initialize = function(dilation) {
      self$filter <- torch::nn_conv2d(32L, 32L, c(1L, 2L), dilation = c(1L, dilation))
      self$gate <- torch::nn_conv2d(32L, 32L, c(1L, 2L), dilation = c(1L, dilation))
      self$skip <- torch::nn_conv2d(32L, 256L, 1L)
      self$graph <- diffusion()
      self$norm <- torch::nn_batch_norm2d(32L)
    },
    forward = function(x, supports, skip) {
      gated <- torch::torch_tanh(self$filter(x)) * torch::torch_sigmoid(self$gate(x))
      ntime <- gated$size(4L)
      increment <- self$skip(gated)
      if (!is.null(skip)) increment <- increment + skip$narrow(4L, skip$size(4L) - ntime + 1L, ntime)
      residual <- x$narrow(4L, x$size(4L) - ntime + 1L, ntime)
      list(x = self$norm(self$graph(gated, supports) + residual), skip = increment)
    }
  )
  graph_wavenet <- torch::nn_module(".rolling_graph_wavenet",
    initialize = function(channels_in, adjacency) {
      self$start_conv <- torch::nn_conv2d(channels_in, 32L, 1L)
      nodes <- nrow(adjacency)
      self$nodevec1 <- torch::nn_parameter(torch::torch_randn(c(nodes, 10L)))
      self$nodevec2 <- torch::nn_parameter(torch::torch_randn(c(10L, nodes)))
      # A's rows are targets. The diffusion contraction consumes [source,target].
      directed_support <- function(a) {
        mass <- rowSums(a)
        torch::nn_buffer(torch::torch_tensor(t(a / ifelse(mass > 0, mass, 1)),
                                             dtype = torch::torch_float()))
      }
      self$forward_map <- directed_support(adjacency)
      self$reverse_map <- directed_support(t(adjacency))
      self$layers <- torch::nn_module_list(lapply(rep(c(1L, 2L), 4L), wave_layer))
      self$end_conv_1 <- torch::nn_conv2d(256L, 512L, 1L)
      self$end_conv_2 <- torch::nn_conv2d(512L, 1L, 1L)
    },
    forward = function(x) {
      # Four dilation-(1,2) blocks give a 13-step receptive field.
      pad <- 13L - x$size(4L)
      if (pad > 0L) x <- torch::nnf_pad(x, c(pad, 0L, 0L, 0L))
      learned <- torch::nnf_softmax(torch::torch_relu(torch::torch_mm(self$nodevec1, self$nodevec2)), dim = 2L)
      supports <- list(self$forward_map, self$reverse_map, learned)
      h <- list(x = self$start_conv(x), skip = NULL)
      for (i in seq_len(8L)) h <- self$layers[[i]](h$x, supports, h$skip)
      self$end_conv_2(torch::torch_relu(self$end_conv_1(torch::torch_relu(h$skip))))
    }
  )
  graph_wavenet(channels, adjacency)
}

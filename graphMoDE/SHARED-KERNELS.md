# Accessing bdynets shared kernels from graphMoDE

Install the checkout from the repository root with `R CMD INSTALL bdynets`.

- Static Gaussian experts reuse a single design Gram matrix across classes and sweeps.
- Dynamic experts use the multivariate Gaussian updates in `gaussian.h`.
  Each observation contributes one direction of information. Backward sampling
  retains the block boundary conditions and uses the supplied standard normals.
- The urban scorer and discount guide share the inverse trigamma solver.
  The guide also checks the residual against R's trigamma function.

The public [scalar routines](../bdynets/CPP-KERNELS.md) remain available for
single-state models.

## Compatible scalar example

For a separate one-state Gaussian case, graphMoDE-style observation information
with positive precision maps to response `natural / precision`:

```r
precision <- rep(2, 8)
natural <- seq(-1, 1, length.out = 8)
Fmat <- matrix(1, 8, 1)
set.seed(1)
draw <- bdynets::gaussian_ffbs(
  response = natural / precision,
  loadings = Fmat,
  precision = precision,
  innovation_variance = .05,
  transition = .95,
  initial_mean = 0,
  initial_variance = 1,
  jitter = 0
)
draw$state
draw$initial
```

The example has one latent coordinate. Use the multivariate sampler for
multiple latent coordinates. The Poisson likelihood and Metropolis correction
remain part of the graphMoDE model.

## C++ access

An Rcpp consumer can declare `LinkingTo: Rcpp, bdynets`, select C++17, and use
`#include <bdynets/scalar_state_space.h>`. For `sourceCpp()` adapters, add
`// [[Rcpp::depends(bdynets)]]` and `// [[Rcpp::plugins(cpp17)]]` to the consumer
source. The header accepts caller-provided RNG and interrupt callbacks.

Plain C++ code can put `bdynets/inst/include` on its include path. The header
itself has no R dependency; retain its adjacent MIT license and rebuild
consumers after header changes. See [CPP-KERNELS.md](../bdynets/CPP-KERNELS.md)
for the executable C++ example and callback contracts.

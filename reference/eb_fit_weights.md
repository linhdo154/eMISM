# Population weights on a fixed support

Maximises `sum_i log(sum_m p_m L_im) + lambda * H(p)` over the simplex
(manuscript eq. 11); `lambda = 0` is the fixed-support NPMLE.

## Usage

``` r
eb_fit_weights(
  loglik,
  lambda = 1,
  initial_weights = NULL,
  tolerance = NULL,
  max_iterations = 5000L,
  method = c("ipm", "lbfgs")
)
```

## Arguments

- loglik:

  patients x atoms log-likelihood matrix.

- lambda:

  entropy weight (\>= 0).

- initial_weights:

  optional starting weights (legacy solvers only).

- tolerance, max_iterations:

  optimiser controls (interior point: barrier/KKT tolerance, default
  1e-9, and at most `max_iterations` Newton steps, capped at 500;
  legacy: as in 0.1.0).

- method:

  `"ipm"` or `"lbfgs"`.

## Details

`method = "ipm"` (default since 0.2.0): a primal-dual interior-point
method, the same for every `lambda >= 0`, started from uniform weights
(`initial_weights` is not needed and is ignored). It reaches the
maximiser; the returned `certificate` is the duality gap, an upper bound
on how far the objective is below the maximum (log-likelihood units; at
`lambda = 0`, n times Lindsay's gap). `method = "lbfgs"`: the solvers of
eMISM 0.1.0 (L-BFGS-B on softmax logits for `lambda > 0`, EM for
`lambda = 0`), kept only to reproduce earlier runs; they can stop before
the maximiser.

## Examples

``` r
# weights on three atoms, from a likelihood matrix of two people
loglik <- rbind(c(-1.0, -3.0, -8.0),
                c(-1.2, -2.0, -9.0))

# the entropy penalty spreads the weight; lambda = 0 is the NPMLE
round(eb_fit_weights(loglik, lambda = 0)$weights, 3)
#> [1] 1 0 0
round(eb_fit_weights(loglik, lambda = 1)$weights, 3)
#> [1] 0.788 0.141 0.071

# the certificate bounds how far the objective is below its maximum
eb_fit_weights(loglik, lambda = 1)$certificate
#> [1] 0
```

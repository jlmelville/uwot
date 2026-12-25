# Reproducibility

## Repeating a fit

If you get a different embedding each time you run
[`umap2()`](https://jlmelville.github.io/uwot/reference/umap2.md) with
the same seed, check the neighbors first. The default batch optimizer
can reproduce a layout on several threads, but it needs the same graph
and starting coordinates each time.

- **Neighbor search.** HNSW and NN-Descent can return different
  neighbors when they build an index in parallel. Use
  `n_build_threads = 1` to build it on one thread. You can still use
  several threads for search. Annoy already builds its index on one
  thread.
- **Initialization.** Use the same `seed` each time, or pass the same
  matrix of starting coordinates to `init`. A seed sets R’s random
  number stream for the whole fit. Skipping a step that consumed random
  numbers can change the start even with the same seed.
- **Optimization.** With the graph, starting coordinates and random
  stream fixed, batch updates are repeatable across thread counts on the
  same build. For in-place updates (`batch = FALSE`, the default in
  [`umap()`](https://jlmelville.github.io/uwot/reference/umap.md)), use
  `n_sgd_threads = 1`. With several workers, the order of updates can
  vary.

## Reusing neighbors

Save the neighbors with `ret_nn = TRUE` and pass the returned `nn` to
`nn_method`. Here both calls to `refit()` skip the search. They use the
same neighbors, seed and initialization method, so you can change the
number of layout threads without changing the result.

``` r

first <- uwot::umap2(
  iris[, 1:4],
  ret_nn = TRUE,
  seed = 42,
  init = "random",
  n_threads = 2
)

refit <- function(threads) {
  uwot::umap2(
    X = NULL,
    nn_method = first$nn,
    init = "random",
    seed = 42,
    n_threads = 2,
    n_sgd_threads = threads
  )
}

identical(refit(1), refit(2))
```

    ## [1] TRUE

Compare the two refits with each other. The original call also ran a
neighbor search and may have used random numbers before initialization.
To compare exact powers with lookup using the same neighbors, see the
[layout
example](https://jlmelville.github.io/uwot/articles/uwot.html#speeding-up-layout-optimization).

## Between machines

Different compilers, math libraries and package versions can change the
result. For the closest agreement, keep the software environment fixed
and save the neighbors and starting coordinates along with the
parameters and seed.

A few options can reduce particular sources of variation. Each can
change the embedding in its own right.

- Supply `a` and `b` directly to avoid fitting the curve on each
  machine.
- With the original features available, try `init = "spca"` to start
  from scaled principal components in place of a spectral embedding.
- `approx_pow = TRUE` approximates the power function in the UMAP
  gradient.
  [`tumap()`](https://jlmelville.github.io/uwot/reference/tumap.md)
  avoids that power calculation by fixing `a` and `b` at one, which can
  give more spread-out clusters.
- `rng_type = "deterministic"` changes how negative samples are selected
  during optimization. Neighbor search and initialization can still use
  random numbers.

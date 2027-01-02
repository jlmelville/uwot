# Add New Points to an Existing Embedding

Carry out an embedding of new data using an existing embedding. Requires
using the result of calling
[`umap`](https://jlmelville.github.io/uwot/reference/umap.md) or
[`tumap`](https://jlmelville.github.io/uwot/reference/tumap.md) with
`ret_model = TRUE`.

## Usage

``` r
umap_transform(
  X = NULL,
  model = NULL,
  nn_method = NULL,
  init_weighted = TRUE,
  search_k = NULL,
  tmpdir = tempdir(),
  n_epochs = NULL,
  n_threads = NULL,
  n_sgd_threads = 0,
  grain_size = 1,
  verbose = FALSE,
  init = "weighted",
  batch = NULL,
  learning_rate = NULL,
  opt_args = NULL,
  epoch_callback = NULL,
  ret_extra = NULL,
  seed = NULL
)
```

## Arguments

- X:

  The new data to be transformed, either a matrix or a data frame with
  the same number of columns as the training data. When both inputs are
  data frames and the model records the fitted numeric column names,
  uniquely named columns can be supplied in any order. Each fitted
  numeric column must be present and numeric. For matrices or models
  without saved column names, supply the columns in their original
  order. If you fitted a numeric matrix, all query columns must be
  numeric. Numeric features must be finite. When searching an NN-Descent
  index, use the same storage format (dense or sparse) as the training
  features.

- model:

  Data associated with an existing embedding. Projection uses the
  model's `bandwidth_solver`, defaulting to `"compatible"` for models
  saved without that setting.

- nn_method:

  Optional pre-calculated nearest neighbor data. There are two supported
  formats. The first is a list consisting of two elements:

  - `"idx"`. A `n_vertices x n_neighbors` matrix where `n_vertices` is
    the number of observations in `X`. The contents of the matrix should
    be the integer indexes of the data used to generate the `model`,
    which are the `n_neighbors`-nearest neighbors of the data to be
    transformed.

  - `"dist"`. A `n_vertices x n_neighbors` matrix containing the
    distances of the nearest neighbors. Each row must have distinct
    neighbor IDs and finite, non-negative distances in non-decreasing
    order. Ties are allowed. Distances down to `-1e-6` are rounded up to
    zero for compatibility with older cosine searches.

  The second supported format is a sparse distance matrix of type
  `dgCMatrix`, with dimensions `n_model_vertices x n_vertices`, where
  `n_model_vertices` is the number of observations in the original data
  that generated the model. Distances should be arranged by column, i.e.
  a non-zero entry in row `j` of the `i`th column indicates that the
  `j`th observation in the original data used to generate the `model` is
  a nearest neighbor of the `i`th observation in the new data, with the
  distance given by the value of that element. In this format, a
  different number of neighbors is allowed for each observation, i.e.
  each column can contain a different number of non-zero values. For
  multiple metrics, supply one graph per block in fitting order. Each
  dense query graph must match the neighbor count of its training block
  if that block used a fixed count. For a model fitted with a search
  index, you can also supply a single graph for the whole model.
  Supplying graphs skips the index search and its package dependencies.

- init_weighted:

  If `TRUE`, then initialize the embedded coordinates of `X` using a
  weighted average of the coordinates of the nearest neighbors from the
  original embedding in `model`, where the weights used are the edge
  weights from the UMAP smoothed knn distances. Otherwise, use an
  un-weighted average. This parameter will be deprecated and removed at
  version 1.0 of this package. Use the `init` parameter as a
  replacement, replacing `init_weighted = TRUE` with `init = "weighted"`
  and `init_weighted = FALSE` with `init = "average"`.

- search_k:

  Number of nodes to search during the neighbor retrieval. The larger k,
  the more the accurate results, but the longer the search takes.
  Default is the value used in building the `model` is used.

- tmpdir:

  Directory for temporary Annoy index files when `n_threads > 0`.
  Defaults to [`tempdir`](https://rdrr.io/r/base/tempfile.html). A saved
  or loaded model can reuse its existing index file. On Windows, a model
  can keep one temporary file per live Annoy index until you save or
  unload the model, or R garbage-collects the index.

- n_epochs:

  Non-negative integer number of optimization epochs. Use zero to return
  the initial coordinates. The default is one third of the training
  count, rounded to the nearest integer with a minimum of two. If the
  model has no epoch count, the default is 100 for up to 10,000 query
  observations and 30 for larger queries.

- n_threads:

  Number of threads to use, (except during stochastic gradient descent).
  Default is half the number of concurrent threads supported by the
  system.

- n_sgd_threads:

  A non-negative integer giving the number of threads for stochastic
  gradient descent. Set to `"auto"` to use the same value as
  `n_threads`. With `batch = FALSE`, requesting more than one thread
  assigns each query to a single worker. Each query has its own random
  stream, so results can differ from serial projection.

- grain_size:

  Minimum batch size for multithreading. If the number of items to
  process in a thread falls below this number, then no threads will be
  used. Used in conjunction with `n_threads` and `n_sgd_threads`.

- verbose:

  If `TRUE`, log details to the console.

- init:

  how to initialize the transformed coordinates. One of:

  - `"weighted"` (The default). Use a weighted average of the
    coordinates of the nearest neighbors from the original embedding in
    `model`, where the weights used are the edge weights from the UMAP
    smoothed knn distances. If all weights for a query are zero, use the
    unweighted mean of its neighbors. Equivalent to
    `init_weighted = TRUE`.

  - `"average"`. Use the mean average of the coordinates of the nearest
    neighbors from the original embedding in `model`. Equivalent to
    `init_weighted = FALSE`.

  - A matrix of user-specified input coordinates, which must have
    dimensions the same as `(nrow(X), ncol(model$embedding))`.

  An explicitly supplied initialization overrides `init_weighted`.

- batch:

  If `TRUE`, update coordinates at the end of each epoch. On the same
  installation, batch projection is repeatable across thread counts for
  fixed neighbors, initialization and random seed. Batch updates use
  slightly more memory. You may also have to modify `learning_rate` and
  increase `n_epochs`, so whether this provides a speed increase over
  the single-threaded optimization is likely to be dataset and
  hardware-dependent. If `NULL`, the transform will use the value
  provided in the `model`, if available. Default: `FALSE`.

- learning_rate:

  Initial learning rate used in optimization of the coordinates. This
  overrides the value associated with the `model`. This should be left
  unspecified under most circumstances.

- opt_args:

  A list of optimizer parameters, used when `batch = TRUE`. The default
  optimization method used is Adam (Kingma and Ba, 2014). The bounds
  below apply in single precision.

  - `method` The optimization method to use. Either `"adam"` or `"sgd"`
    (stochastic gradient descent). Default: `"adam"`.

  - `beta1` (Adam only). The weighting parameter for the exponential
    moving average of the first moment estimator. Effectively the
    momentum parameter. Must be at least zero and less than one. Higher
    values can smooth oscillatory updates in poorly-conditioned
    situations and may allow for a larger `learning_rate` to be
    specified, but too high can cause divergence. Default: `0.5`.

  - `beta2` (Adam only). The weighting parameter for the exponential
    moving average of the uncentered second moment estimator. Must be at
    least zero and less than one. Controls the degree of adaptivity in
    the step-size. Higher values put more weight on previous time steps.
    Default: `0.9`.

  - `eps` (Adam only). A small positive value to prevent division by
    zero. It can also affect convergence through its interaction with
    `beta2`. Higher values reduce the effect of the step-size adaptivity
    and bring the behavior closer to stochastic gradient descent with
    momentum. Typical values are between 1e-8 and 1e-3. Default: `1e-7`.

  - `alpha` The non-negative initial learning rate. Defaults to
    `learning_rate`.

  If `NULL`, the transform will use the value provided in the `model`,
  if available.

- epoch_callback:

  A function which will be invoked at the end of every epoch. Its
  signature should be: `(epoch, n_epochs, coords, fixed_coords)`, where:

  - `epoch` The current epoch number (between `1` and `n_epochs`).

  - `n_epochs` Number of epochs to use during the optimization of the
    embedded coordinates.

  - `coords` The embedded coordinates as of the end of the current
    epoch, as a matrix with dimensions (N, `n_components`).

  - `fixed_coords` The originally embedded coordinates from the `model`.
    These are fixed and do not change. A matrix with dimensions (Nmodel,
    `n_components`) where `Nmodel` is the number of observations in the
    original data.

- ret_extra:

  A character vector of additional outputs. Unknown or unavailable names
  are ignored with a warning. Choose any combination of the following
  values.

  - `"fgraph"` the high dimensional fuzzy graph (i.e. the fuzzy
    simplicial set of the merged local views of the input data). The
    graph is returned as a sparse matrix of class
    [dgCMatrix-class](https://rdrr.io/pkg/Matrix/man/dgCMatrix-class.html)
    with dimensions `NX` x `Nmodel`, where `NX` is the number of items
    in the data to transform in `X`, and `Nmodel` is the number of items
    in the data used to build the UMAP `model`. A non-zero entry (i, j)
    gives the membership strength of the edge connecting the vertex
    representing the ith item in `X` to the jth item in the data used to
    build the `model`. Note that the graph is further sparsified by
    removing edges with sufficiently low membership strength that they
    would not be sampled by the probabilistic edge sampling employed for
    optimization and therefore the number of non-zero elements in the
    matrix is dependent on `n_epochs`. If you are only interested in the
    fuzzy input graph (e.g. for clustering), setting `n_epochs = 0` will
    avoid any further sparsifying.

  - `"sigma"` the local bandwidths and offsets, returned as `sigma` and
    `rho`, from the first neighbor block.

  - `"localr"` the local radii (`sigma + rho`) from that block.

  - `"nn"` a list of query graphs in block order, suitable for reuse as
    `nn_method`. Each search returns `idx` and `dist` matrices with one
    row per query. Indices refer to rows of the training data. Supplied
    sparse graphs retain their format.

- seed:

  Integer seed to use to initialize the random number generator state.
  For reproducible projection on a given installation, repeat the same
  search or supply the same neighbors on each call. An NN-Descent search
  can advance R's random number stream, so skipping the search can
  change the optimized coordinates even with identical neighbors and
  seed. For in-place updates, keep `n_sgd_threads` either serial (zero
  or one) or parallel (greater than one) across runs. By default, each
  call resets R's random number stream with
  [`set.seed`](https://rdrr.io/r/base/Random.html) if the model stores a
  seed. An integer supplied here overrides the stored seed. The previous
  state is not restored, so random draws after repeated projections can
  repeat too. Use `seed = FALSE` to draw from the current stream without
  resetting it. This is also the default when the model has no seed.

## Value

A matrix of coordinates for `X` transformed into the space of the
`model`. A non-empty `ret_extra` returns a list containing the embedding
and any available requested outputs.

- `embedding` the matrix of optimized coordinates.

- if `ret_extra` contains `"fgraph"`, an item of the same name
  containing the high-dimensional fuzzy graph as a sparse matrix, of
  type
  [dgCMatrix-class](https://rdrr.io/pkg/Matrix/man/dgCMatrix-class.html).

- if `ret_extra` contains `"sigma"`, returns a vector of the smooth knn
  distance normalization terms for each observation as `"sigma"` and a
  vector `"rho"` containing the largest distance to the locally
  connected neighbors of each observation.

- if `ret_extra` contains `"localr"`, an item of the same name
  containing a vector of the estimated local radii, the sum of `"sigma"`
  and `"rho"`.

- if `ret_extra` contains `"nn"`, an item of the same name containing
  the nearest neighbors of each item in `X` (with respect to the items
  that created the `model`).

## Details

If the model was fitted with precomputed neighbors, supply neighbors
from each query to the training observations via `nn_method`. If the
fitted metric included factor columns, projection uses only the numeric
columns.

## Examples

``` r

iris_train <- iris[1:100, ]
iris_test <- iris[101:150, ]

# You must set ret_model = TRUE to return extra data needed
iris_train_umap <- umap(iris_train, ret_model = TRUE)
iris_test_umap <- umap_transform(iris_test, iris_train_umap)
```

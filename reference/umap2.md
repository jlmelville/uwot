# Dimensionality Reduction with UMAP

Carry out dimensionality reduction of a dataset using the Uniform
Manifold Approximation and Projection (UMAP) method (McInnes et al.,
2018).

## Usage

``` r
umap2(
  X,
  n_neighbors = 15,
  n_components = 2,
  metric = "euclidean",
  n_epochs = NULL,
  learning_rate = 1,
  scale = FALSE,
  init = "spectral",
  init_sdev = "range",
  spread = 1,
  min_dist = 0.1,
  set_op_mix_ratio = 1,
  local_connectivity = 1,
  bandwidth = 1,
  repulsion_strength = 1,
  negative_sample_rate = 5,
  a = NULL,
  b = NULL,
  nn_method = NULL,
  n_trees = 50,
  search_k = 2 * n_neighbors * n_trees,
  approx_pow = FALSE,
  y = NULL,
  target_n_neighbors = n_neighbors,
  target_metric = "euclidean",
  target_weight = 0.5,
  pca = NULL,
  pca_center = TRUE,
  pcg_rand = TRUE,
  fast_sgd = FALSE,
  ret_model = FALSE,
  ret_nn = FALSE,
  ret_extra = c(),
  n_threads = NULL,
  n_build_threads = NULL,
  n_sgd_threads = 0,
  grain_size = 1,
  tmpdir = tempdir(),
  verbose = getOption("verbose", TRUE),
  batch = TRUE,
  opt_args = NULL,
  epoch_callback = NULL,
  pca_method = NULL,
  binary_edge_weights = FALSE,
  dens_scale = NULL,
  seed = NULL,
  nn_args = list(),
  rng_type = NULL,
  n_spectral_candidates = NULL,
  bandwidth_solver = "compatible"
)
```

## Arguments

- X:

  Input data. Can be a
  [`data.frame`](https://rdrr.io/r/base/data.frame.html),
  [`matrix`](https://rdrr.io/r/base/matrix.html),
  [`dist`](https://rdrr.io/r/stats/dist.html) object or
  [`sparseMatrix`](https://rdrr.io/pkg/Matrix/man/sparseMatrix.html).
  Numeric features and distances must be finite. Matrix and data frames
  should contain one observation per row. Data frames will have any
  non-numeric columns removed, although factor columns will be used if
  explicitly included via `metric` (see the help for `metric` for
  details). Sparse matrices must be in the `dgCMatrix` format. To search
  their features, install rnndescent. `umap2` selects it automatically.
  For sparse features, `scale = "range"` requires a zero minimum and
  `scale = "colrange"` requires a zero minimum in each column. Centering
  (`TRUE`, `"Z"` or `"maxabs"`) converts the data to a dense matrix and
  can use considerable memory. PCA preprocessing requires dense
  features. Leave `pca = NULL` to keep data sparse. This restriction
  does not apply to PCA initialization. `X` can also be `NULL` if
  pre-computed nearest neighbor data is passed to `nn_method` and the
  initializer does not need features. Supply `X` for `"pca"`, `"spca"`
  and `"recursive"`.

- n_neighbors:

  Neighborhood size including self, an integer of at least two.
  Precomputed neighbors determine their own width. Larger values result
  in more global views of the manifold, while smaller values result in
  more local data being preserved. In general values should be in the
  range `2` to `100`.

- n_components:

  A positive integer giving the dimension of the embedding. The default
  is `2` for visualization.

- metric:

  Type of distance metric to use to find nearest neighbors. For
  `nn_method = "annoy"` this can be one of:

  - `"euclidean"` (the default)

  - `"cosine"`

  - `"manhattan"`

  - `"hamming"`

  - `"correlation"` (a distance based on the Pearson correlation)

  - `"categorical"` (see below)

  For `nn_method = "hnsw"` this can be one of:

  - `"euclidean"`

  - `"cosine"`

  - `"correlation"`

  If [rnndescent](https://cran.r-project.org/package=rnndescent) is
  installed and `nn_method = "nndescent"` is specified then many more
  metrics are available, including:

  - `"braycurtis"`

  - `"canberra"`

  - `"chebyshev"`

  - `"dice"`

  - `"hamming"`

  - `"hellinger"`

  - `"jaccard"`

  - `"jensenshannon"`

  - `"kulsinski"`

  - `"rogerstanimoto"`

  - `"russellrao"`

  - `"sokalmichener"`

  - `"sokalsneath"`

  - `"spearmanr"`

  - `"symmetrickl"`

  - `"tsss"`

  - `"yule"`

  For more details see the package documentation of `rnndescent`. For
  `nn_method = "fnn"`, the distance metric is always "euclidean".

  If `X` is a data frame or matrix, then multiple metrics can be
  specified, by passing a list to this argument, where the name of each
  item in the list is one of the metric names above. The value of each
  list item should be a vector giving the names or integer ids of the
  columns to be included in a calculation, e.g.
  `metric = list(euclidean = 1:4, manhattan = 5:10)`.

  Each metric calculation results in a separate fuzzy simplicial set,
  which are intersected together to produce the final set. Metric names
  can be repeated. Because non-numeric columns are removed from the data
  frame, it is safer to use column names than integer ids.

  Factor columns can also be used by specifying the metric name
  `"categorical"`. Factor columns are treated different from numeric
  columns and although multiple factor columns can be specified in a
  vector, each factor column specified is processed individually. If you
  specify a non-factor column, it will be coerced to a factor.

  For a given data block, you may override the `pca` and `pca_center`
  arguments for that block, by providing a list with one unnamed item
  containing the column names or ids, and then any of the `pca` or
  `pca_center` overrides as named items, e.g.
  `metric = list(euclidean = 1:4, manhattan = list(5:10, pca_center = FALSE))`.
  This exists to allow mixed binary and real-valued data to be included
  and to have PCA applied to both, but with centering applied only to
  the real-valued data (it is typical not to apply centering to binary
  data before PCA is applied).

- n_epochs:

  Integer number of optimization epochs. The default is 500 for all
  dataset sizes. Use a negative integer for the size-dependent default
  of [`umap`](https://jlmelville.github.io/uwot/reference/umap.md). If
  `n_epochs = 0`, then coordinates determined by `"init"` will be
  returned.

- learning_rate:

  Initial learning rate used in optimization of the coordinates.

- scale:

  Scaling to apply to `X` if it is a data frame or matrix:

  - `"none"` or `FALSE` or `NULL` No scaling.

  - `"Z"` or `"scale"` or `TRUE` Scale each column to zero mean and
    variance 1. Constant columns are removed. Explicit metric blocks
    select from the numeric columns before scaling and raise an error if
    they include a removed column.

  - `"maxabs"` Center each column to mean 0, then divide each element by
    the maximum absolute value over the entire matrix. Raises an error
    if every column is constant.

  - `"range"` Range scale the entire matrix, so the smallest element is
    0 and the largest is 1. A zero range raises an error.

  - `"colrange"` Scale each column to the range \[0, 1\]. Columns that
    are constant during training contribute zero, including in new data.

  For UMAP, the default is `"none"`.

- init:

  Type of initialization for the coordinates. Options are:

  - `"spectral"` Spectral embedding using the normalized Laplacian of
    the fuzzy 1-skeleton, with Gaussian noise added.

  - `"recursive"` The recursive initialization from umap-learn 0.6.1,
    for two output dimensions. Supply dense numeric features in `X`,
    even with precomputed neighbors. The weighted graph must remain
    connected after pruning weak edges. The initializer uses PCA on up
    to 16,384 sampled observations. For more than 1,024 observations it
    groups neighbors by label propagation, fits smaller graphs with Adam
    and expands the layouts back to the original rows. This can save
    time when the spectral solve is slow, but the PCA start can preserve
    folds in rolled data. Groups grow from vertices with the highest
    weighted degrees. Ties at the cutoff are broken at random. Random
    draws and group ordering differ from Python. If all observations
    start at a single point, initialization stops with an error. Use
    `n_epochs = 0, init_sdev = NULL` to inspect the original start. This
    still fits the smaller graphs. For `n_epochs` of 10 or less, pruning
    uses 500 epochs through 10,000 rows and 200 above that. A longer fit
    can start from a different graph.

  - `"normlaplacian"`. Spectral embedding using the normalized Laplacian
    of the fuzzy 1-skeleton, without noise.

  - `"random"`. Coordinates assigned using a uniform random distribution
    between -10 and 10.

  - `"lvrandom"`. Coordinates assigned using a Gaussian distribution
    with standard deviation 1e-4, as used in LargeVis (Tang et
    al., 2016) and t-SNE.

  - `"laplacian"`. Spectral embedding using the Laplacian Eigenmap
    (Belkin and Niyogi, 2002).

  - `"pca"`. The first two principal components from PCA of `X` if `X`
    is a data frame, and from a 2-dimensional classical MDS if `X` is of
    class `"dist"`.

  - `"spca"`. Like `"pca"`, but each dimension is then scaled so the
    standard deviation is 1e-4, to give a distribution similar to that
    used in t-SNE. This is an alias for
    `init = "pca", init_sdev = 1e-4`.

  - `"agspectral"` An "approximate global" modification of `"spectral"`
    which sets all edges in the graph to a value of 1, and then sets a
    random number of edges (`negative_sample_rate` edges per vertex) to
    0.1, to approximate the effect of non-local affinities.

  - A matrix of initial coordinates.

  When the spectral initializer detects multiple connected components,
  it falls back to PCA with `init_sdev = 1` if input features are
  available, or to random coordinates otherwise. If `verbose = TRUE` the
  number of connected components are logged to the console. The
  existence of multiple connected components implies that a global view
  of the data cannot be attained with this initialization. Increasing
  the value of `n_neighbors` may help.

- init_sdev:

  Scaling of the initial coordinates, including a user-supplied matrix.
  The default is `"range"` in `umap2` and `NULL` in the other functions.

  - `"range"` scales each axis independently to \[0, 10\].

  - `"robust_isotropic"` centers each axis at its mean and multiplies
    all axes by the same factor, preserving the shape of the initial
    layout. The factor is 10 divided by the geometric mean of the spans
    between the 5th and 95th percentiles on each axis. A zero span
    counts as 1 in this mean.

    If a few points account for most of the spread along an axis, the
    percentile span can be small. The resulting large multiplier can
    leave those points far from their neighbors even after optimization.
    Try `"range"` if this happens. With `init = "spectral"`, you can
    also use `NULL` to keep the initializer's common scale and jitter.

  - `NULL` skips further scaling except with `init = "spca"`, which sets
    the standard deviation of each axis to `1e-4`.

  - A numeric value sets the standard deviation of each axis.

  Large initial distances can lead to small gradients and slow
  optimization. Scaling down the initial coordinates is usually helpful
  with `init = "pca"`. Spectral initializations rarely need further
  scaling unless `n_neighbors` is large (e.g. 150 or more).

- spread:

  The effective scale of embedded points. In combination with
  `min_dist`, this determines how clustered/clumped the embedded points
  are.

- min_dist:

  The effective minimum distance between embedded points. Smaller values
  will result in a more clustered/clumped embedding where nearby points
  on the manifold are drawn closer together, while larger values will
  result on a more even dispersal of points. The value should be set
  relative to the `spread` value, which determines the scale at which
  embedded points will be spread out.

- set_op_mix_ratio:

  Interpolate between (fuzzy) union and intersection as the set
  operation used to combine local fuzzy simplicial sets to obtain a
  global fuzzy simplicial sets. Both fuzzy set operations use the
  product t-norm. The value of this parameter should be between `0.0`
  and `1.0`; a value of `1.0` will use a pure fuzzy union, while `0.0`
  will use a pure fuzzy intersection.

- local_connectivity:

  The local connectivity required – i.e. the number of nearest neighbors
  that should be assumed to be connected at a local level. The higher
  this value the more connected the manifold becomes locally. In
  practice this should be not more than the local intrinsic dimension of
  the manifold.

- bandwidth:

  A single finite positive number giving the effective bandwidth of the
  kernel. Larger values induce more connectivity and a more global view
  of the data, smaller values concentrate more locally.

- repulsion_strength:

  Weight applied to negative samples during optimization. Must be
  non-negative and finite in single precision. Values above one increase
  repulsion.

- negative_sample_rate:

  The number of negative edge/1-simplex samples to use per positive
  edge/1-simplex sample in optimizing the low dimensional embedding.
  Must be finite and positive.

- a, b:

  Positive, finite parameters controlling the embedding curve. If either
  is `NULL`, both are estimated from `min_dist` and `spread`.

- nn_method:

  Method for finding nearest neighbors. Options are:

  - `"fnn"`. Use exact nearest neighbors via the
    [FNN](https://cran.r-project.org/package=FNN) package.

  - `"annoy"` Use approximate nearest neighbors via the
    [RcppAnnoy](https://cran.r-project.org/package=RcppAnnoy) package.

  - `"hnsw"` Use approximate nearest neighbors with the Hierarchical
    Navigable Small World (HNSW) method (Malkov and Yashunin, 2018) via
    the [RcppHNSW](https://cran.r-project.org/package=RcppHNSW) package.
    `RcppHNSW` is not a dependency of this package: this option is only
    available if you have installed `RcppHNSW` yourself. Also, HNSW only
    supports the following arguments for `metric` and `target_metric`:
    `"euclidean"`, `"cosine"` and `"correlation"`.

  - `"nndescent"` Use approximate nearest neighbors with the Nearest
    Neighbor Descent method (Dong et al., 2011) via the
    [rnndescent](https://cran.r-project.org/package=rnndescent) package.
    `rnndescent` is not a dependency of this package: this option is
    only available if you have installed `rnndescent` yourself.

  With dense features, the default uses HNSW when RcppHNSW is installed,
  `metric` is a single metric name, and both `metric` and
  `target_metric` are supported by HNSW. Otherwise it uses NN-Descent if
  rnndescent is installed. If neither is selected, it uses FNN for fewer
  than 4,096 observations when all numeric blocks use Euclidean distance
  and no model is requested. Otherwise it uses Annoy. You may also pass
  pre-calculated nearest neighbor data to this argument. It must be one
  of two formats, either a list consisting of two elements:

  - `"idx"`. A `n_vertices x n_neighbors` matrix containing the integer
    indexes of the nearest neighbors in `X`. Each vertex is considered
    to be its own nearest neighbor, i.e. `idx[, 1] == 1:n_vertices`.

  - `"dist"`. A `n_vertices x n_neighbors` matrix containing the
    distances of the nearest neighbors. Each row must have distinct
    neighbor IDs and finite, non-negative distances in non-decreasing
    order. Ties are allowed. Distances down to `-1e-6` are rounded up to
    zero for compatibility with older cosine searches.

  or a sparse distance matrix of type `dgCMatrix`, with dimensions
  `n_vertices x n_vertices`. Distances should be arranged by column,
  i.e. a non-zero entry in row `j` of the `i`th column indicates that
  the `j`th observation in `X` is a nearest neighbor of the `i`th
  observation with the distance given by the value of that element. The
  `n_neighbors` parameter is ignored when using precomputed nearest
  neighbor data. Sparse neighbor graphs follow the same convention as in
  [`umap`](https://jlmelville.github.io/uwot/reference/umap.md). Each
  column needs at least one non-zero distance to another observation.
  Calibration ignores the diagonal and includes one implicit zero
  distance to self.

- n_trees:

  Number of trees to build when constructing the nearest neighbor index.
  The more trees specified, the larger the index, but the better the
  results. With `search_k`, determines the accuracy of the Annoy nearest
  neighbor search. Only used if the `nn_method` is `"annoy"`. Sensible
  values are between `10` to `100`.

- search_k:

  Number of nodes to search during the neighbor retrieval. The larger k,
  the more the accurate results, but the longer the search takes. With
  `n_trees`, determines the accuracy of the Annoy nearest neighbor
  search. Only used if the `nn_method` is `"annoy"`.

- approx_pow:

  How to calculate ordinary UMAP gradient coefficients. The default,
  `FALSE`, uses exact powers. To speed up layout optimization, try the
  experimental `approx_pow = "lookup"` option, especially if you supply
  neighbors via `nn_method`. It builds tables of attraction and
  repulsion coefficients once per layout, interpolates between entries
  and uses exact powers outside the table range. `TRUE` approximates the
  power function directly using
  <https://martin.ankerl.com/2012/01/25/optimized-approximative-pow-in-c-and-cpp/>.
  Both approximations can change the embedding. Saved models use the
  same setting when projecting new data. Leave `fast_sgd = FALSE` to use
  `"lookup"`. Ignored when density scaling is active.

- y:

  Optional target data for supervised or semi-supervised weighting of
  the similarity graph. Supply one label or row per observation. Convert
  character or logical labels to factors, for example
  `y = factor(labels)`. A data frame must contain at least one column
  and all columns must be numeric or factors. Use `target_metric` to
  specify metrics with the same syntax as `metric`.

  - Factor vectors or columns. `NA` is allowed for any observation with
    an unknown level, in which case UMAP operates as a form of
    semi-supervised learning. Each column is treated separately.

  - Numeric data. All values must be finite. Use the parameter
    `target_n_neighbors` to set the number of neighbors used with `y`.
    If unset, `n_neighbors` is used. Unlike factors, numeric columns are
    grouped into one block unless `target_metric` specifies otherwise.
    For example, if you wish columns `a` and `b` to be treated
    separately, specify
    `target_metric = list(euclidean = "a", euclidean = "b")`. Otherwise,
    the data will be effectively treated as a matrix with two columns.

  - Nearest neighbor data, consisting of a list of two matrices, `idx`
    and `dist`. These represent the precalculated nearest neighbor
    indices and distances, respectively. This is the same format as that
    expected for precalculated data in `nn_method`. This format assumes
    that the underlying data was a numeric vector. Any user-supplied
    value of the `target_n_neighbors` parameter is ignored in this case,
    because the number of columns in the matrices is used for the value.
    Multiple nearest neighbor data using different metrics can be
    supplied by passing a list of these lists.

  All factor columns of `y` are used once, including those named in
  `target_metric`.

- target_n_neighbors:

  Neighborhood size for numeric target searches, an integer of at least
  two. Defaults to `n_neighbors`.

- target_metric:

  The metric used to measure distances in `y`. To treat numeric codes as
  class labels, specify a categorical block, for example
  `list(euclidean = "score", categorical = "group")`. Distinct codes
  identify distinct classes, including fractional codes. Use column
  names for mixed targets. Numeric block positions refer to the columns
  left after removing categorical columns.

- target_weight:

  Weight given to the target graph when `y` is supplied. Use a finite
  number from 0 to 1 (default 0.5). Larger values give the target more
  influence. At zero, categorical targets still downweight edges between
  different labels, and numeric targets still reset local connectivity
  after graph intersection. Use `y = NULL` for an unsupervised baseline.
  At weight 1, distinct labels for every observation can remove all
  edges. Optimization requires at least one positive edge. Use
  [`similarity_graph`](https://jlmelville.github.io/uwot/reference/similarity_graph.md)
  to inspect the graph before fitting.

- pca:

  If set to a positive integer value, reduce data to this number of
  columns using PCA. The input must have more rows and columns than the
  requested number of components. PCA skips binary metrics (such as
  Hamming and Jaccard) and blocks narrower than that number. With
  multiple blocks, a block of exactly that width retains its full-rank
  PCA rotation. If you have \> 100 columns in a data frame or matrix,
  reducing the number of columns may speed up the nearest neighbor
  search at the cost of a potential decrease in accuracy. In many t-SNE
  applications, a value of 50 is recommended, although there's no
  guarantee that this is appropriate for all settings.

- pca_center:

  If `TRUE`, center the columns of `X` before carrying out PCA. For
  binary data, it's recommended to set this to `FALSE`.

- pcg_rand:

  If `TRUE`, use the PCG random number generator (O'Neill, 2014) during
  optimization. Otherwise, use the faster (but probably less
  statistically good) Tausworthe "taus88" generator. The default is
  `TRUE`. This parameter has been superseded by `rng_type` – if both are
  set, `rng_type` takes precedence.

- fast_sgd:

  If `TRUE`, overrides the supplied settings with `pcg_rand = FALSE`,
  `n_sgd_threads = "auto"` and `approx_pow = TRUE`. This can speed up
  optimization and change the embedding. Parallel in-place updates can
  give different results even with a fixed seed. The default is `FALSE`.

- ret_model:

  If `TRUE`, then return extra data that can be used to add new data to
  an existing embedding via
  [`umap_transform`](https://jlmelville.github.io/uwot/reference/umap_transform.md).
  The embedded coordinates are returned as the list item `embedding`. If
  `FALSE`, just return the coordinates. This parameter can be used in
  conjunction with `ret_nn` and `ret_extra`. When fitting with
  precomputed neighbors, the model records `"precomputed"` in
  `nn_method`. Use `ret_nn = TRUE` to retain the training neighbors in
  `nn`. Supply query-to-training neighbors to `umap_transform` via
  `nn_method`. If `metric` includes factor columns, projection uses only
  the numeric columns. FNN cannot return a model. To use the same
  neighbor backend with and without a model, select a compatible
  approximate method in `nn_method`.

- ret_nn:

  If `TRUE`, then in addition to the embedding, also return nearest
  neighbor data that can be used as input to `nn_method` to avoid the
  overhead of repeatedly calculating the nearest neighbors when
  manipulating unrelated parameters (e.g. `min_dist`, `n_epochs`,
  `init`). See the "Value" section for the names of the list items. If
  `FALSE`, just return the coordinates. Note that the nearest neighbors
  could be sensitive to data scaling, so be wary of reusing nearest
  neighbor data if modifying the `scale` parameter. This parameter can
  be used in conjunction with `ret_model` and `ret_extra`.

- ret_extra:

  A character vector of additional outputs. Unknown or unavailable names
  are ignored with a warning. Choose any combination of the following
  values.

  - `"model"` Same as setting `ret_model = TRUE`.

  - `"nn"` Same as setting `ret_nn = TRUE`.

  - `"fgraph"` the high dimensional fuzzy graph (i.e. the fuzzy
    simplicial set of the merged local views of the input data). The
    graph is returned as a sparse symmetric N x N matrix of class
    [dgCMatrix-class](https://rdrr.io/pkg/Matrix/man/dgCMatrix-class.html),
    where a non-zero entry (i, j) gives the membership strength of the
    edge connecting vertex i and vertex j. This can be considered
    analogous to the input probability (or similarity or affinity) used
    in t-SNE and LargeVis. Note that the graph is further sparsified by
    removing edges with sufficiently low membership strength that they
    would not be sampled by the probabilistic edge sampling employed for
    optimization and therefore the number of non-zero elements in the
    matrix is dependent on `n_epochs`. If you are only interested in the
    fuzzy input graph (e.g. for clustering), setting `n_epochs = 0` will
    avoid any further sparsifying. With `binary_edge_weights = TRUE`,
    all non-zero edge weights are 1.

  - `"sigma"` the local bandwidths and offsets, returned as `sigma` and
    `rho`, from the first neighbor block. Larger bandwidths indicate
    lower local density.

  - `"localr"` the estimated local radii (`sigma + rho`) from that
    block.

- n_threads:

  Number of threads to use (except during stochastic gradient descent).
  Default is half the number of concurrent threads supported by the
  system. For nearest neighbor search, this controls the search phase.
  For `nn_method = "annoy"`, if `n_threads > 0`, then the Annoy index
  will be temporarily written to disk in the location determined by
  [`tempfile`](https://rdrr.io/r/base/tempfile.html).

- n_build_threads:

  Number of threads for building an HNSW or NN-Descent index. The
  default, `NULL`, uses `n_threads`. Parallel builds can return
  different neighbors even with a fixed seed. Set `n_build_threads = 1`
  to build the index on one thread while keeping the search parallel.
  Annoy always builds its index on one thread.

- n_sgd_threads:

  Number of threads to use during stochastic gradient descent. If set to
  \> 1, then be aware that if `batch = FALSE`, results will *not* be
  reproducible, even if `set.seed` is called with a fixed seed before
  running. Set to `"auto"` to use the same value as `n_threads`. Default
  is to use only one thread, unless `batch = TRUE` in which case
  `"auto"` used.

- grain_size:

  The minimum amount of work to do on each thread. If this value is set
  high enough, then less than `n_threads` or `n_sgd_threads` will be
  used for processing, which might give a performance improvement if the
  overhead of thread management and context switching was outweighing
  the improvement due to concurrent processing. This should be left at
  default (`1`) and work will be spread evenly over all the threads
  specified.

- tmpdir:

  Directory for temporary Annoy index files when `n_threads > 0`.
  Defaults to [`tempdir`](https://rdrr.io/r/base/tempfile.html). On
  Windows, a model can keep one temporary file per live Annoy index
  until you save or unload the model, or R garbage-collects the index.

- verbose:

  If `TRUE`, log details to the console.

- batch:

  If `TRUE`, update coordinates at the end of each epoch. On the same
  installation, batch optimization is repeatable across thread counts
  for a fixed graph, initialization and random seed. The graph itself
  can vary when you rebuild a neighbor index in parallel. Batch updates
  use slightly more memory and may require a different `learning_rate`
  or more epochs. The speedup depends on the data and hardware.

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

- epoch_callback:

  A function which will be invoked at the end of every epoch. Its
  signature should be: `(epoch, n_epochs, coords)`, where:

  - `epoch` The current epoch number (between `1` and `n_epochs`).

  - `n_epochs` Number of epochs to use during the optimization of the
    embedded coordinates.

  - `coords` The embedded coordinates as of the end of the current
    epoch, as a matrix with dimensions (N, `n_components`).

- pca_method:

  Method to carry out any PCA dimensionality reduction when the `pca`
  parameter is specified. Allowed values are:

  - `"irlba"`. Uses
    [`prcomp_irlba`](https://rdrr.io/pkg/irlba/man/prcomp_irlba.html)
    from the [irlba](https://cran.r-project.org/package=irlba) package.

  - `"svdr"`. Uses 5 iterations of
    [`svdr`](https://rdrr.io/pkg/irlba/man/svdr.html) from the
    [irlba](https://cran.r-project.org/package=irlba) package. This is
    likely to give much faster but potentially less accurate results
    than using `"irlba"`. For the purposes of nearest neighbor
    calculation and coordinates initialization, any loss of accuracy
    doesn't seem to matter much.

  - `"bigstatsr"`. Uses
    [`big_randomSVD`](https://privefl.github.io/bigstatsr/reference/big_randomSVD.html)
    from the [bigstatsr](https://cran.r-project.org/package=bigstatsr)
    package. The SVD methods used in `bigstatsr` may be faster on
    systems without access to efficient linear algebra libraries (e.g.
    Windows). **Note**: `bigstatsr` is *not* a dependency of uwot: if
    you choose to use this package for PCA, you *must* install it
    yourself.

  - `"svd"`. Uses [`svd`](https://rdrr.io/r/base/svd.html) for the SVD.
    This is likely to be slow for all but the smallest datasets.

  - `"auto"` (the default). Uses `"irlba"`, unless more than 50 case
    `"svd"` is used.

- binary_edge_weights:

  If `TRUE` then edge weights in the input graph are treated as binary
  (0/1) rather than real valued. This affects the sampling frequency of
  neighbors and is the strategy used by the PaCMAP method (Wang and
  co-workers, 2020). Practical (Böhm and co-workers, 2020) and
  theoretical (Damrich and Hamprecht, 2021) work suggests this has
  little effect on UMAP's performance.

- dens_scale:

  A value between 0 and 1. If \> 0 then the output attempts to preserve
  relative local density around each observation. This uses an
  approximation to the densMAP method (Narayan and co-workers, 2021).
  The larger the value of `dens_scale`, the greater the range of output
  densities that will be used to map the input densities. This option is
  ignored if using multiple `metric` blocks.

- seed:

  Integer seed for the random number generator. To repeat a fit on the
  same installation, keep the neighbors and initialization fixed and use
  `n_sgd_threads = 1` or `batch = TRUE`. To reuse the same neighbors,
  request `ret_nn = TRUE` and pass the returned `nn` to `nn_method` in
  subsequent fits. See also `n_build_threads`. Supplying an integer
  calls [`set.seed`](https://rdrr.io/r/base/Random.html) and stores the
  seed in any returned model. By default,
  [`umap_transform`](https://jlmelville.github.io/uwot/reference/umap_transform.md)
  resets R's random number stream to that seed on each call. Pass
  `seed = FALSE` to `umap_transform` to use the current stream. With the
  default `seed = NULL` during fitting, no seed is set or stored.

- nn_args:

  A list containing additional arguments to pass to the nearest neighbor
  method. For `nn_method = "annoy"`, you can specify `"n_trees"` and
  `"search_k"`, and these will override the `n_trees` and `search_k`
  parameters. For `nn_method = "hnsw"`, you may specify the following
  arguments:

  - `M` The maximum number of neighbors to keep for each vertex.
    Reasonable values are `2` to `100`. Higher values give better recall
    at the cost of more memory. Default value is `16`.

  - `ef_construction` A positive integer specifying the size of the
    dynamic list used during index construction. A higher value will
    provide better results at the cost of a longer time to build the
    index. Default is `200`.

  - `ef` A positive integer controlling the size of the candidate list
    during search. By default, uwot passes `10`. `RcppHNSW` uses the
    larger of `ef` and the number of neighbors requested. Increasing
    `ef` (e.g., `nn_args = list(ef = 100)`) can improve neighbor recall
    at the cost of a slower search.

  For `nn_method = "nndescent"`, you may specify the following
  arguments:

  - `n_trees` The number of trees to use in a random projection forest
    to initialize the search. A larger number will give more accurate
    results at the cost of a longer computation time. The default of
    `NULL` means that the number is chosen based on the number of
    observations in `X`.

  - `max_candidates` The number of potential neighbors to explore per
    iteration. By default, this is set to `n_neighbors` or `60`,
    whichever is smaller. A larger number will give more accurate
    results at the cost of a longer computation time.

  - `n_iters` The number of iterations to run the search. A larger
    number will give more accurate results at the cost of a longer
    computation time. By default, this will be chosen based on the
    number of observations in `X`. You may also need to modify the
    convergence criterion `delta`.

  - `delta` The minimum relative change in the neighbor graph allowed
    before early stopping. Should be a value between 0 and 1. The
    smaller the value, the smaller the amount of progress between
    iterations is allowed. Default value of `0.001` means that at least
    0.1 neighbor graph must be updated at each iteration.

  - `init` How to initialize the nearest neighbor descent. By default
    this is set to `"tree"` and uses a random projection forest. If you
    set this to `"rand"`, then a random selection is used. Usually this
    is less accurate than using RP trees, but for high-dimensional
    cases, there may be little difference in the quality of the
    initialization and random initialization will be a lot faster. If
    you set this to `"rand"`, then the `n_trees` parameter is ignored.

  - `pruning_degree_multiplier` The maximum number of edges per node to
    retain in the search graph, relative to `n_neighbors`. A larger
    value will give more accurate results at the cost of a longer
    computation time. Default is `1.5`. This parameter only affects
    neighbor search when transforming new data with
    [`umap_transform`](https://jlmelville.github.io/uwot/reference/umap_transform.md).

  - `epsilon` Controls the degree of the back-tracking when traversing
    the search graph. Setting this to `0.0` will do a greedy search with
    no back-tracking. A larger value will give more accurate results at
    the cost of a longer computation time. Default is `0.1`. This
    parameter only affects neighbor search when transforming new data
    with
    [`umap_transform`](https://jlmelville.github.io/uwot/reference/umap_transform.md).

  - `max_search_fraction` Specifies the maximum fraction of the search
    graph to traverse. By default, this is set to `1.0`, so the entire
    graph (i.e. all items in `X`) may be visited. You may want to set
    this to a smaller value if you have a very large dataset (in
    conjunction with `epsilon`) to avoid an inefficient exhaustive
    search of the data in `X`. This parameter only affects neighbor
    search when transforming new data with
    [`umap_transform`](https://jlmelville.github.io/uwot/reference/umap_transform.md).

- rng_type:

  The type of random number generator to use during optimization. One
  of:

  - `"pcg"`. Use the PCG random number generator (O'Neill, 2014).

  - `"tausworthe"`. Use the Tausworthe "taus88" generator.

  - `"deterministic"`. Choose a negative sample using the edge index and
    epoch. All draws for an edge in the same epoch select the same
    observation. This can be faster but limits the variety of negative
    samples, especially when the epoch and dataset size share a factor.

  For backwards compatibility, by default this is unset and the choice
  of `pcg_rand` is used (making "pcg" the effective default).

- n_spectral_candidates:

  Number of eigenvectors to request for `init = "spectral"`,
  `"normlaplacian"`, or `"agspectral"` with RSpectra. The count includes
  the trivial eigenvector. The default (`NULL`) requests
  `n_components + 1`, so a 2D embedding requests three. On a graph where
  spectral initialization is slow, try `n_spectral_candidates = 12` for
  a 2D embedding. Extra candidates can improve convergence, but can also
  increase runtime and memory use. Supply a whole number from
  `n_components + 1` to the number of observations. Requesting the
  entire spectrum uses a dense eigensolve. Other initialization methods
  ignore this setting.

- bandwidth_solver:

  How to calibrate the local bandwidths used to weight neighbors. The
  default, `"compatible"`, uses Newton steps to find the first bandwidth
  that bisection would accept. With `"direct"`, the solver can accept a
  Newton step as soon as it meets the same tolerance. This can save time
  but small differences in the weights can change the embedding even
  with a fixed seed. Both methods fall back to bisection when needed.

## Value

A matrix of optimized coordinates, or:

- if `ret_model = TRUE` (or `ret_extra` contains `"model"`), returns a
  list containing extra information that can be used to add new data to
  an existing embedding via
  [`umap_transform`](https://jlmelville.github.io/uwot/reference/umap_transform.md).
  In this case, the coordinates are available in `embedding`. The
  character string `uwot_version` records the version of uwot used to
  fit the model. Older models omit this field. **NOTE**: The remaining
  model contents are internal and may change.

- if `ret_nn = TRUE` (or `ret_extra` contains `"nn"`), returns the
  nearest neighbor data as a list called `nn`. This contains one list
  for each `metric` calculated, itself containing a matrix `idx` with
  the integer ids of the neighbors; and a matrix `dist` with the
  distances. The `nn` list (or a sub-list) can be used as input to the
  `nn_method` parameter.

- if `ret_extra` contains `"fgraph"`, returns the high dimensional fuzzy
  graph as a sparse matrix called `fgraph`, of type
  [dgCMatrix-class](https://rdrr.io/pkg/Matrix/man/dgCMatrix-class.html).

- if `ret_extra` contains `"sigma"`, returns a vector of the smooth knn
  distance normalization terms for each observation as `"sigma"` and a
  vector `"rho"` containing the largest distance to the locally
  connected neighbors of each observation.

- if `ret_extra` contains `"localr"`, returns a vector of the estimated
  local radii, the sum of `"sigma"` and `"rho"`.

The returned list contains the combined data from any combination of
specifying `ret_model`, `ret_nn` and `ret_extra`.

## Details

This function behaves like
[`umap`](https://jlmelville.github.io/uwot/reference/umap.md) except
with some updated defaults that make it behave more like the Python
implementation and which cannot be added to
[`umap`](https://jlmelville.github.io/uwot/reference/umap.md) without
breaking backwards compatibility. In addition:

- Automatic neighbor search can use HNSW or NN-Descent. See `nn_method`
  for the selection order.

- if `batch = TRUE` then the default `n_sgd_threads` is set to the same
  value as `n_threads`.

- if the input data `X` is a sparse matrix, it is interpreted similarly
  to a dense matrix or dataframe, and not as a distance matrix.
  Searching sparse features requires the `rnndescent` package.

## References

Belkin, M., & Niyogi, P. (2002). Laplacian eigenmaps and spectral
techniques for embedding and clustering. In *Advances in neural
information processing systems* (pp. 585-591).
<http://papers.nips.cc/paper/1961-laplacian-eigenmaps-and-spectral-techniques-for-embedding-and-clustering.pdf>

Böhm, J. N., Berens, P., & Kobak, D. (2020). A unifying perspective on
neighbor embeddings along the attraction-repulsion spectrum. *arXiv
preprint* *arXiv:2007.08902*. <https://arxiv.org/abs/2007.08902>

Damrich, S., & Hamprecht, F. A. (2021). On UMAP's true loss function.
*Advances in Neural Information Processing Systems*, *34*.
<https://proceedings.neurips.cc/paper/2021/hash/2de5d16682c3c35007e4e92982f1a2ba-Abstract.html>

Dong, W., Moses, C., & Li, K. (2011, March). Efficient k-nearest
neighbor graph construction for generic similarity measures. In
*Proceedings of the 20th international conference on World Wide Web*
(pp. 577-586). ACM.
[doi:10.1145/1963405.1963487](https://doi.org/10.1145/1963405.1963487) .

Kingma, D. P., & Ba, J. (2014). Adam: A method for stochastic
optimization. *arXiv preprint* *arXiv*:1412.6980.
<https://arxiv.org/abs/1412.6980>

Malkov, Y. A., & Yashunin, D. A. (2018). Efficient and robust
approximate nearest neighbor search using hierarchical navigable small
world graphs. *IEEE transactions on pattern analysis and machine
intelligence*, *42*(4), 824-836.

McInnes, L., Healy, J., & Melville, J. (2018). UMAP: Uniform Manifold
Approximation and Projection for Dimension Reduction *arXiv preprint*
*arXiv*:1802.03426. <https://arxiv.org/abs/1802.03426>

Narayan, A., Berger, B., & Cho, H. (2021). Assessing single-cell
transcriptomic variability through density-preserving data
visualization. *Nature biotechnology*, *39*(6), 765-774.
[doi:10.1038/s41587-020-00801-7](https://doi.org/10.1038/s41587-020-00801-7)

O'Neill, M. E. (2014). *PCG: A family of simple fast space-efficient
statistically good algorithms for random number generation* (Report No.
HMC-CS-2014-0905). Harvey Mudd College.

Tang, J., Liu, J., Zhang, M., & Mei, Q. (2016, April). Visualizing
large-scale and high-dimensional data. In *Proceedings of the 25th
International Conference on World Wide Web* (pp. 287-297). International
World Wide Web Conferences Steering Committee.
<https://arxiv.org/abs/1602.00370>

Van der Maaten, L., & Hinton, G. (2008). Visualizing data using t-SNE.
*Journal of Machine Learning Research*, *9* (2579-2605).
<https://www.jmlr.org/papers/v9/vandermaaten08a.html>

Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). Understanding
How Dimension Reduction Tools Work: An Empirical Approach to Deciphering
t-SNE, UMAP, TriMap, and PaCMAP for Data Visualization. *Journal of
Machine Learning Research*, *22*(201), 1-73.
<https://www.jmlr.org/papers/v22/20-1061.html>

## Examples

``` r

iris30 <- iris[c(1:10, 51:60, 101:110), ]
iris_umap <- umap2(iris30, n_neighbors = 5)
```

#' Dimensionality Reduction with UMAP
#'
#' Carry out dimensionality reduction of a dataset using the Uniform Manifold
#' Approximation and Projection (UMAP) method (McInnes et al., 2018).
#'
#' This function behaves like \code{\link{umap}} except with some updated
#' defaults that make it behave more like the Python implementation and which
#' cannot be added to \code{\link{umap}} without breaking backwards
#' compatibility. In addition:
#'
#' \itemize{
#'  \item Automatic neighbor search can use HNSW or NN-Descent. See
#'  \code{nn_method} for the selection order.
#'  \item if \code{batch = TRUE} then the default \code{n_sgd_threads} is set
#'  to the same value as \code{n_threads}.
#'  \item if the input data \code{X} is a sparse matrix, it is interpreted
#'  similarly to a dense matrix or dataframe, and not as a distance matrix.
#'  Searching sparse features requires the \code{rnndescent} package.
#' }
#'
#' @inheritParams umap
#' @param X Input data. Can be a \code{\link{data.frame}}, \code{\link{matrix}},
#'   \code{\link[stats]{dist}} object or \code{\link[Matrix]{sparseMatrix}}.
#'   Numeric features and distances must be finite.
#'   Matrix and data frames should contain one observation per row. Data frames
#'   will have any non-numeric columns removed, although factor columns will be
#'   used if explicitly included via \code{metric} (see the help for
#'   \code{metric} for details). Sparse matrices must be in the \code{dgCMatrix}
#'   format. To search their features, install \pkg{rnndescent}.
#'   \code{umap2} selects it automatically. For sparse features,
#'   \code{scale = "range"} requires a zero minimum and
#'   \code{scale = "colrange"} requires a zero minimum in each column.
#'   Centering (\code{TRUE}, \code{"Z"} or \code{"maxabs"}) converts the
#'   data to a dense matrix and can use considerable memory. PCA preprocessing
#'   requires dense features. Leave \code{pca = NULL} to keep data sparse.
#'   This restriction does not apply to PCA initialization.
#'   \code{X} can also be \code{NULL} if pre-computed nearest neighbor data is
#'   passed to \code{nn_method}, and \code{init} is not \code{"spca"} or
#'   \code{"pca"}.
#' @param n_epochs Integer number of optimization epochs. The default is 500
#'   for all dataset sizes. Use a negative integer for the
#'   size-dependent default of \code{\link{umap}}.
#'   If \code{n_epochs = 0}, then coordinates determined by \code{"init"} will
#'   be returned.
#' @param n_spectral_candidates Number of eigenvectors to request for
#'   \code{init = "spectral"}, \code{"normlaplacian"}, or \code{"agspectral"}
#'   with RSpectra. The count includes the trivial eigenvector. The default
#'   (\code{NULL}) requests \code{n_components + 1}, so a 2D embedding
#'   requests three. On a graph where spectral initialization is slow, try
#'   \code{n_spectral_candidates = 12} for a 2D embedding. Extra candidates
#'   can improve convergence, but can also increase runtime and memory use.
#'   Supply a whole number from \code{n_components + 1} to the number of
#'   observations. Requesting the entire spectrum uses a dense eigensolve.
#'   Other initialization methods ignore this setting.
#' @param init_sdev Scaling of the initial coordinates, including a user-supplied
#'   matrix. The default, \code{"range"}, scales each axis independently to
#'   the interval [0, 10]. \code{"robust_isotropic"} centers each axis at its
#'   mean and multiplies all axes by the same factor, preserving the shape of
#'   the initial layout. The factor is 10 divided by the geometric mean of the
#'   spans between the 5th and 95th percentiles on each axis. A zero span
#'   counts as 1 in this mean. A numeric value sets the standard deviation of
#'   each axis. Scaling the input may help if the initial coordinates have large
#'   inter-point distances or outliers. This usually results in small gradients
#'   during optimization and very little progress being made to the layout.
#'   Shrinking the initial embedding by rescaling can help under these
#'   circumstances. Scaling the result of \code{init = "pca"} is usually
#'   recommended and \code{init = "spca"} is an alias for \code{init = "pca",
#'   init_sdev = 1e-4} but for the spectral initializations the scaled versions
#'   usually aren't necessary unless you are using a large value of
#'   \code{n_neighbors} (e.g. \code{n_neighbors = 150} or higher).
#' @param nn_method Method for finding nearest neighbors. Options are:
#'   \itemize{
#'     \item \code{"fnn"}. Use exact nearest neighbors via the
#'       \href{https://cran.r-project.org/package=FNN}{FNN} package.
#'     \item \code{"annoy"} Use approximate nearest neighbors via the
#'       \href{https://cran.r-project.org/package=RcppAnnoy}{RcppAnnoy} package.
#'     \item \code{"hnsw"} Use approximate nearest neighbors with the
#'       Hierarchical Navigable Small World (HNSW) method (Malkov and Yashunin,
#'       2018) via the
#'       \href{https://cran.r-project.org/package=RcppHNSW}{RcppHNSW} package.
#'       \code{RcppHNSW} is not a dependency of this package: this option is
#'       only available if you have installed \code{RcppHNSW} yourself. Also,
#'       HNSW only supports the following arguments for \code{metric} and
#'       \code{target_metric}: \code{"euclidean"}, \code{"cosine"} and
#'       \code{"correlation"}.
#'     \item \code{"nndescent"} Use approximate nearest neighbors with the
#'       Nearest Neighbor Descent method (Dong et al., 2011) via the
#'       \href{https://cran.r-project.org/package=rnndescent}{rnndescent}
#'       package. \code{rnndescent} is not a dependency of this package: this
#'       option is only available if you have installed \code{rnndescent}
#'       yourself.
#'    }
#'   With dense features, the default uses HNSW when \pkg{RcppHNSW} is
#'   installed, \code{metric} is a single metric name, and both \code{metric}
#'   and \code{target_metric} are supported by HNSW. Otherwise it uses
#'   NN-Descent if \pkg{rnndescent} is installed. If neither is selected,
#'   it uses FNN for fewer than 4,096 observations when all numeric blocks use
#'   Euclidean distance and no model is requested. Otherwise it uses Annoy.
#'   You may also pass pre-calculated nearest neighbor data to this argument. It
#'   must be one of two formats, either a list consisting of two elements:
#'   \itemize{
#'     \item \code{"idx"}. A \code{n_vertices x n_neighbors} matrix
#'     containing the integer indexes of the nearest neighbors in \code{X}. Each
#'     vertex is considered to be its own nearest neighbor, i.e.
#'     \code{idx[, 1] == 1:n_vertices}.
#'     \item \code{"dist"}. A \code{n_vertices x n_neighbors} matrix
#'     containing the distances of the nearest neighbors.
#'     Each row must have distinct neighbor IDs and finite, non-negative
#'     distances in non-decreasing order. Ties are allowed.
#'     Distances down to \code{-1e-6} are rounded up to zero for compatibility
#'     with older cosine searches.
#'   }
#'   or a sparse distance matrix of type \code{dgCMatrix}, with dimensions
#'   \code{n_vertices x n_vertices}. Distances should be arranged by column,
#'   i.e. a non-zero entry in row \code{j} of the \code{i}th column indicates
#'   that the \code{j}th observation in \code{X} is a nearest neighbor of the
#'   \code{i}th observation with the distance given by the value of that
#'   element.
#'   The \code{n_neighbors} parameter is ignored when using precomputed
#'   nearest neighbor data. If using the sparse distance matrix input, each
#'   column can contain a different number of neighbors.
#' @param ret_model If \code{TRUE}, then return extra data that can be used to
#'   add new data to an existing embedding via \code{\link{umap_transform}}. The
#'   embedded coordinates are returned as the list item \code{embedding}. If
#'   \code{FALSE}, just return the coordinates. This parameter can be used in
#'   conjunction with \code{ret_nn} and \code{ret_extra}. When fitting with
#'   precomputed neighbors, the model records \code{"precomputed"} in
#'   \code{nn_method}. Use \code{ret_nn = TRUE} to retain the training
#'   neighbors in \code{nn}. Supply query-to-training neighbors to
#'   \code{umap_transform} via \code{nn_method}. If \code{metric} includes
#'   factor columns, projection uses only the numeric columns.
#'   FNN cannot return a model. To use the same neighbor backend with and
#'   without a model, select a compatible approximate method in
#'   \code{nn_method}.
#' @param n_sgd_threads Number of threads to use during stochastic gradient
#'   descent. If set to > 1, then be aware that if \code{batch = FALSE}, results
#'   will \emph{not} be reproducible, even if \code{set.seed} is called with a
#'   fixed seed before running. Set to \code{"auto"} to use the same value as
#'   \code{n_threads}. Default is to use only one thread, unless
#'   \code{batch = TRUE} in which case \code{"auto"} used.
#' @return A matrix of optimized coordinates, or:
#'   \itemize{
#'     \item if \code{ret_model = TRUE} (or \code{ret_extra} contains
#'     \code{"model"}), returns a list containing extra information that can be
#'     used to add new data to an existing embedding via
#'     \code{\link{umap_transform}}. In this case, the coordinates are available
#'     in \code{embedding}. The character string \code{uwot_version} records
#'     the version of uwot used to fit the model. Older models omit this field.
#'     \bold{NOTE}: The remaining model contents are internal and may change.
#'     \item if \code{ret_nn = TRUE} (or \code{ret_extra} contains \code{"nn"}),
#'     returns the nearest neighbor data as a list called \code{nn}. This
#'     contains one list for each \code{metric} calculated, itself containing a
#'     matrix \code{idx} with the integer ids of the neighbors; and a matrix
#'     \code{dist} with the distances. The \code{nn} list (or a sub-list) can be
#'     used as input to the \code{nn_method} parameter.
#'     \item if \code{ret_extra} contains \code{"fgraph"}, returns the high
#'     dimensional fuzzy graph as a sparse matrix called \code{fgraph}, of type
#'     \link[Matrix]{dgCMatrix-class}.
#'     \item if \code{ret_extra} contains \code{"sigma"}, returns a vector of the
#'     smooth knn distance normalization terms for each observation as
#'     \code{"sigma"} and a vector \code{"rho"} containing the largest
#'     distance to the locally connected neighbors of each observation.
#'     \item if \code{ret_extra} contains \code{"localr"}, returns a vector of
#'     the estimated local radii, the sum of \code{"sigma"} and \code{"rho"}.
#'   }
#'   The returned list contains the combined data from any combination of
#'   specifying \code{ret_model}, \code{ret_nn} and \code{ret_extra}.
#' @examples
#'
#' iris30 <- iris[c(1:10, 51:60, 101:110), ]
#' iris_umap <- umap2(iris30, n_neighbors = 5)
#'
#' @references
#' Belkin, M., & Niyogi, P. (2002).
#' Laplacian eigenmaps and spectral techniques for embedding and clustering.
#' In \emph{Advances in neural information processing systems}
#' (pp. 585-591).
#' \url{http://papers.nips.cc/paper/1961-laplacian-eigenmaps-and-spectral-techniques-for-embedding-and-clustering.pdf}
#'
#' Böhm, J. N., Berens, P., & Kobak, D. (2020).
#' A unifying perspective on neighbor embeddings along the attraction-repulsion spectrum.
#' \emph{arXiv preprint} \emph{arXiv:2007.08902}.
#' \url{https://arxiv.org/abs/2007.08902}
#'
#' Damrich, S., & Hamprecht, F. A. (2021).
#' On UMAP's true loss function.
#' \emph{Advances in Neural Information Processing Systems}, \emph{34}.
#' \url{https://proceedings.neurips.cc/paper/2021/hash/2de5d16682c3c35007e4e92982f1a2ba-Abstract.html}
#'
#' Dong, W., Moses, C., & Li, K. (2011, March).
#' Efficient k-nearest neighbor graph construction for generic similarity measures.
#' In \emph{Proceedings of the 20th international conference on World Wide Web}
#' (pp. 577-586).
#' ACM.
#' \doi{10.1145/1963405.1963487}.
#'
#' Kingma, D. P., & Ba, J. (2014).
#' Adam: A method for stochastic optimization.
#' \emph{arXiv preprint} \emph{arXiv}:1412.6980.
#' \url{https://arxiv.org/abs/1412.6980}
#'
#' Malkov, Y. A., & Yashunin, D. A. (2018).
#' Efficient and robust approximate nearest neighbor search using hierarchical
#' navigable small world graphs.
#' \emph{IEEE transactions on pattern analysis and machine intelligence}, \emph{42}(4), 824-836.
#'
#' McInnes, L., Healy, J., & Melville, J. (2018).
#' UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction
#' \emph{arXiv preprint} \emph{arXiv}:1802.03426.
#' \url{https://arxiv.org/abs/1802.03426}
#'
#' Narayan, A., Berger, B., & Cho, H. (2021).
#' Assessing single-cell transcriptomic variability through density-preserving data visualization.
#' \emph{Nature biotechnology}, \emph{39}(6), 765-774.
#' \doi{10.1038/s41587-020-00801-7}
#'
#' O'Neill, M. E. (2014).
#' \emph{PCG: A family of simple fast space-efficient statistically good
#' algorithms for random number generation}
#' (Report No. HMC-CS-2014-0905). Harvey Mudd College.
#'
#' Tang, J., Liu, J., Zhang, M., & Mei, Q. (2016, April).
#' Visualizing large-scale and high-dimensional data.
#' In \emph{Proceedings of the 25th International Conference on World Wide Web}
#' (pp. 287-297).
#' International World Wide Web Conferences Steering Committee.
#' \url{https://arxiv.org/abs/1602.00370}
#'
#' Van der Maaten, L., & Hinton, G. (2008).
#' Visualizing data using t-SNE.
#' \emph{Journal of Machine Learning Research}, \emph{9} (2579-2605).
#' \url{https://www.jmlr.org/papers/v9/vandermaaten08a.html}
#'
#' Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021).
#' Understanding How Dimension Reduction Tools Work: An Empirical Approach to Deciphering t-SNE, UMAP, TriMap, and PaCMAP for Data Visualization.
#' \emph{Journal of Machine Learning Research}, \emph{22}(201), 1-73.
#' \url{https://www.jmlr.org/papers/v22/20-1061.html}
#'
#' @export
umap2 <-
  function(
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
    set_op_mix_ratio = 1.0,
    local_connectivity = 1.0,
    bandwidth = 1.0,
    repulsion_strength = 1.0,
    negative_sample_rate = 5.0,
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
  ) {
    if (is.null(nn_method)) {
      if (
        !is_sparse_matrix(X) &&
          is_installed("RcppHNSW") &&
          is.character(metric) &&
          is_ok_hnsw_metric(metric) &&
          is_ok_hnsw_metric(target_metric)
      ) {
        nn_method <- "hnsw"
        tsmessage("Using HNSW for nearest neighbor search")
      }
    }

    if (is.null(nn_method)) {
      if (is_installed("rnndescent")) {
        nn_method <- "nndescent"
        tsmessage("Using NN-Descent for nearest neighbor search")
      }
    }

    if (is.null(n_threads)) {
      n_threads <- default_num_threads()
    }
    if (batch && is_finite_scalar(n_sgd_threads) && n_sgd_threads == 0) {
      n_sgd_threads <- n_threads
    }

    if (is_sparse_matrix(X)) {
      if (!methods::is(X, "dgCMatrix")) {
        stop("sparse X must be a dgCMatrix object")
      }
      if (!is.list(nn_method) && !is_sparse_matrix(nn_method)) {
        if (!is_installed("rnndescent")) {
          stop(
            "nearest neighbor search for sparse matrices requires the ",
            "'rnndescent' package, please install it"
          )
        }
        if (
          !is.null(nn_method) &&
            is.character(nn_method) &&
            nn_method != "nndescent"
        ) {
          stop(
            "nearest neighbor search for sparse matrices only supports ",
            "the 'nndescent' method"
          )
        }
        tsmessage("Using nndescent for nearest neighbor search")
        nn_method <- "nndescent"
      }
    }

    if (is.null(n_epochs)) {
      n_epochs <- 500
    }

    dens_scale <- single_block_dens_scale(dens_scale, metric, nn_method)
    if (
      is_finite_scalar(a) &&
        is_finite_scalar(b) &&
        a == 1 &&
        b == 1 &&
        is.null(dens_scale)
    ) {
      method <- "tumap"
    } else {
      method <- "umap"
    }
    uwot(
      X = X,
      n_neighbors = n_neighbors,
      n_components = n_components,
      metric = metric,
      n_epochs = n_epochs,
      alpha = learning_rate,
      scale = scale,
      init = init,
      n_spectral_candidates = n_spectral_candidates,
      init_sdev = init_sdev,
      spread = spread,
      min_dist = min_dist,
      set_op_mix_ratio = set_op_mix_ratio,
      local_connectivity = local_connectivity,
      bandwidth = bandwidth,
      gamma = repulsion_strength,
      negative_sample_rate = negative_sample_rate,
      a = a,
      b = b,
      nn_method = nn_method,
      n_trees = n_trees,
      search_k = search_k,
      method = method,
      approx_pow = approx_pow,
      n_threads = n_threads,
      n_build_threads = n_build_threads,
      n_sgd_threads = n_sgd_threads,
      grain_size = grain_size,
      y = y,
      target_n_neighbors = target_n_neighbors,
      target_weight = target_weight,
      target_metric = target_metric,
      pca = pca,
      pca_center = pca_center,
      pca_method = pca_method,
      pcg_rand = pcg_rand,
      fast_sgd = fast_sgd,
      ret_model = ret_model || "model" %in% ret_extra,
      ret_nn = ret_nn || "nn" %in% ret_extra,
      ret_fgraph = "fgraph" %in% ret_extra,
      ret_sigma = "sigma" %in% ret_extra,
      ret_localr = "localr" %in% ret_extra,
      batch = batch,
      opt_args = opt_args,
      epoch_callback = epoch_callback,
      binary_edge_weights = binary_edge_weights,
      tmpdir = tmpdir,
      verbose = verbose,
      dens_scale = dens_scale,
      seed = seed,
      nn_args = nn_args,
      sparse_X_is_distance_matrix = FALSE,
      rng_type = rng_type,
      bandwidth_solver = bandwidth_solver
    )
  }

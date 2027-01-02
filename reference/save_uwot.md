# Save or Load a Model

Save a UMAP model to a file or restore it for use with
[`umap_transform`](https://jlmelville.github.io/uwot/reference/umap_transform.md).

## Usage

``` r
save_uwot(model, file, unload = FALSE, verbose = FALSE)
```

## Arguments

- model:

  a UMAP model created by
  [`umap`](https://jlmelville.github.io/uwot/reference/umap.md).

- file:

  name of the file where the model is to be saved or read from.

- unload:

  If `TRUE`, call
  [`unload_uwot`](https://jlmelville.github.io/uwot/reference/unload_uwot.md)
  after saving to release any Annoy indexes and remove the temporary
  working directory. Reload the archive with
  [`load_uwot`](https://jlmelville.github.io/uwot/reference/load_uwot.md)
  before searching those indexes again. HNSW and NN-Descent indexes
  remain available in memory. With the default `FALSE`, pass the
  returned model to
  [`unload_uwot`](https://jlmelville.github.io/uwot/reference/unload_uwot.md)
  when you have finished using it.

- verbose:

  if `TRUE`, log information to the console.

## Value

`model` with one extra item: `mod_dir`, which contains the path to the
working directory. If `unload = FALSE` then this directory still exists
after this function returns, and can be cleaned up with
[`unload_uwot`](https://jlmelville.github.io/uwot/reference/unload_uwot.md).
If you don't care about cleaning up this directory, or `unload = TRUE`,
then you can ignore the return value.

## Details

Only load models from sources you trust. Loading extracts the archive
and restores R objects with
[`readRDS`](https://rdrr.io/r/base/readRDS.html). Using these objects
can run R code. Compressed files can require much more temporary disk
space and memory than the size of the archive suggests.

Models fitted with precomputed neighbors and no search index can be
saved with [`saveRDS`](https://rdrr.io/r/base/readRDS.html) and restored
with [`readRDS`](https://rdrr.io/r/base/readRDS.html). Supply query
neighbors to
[`umap_transform`](https://jlmelville.github.io/uwot/reference/umap_transform.md)
after restoring.

If any model file (such as a neighbor index) is 8 GiB or larger, saving
and loading the archive requires GNU tar or bsdtar. uwot looks for these
tools on the system, including the tar supplied with Windows.

## See also

[`load_uwot`](https://jlmelville.github.io/uwot/reference/load_uwot.md),
[`unload_uwot`](https://jlmelville.github.io/uwot/reference/unload_uwot.md)

## Examples

``` r
iris_train <- iris[c(1:10, 51:60), ]
iris_test <- iris[100:110, ]

# Fit a model with an Annoy index
model <- umap(iris_train,
  nn_method = "annoy", ret_model = TRUE, n_epochs = 20
)

# Saving creates a temporary working directory
model_file <- tempfile("iris_umap")
model <- save_uwot(model, file = model_file)

# The model can continue to be used
test_embedding <- umap_transform(iris_test, model)

# Release the Annoy index and clean up the working directory
unload_uwot(model)

# The Annoy index is unloaded, so this search would fail.
# test_embedding2 <- umap_transform(iris_test, model)

# Loading the model creates a new working directory
model2 <- load_uwot(file = model_file)
test_embedding2 <- umap_transform(iris_test, model2)

# Unload and clean up the loaded model temp directory
unload_uwot(model2)

# clean up the model file
unlink(model_file)

# Save and release the Annoy index in one step
model3 <- umap(iris_train,
  nn_method = "annoy", ret_model = TRUE, n_epochs = 20
)
model_file3 <- tempfile("iris_umap")
model3 <- save_uwot(model3, file = model_file3, unload = TRUE)
unlink(model_file3)
```

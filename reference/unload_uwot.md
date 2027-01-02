# Unload a Model

Release any memory-mapped Annoy indexes and, by default, remove the
temporary working directory created by
[`save_uwot`](https://jlmelville.github.io/uwot/reference/save_uwot.md)
or
[`load_uwot`](https://jlmelville.github.io/uwot/reference/load_uwot.md).
Save the model before unloading if you want to search its Annoy indexes
again. You can then reload the saved archive with
[`load_uwot`](https://jlmelville.github.io/uwot/reference/load_uwot.md).

## Usage

``` r
unload_uwot(model, cleanup = TRUE, verbose = FALSE)
```

## Arguments

- model:

  A fitted UMAP model.

- cleanup:

  if `TRUE`, attempt to delete the temporary working directory that was
  used in either the save or load of the model.

- verbose:

  if `TRUE`, log information to the console.

## Value

`NULL`, invisibly.

## Details

HNSW and NN-Descent indexes stay in memory, so you can continue to use
those models with
[`umap_transform`](https://jlmelville.github.io/uwot/reference/umap_transform.md).

## See also

[`save_uwot`](https://jlmelville.github.io/uwot/reference/save_uwot.md),
[`load_uwot`](https://jlmelville.github.io/uwot/reference/load_uwot.md)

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

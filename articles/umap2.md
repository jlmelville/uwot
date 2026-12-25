# umap2

`umap2` is a new function that works a lot like `umap`, but updates some
defaults to make it easier to use, and to bring it a bit more in line
with the Python UMAP implementation. The main differences are the
following defaults:

- `min_dist = 0.1` (and used to be `0.01`) It should always have had
  this value, I just messed up when I initially attempted to reproduce
  the default parameters from the Python UMAP package.
- `init_sdev = "range"`. This scales the input coordinates between 0-10.
  I am pretty sure that this was introduced in the Python UMAP package
  after I wrote `uwot`, but we might as well follow suit.
- `n_epochs = 500`. For more than 10,000 observations,
  [`umap()`](https://jlmelville.github.io/uwot/reference/umap.md)
  defaults to 200 epochs. The batch optimizer in
  [`umap2()`](https://jlmelville.github.io/uwot/reference/umap2.md)
  often needs more epochs.
- `batch = TRUE`. By default
  [`umap2()`](https://jlmelville.github.io/uwot/reference/umap2.md) uses
  Adam and updates coordinates at the end of each epoch. It uses
  `n_threads` layout workers unless you specify `n_sgd_threads`. For a
  fixed graph, initialization and seed, you can repeat the layout across
  thread counts on the same installation.
- For dense data and a supported metric,
  [`umap2()`](https://jlmelville.github.io/uwot/reference/umap2.md)
  tries HNSW if [RcppHNSW](https://cran.r-project.org/package=RcppHNSW)
  is installed, then NN-Descent if
  [rnndescent](https://cran.r-project.org/package=rnndescent) is
  installed. Otherwise it falls back to the search choices in
  [`umap()`](https://jlmelville.github.io/uwot/reference/umap.md).
  Building an index in parallel can change the neighbors even with a
  fixed seed. To keep them fixed, [reuse the
  neighbors](https://jlmelville.github.io/uwot/articles/reproducibility.md)
  in each fit.
- If you use `rnndescent` for neighbors (whether because you have it
  installed and don’t have `RcppHNSW` installed or because you have
  specified it with `nn_method = "nndescent"`), then you can use sparse
  matrices (of class `dgCMatrix`) as input (i.e. the `X` parameter). In
  `umap` sparse matrix input is assumed to be a sparse distance matrix.
  As a result you *cannot* use sparse distance matrices as input to
  `umap2` but I very much doubt if anyone was using that feature, so
  this is a good trade-off.
- If you set `a = 1, b = 1` (and you don’t specify `dens_scale`), then
  the faster `tumap` gradient will be used.

These are not big changes so don’t expect large differences in behavior,
but I do strongly recommend installing (and loading) `RcppHNSW` and
`rnndescent`. I’ll use the MNIST digits for a comparison. Use the
`snedata` package from github for this:

``` r

# install.packages("pak")
pak::pkg_install("jlmelville/snedata")

# or
# install.packages("devtools")
# devtools::install_github("jlmelville/snedata")
```

``` r

mnist <- snedata::download_mnist()
```

Now let’s run `umap` and `umap2` on the MNIST data using their defaults.

``` r

library(uwot)

set.seed(42)
mnist_umap <- umap(mnist)
```

Install `RcppHNSW` and `rnndescent` if you haven’t already.

``` r

install.packages(c("RcppHNSW", "rnndescent"))
```

With these libraries installed `umap2` will use `RcppHNSW` by default.

``` r

library(RcppHNSW)
library(rnndescent)

set.seed(42)
mnist_umap2 <- umap2(mnist)
```

``` r

#install.packages(c("ggplot2", "Polychrome"))
library(ggplot2)
library(Polychrome)

set.seed(42)
palette <- as.vector(Polychrome::createPalette(
  length(levels(mnist$Label)) + 2,
  seedcolors = c("#ffffff", "#000000"),
  range = c(10, 90)
)[-(1:2)])
```

``` r

ggplot(
  data.frame(mnist_umap, Digit = mnist$Label),
  aes(x = X1, y = X2, color = Digit)
) +
  geom_point(alpha = 0.1, size = 0.5) +
  scale_color_manual(values = palette) +
  theme_minimal() +
  labs(
    title = "MNIST with uwot::umap",
    x = "",
    y = "",
    color = "Digit"
  ) +
  theme(legend.position = "right") +
  guides(color = guide_legend(override.aes = list(size = 5, alpha = 1)))
```

![umap on MNIST](img/umap2/umap.png)

umap on MNIST

``` r

ggplot(
  data.frame(mnist_umap2, Digit = mnist$Label),
  aes(x = X1, y = X2, color = Digit)
) +
  geom_point(alpha = 0.5, size = 1.0) +
  scale_color_manual(values = palette) +
  theme_minimal() +
  labs(
    title = "MNIST with uwot::umap2",
    x = "",
    y = "",
    color = "Digit"
  ) +
  theme(legend.position = "right") +
  guides(color = guide_legend(override.aes = list(size = 5, alpha = 1)))
```

![umap2 on MNIST](img/umap2/umap2.png)

umap2 on MNIST

The biggest difference is that the clusters are somewhat larger and
closer together. This is due to the increase in `min_dist`. If you
re-run with `min_dist = 0.01` you will get a plot that is very similar
to the `umap` plot.

``` r

set.seed(42)
mnist_umap2 <- umap2(mnist, min_dist = 0.01)
```

I will spare you the ggplot2 incantation and go straight to the image:

![umap2 on MNIST](img/umap2/umap2_md001.png)

umap2 on MNIST

So there’s not much difference in whether you use `umap2` or `umap`. In
general, RcppHNSW and rnndescent can find nearest neighbors at a given
level of quality a bit faster than Annoy does and even if you deviate
from the default settings, you probably have less to type with `umap2`
than `umap`.

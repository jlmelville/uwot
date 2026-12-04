# Maintainer checks

Run these commands from the package root. The R checks use Air 0.13.0 and lintr 3.4.0.
Air handles layout. Lintr checks correctness, allowing qualified Matrix calls and duplicate metric
names in lists. R CMD check supplies package-level usage diagnostics.

```sh
air format . --check
Rscript --vanilla tools/lint.R
python3 ~/.agents/skills/r-docs-pkgdown/scripts/format-rmd.py --check vignettes
```

Use `tools/native-quality.sh` on Linux with the package's LinkingTo dependencies installed,
GCC, Clang with libc++, clang-format 21.1.8 and clang-tidy. It compiles every installed header
independently, links two translation units that include all headers, and checks handwritten
translation units. It exercises worker exceptions with each C++ runtime and with both loaded. Set
`CLANGXX`, `CLANG_FORMAT` or `CLANG_TIDY` to select versioned executables. CI uses LLVM 21.

Run `Rscript --vanilla tools/check-batch.R` to compare the batch worker with
edge-by-edge accumulation on the same compiler. It checks gradients and Adam
coordinates after each epoch at one and four threads, and checks interpolation
and direct evaluation at the lookup table boundaries. It uses the package's
Rcpp and dqrng build dependencies.

## Valgrind

Build in a scratch directory and install the resulting tarball in a fresh library. This makes
the smoke test print and verify the path of the package it loads. The check covers an Annoy fit,
model persistence, projection and unloading. Run the full package check for examples, tests
and vignette code.

```sh
repo=$(pwd)
work=$(mktemp -d)
mkdir "$work/lib"
cd "$work"
R CMD build "$repo"
R CMD INSTALL --library="$work/lib" uwot_*.tar.gz
R_LIBS="$work/lib" R -d 'valgrind --tool=memcheck --leak-check=full --errors-for-leak-kinds=definite --error-exitcode=99' \
  --vanilla --slave -f "$repo/tools/valgrind-smoke.R" --args "$work/lib"
R CMD check --no-manual --use-valgrind uwot_*.tar.gz
```

Read Valgrind's error summaries as well as the R check result. The GitHub Actions R-hub workflow
runs weekly Clang and GCC checks and accepts the broader compiler, sanitizer, Valgrind, LTO and
rchk matrix on manual dispatch.

## Performance experiments

The MNIST and Fashion-MNIST experiment log includes timings, peak memory,
neighborhood scores, prototypes and rerun commands.
[UMAP 0.6 experiments](experiments/umap-0.6/README.md).

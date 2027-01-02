# Maintainer checks

Run these commands from the package root. The R checks use Air 0.13.0 and lintr 3.4.0.
Air handles layout. Lintr checks correctness, allowing qualified Matrix calls and duplicate metric
names in lists. R CMD check supplies package-level usage diagnostics.

```sh
air format . --check
Rscript --vanilla tools/lint.R
```

To check the R code in the vignettes, use the same public formatter and
SHA-256 checksum as the [lint workflow](../.github/workflows/lint.yaml).
The formatter requires Python 3 and Air.

```sh
(
  set -e
  formatter=$(mktemp)
  trap 'rm -f "$formatter"' EXIT
  curl --fail --location --silent --show-error \
    https://raw.githubusercontent.com/jlmelville/codex-workflows/8ffc90f0809991b57583e3de9ed6c6ae4aa78951/skills/r-docs-pkgdown/scripts/format-rmd.py \
    --output "$formatter"
  printf '%s  %s\n' \
    '00c73ad230c66fed808450ea536a9eb77565b6757757273ebead13eb56cb804f' \
    "$formatter" | shasum -a 256 --check --quiet
  python3 "$formatter" --check vignettes
)
```

Use `tools/native-quality.sh` on Linux with the package's LinkingTo dependencies installed,
GCC, Clang with libc++, clang-format 21.1.8 and clang-tidy. It compiles every installed header
independently, links two translation units that include all headers, and checks handwritten
translation units. A separate libc++ pass checks public and private headers and handwritten
sources with `_LIBCPP_REMOVE_TRANSITIVE_INCLUDES`. The script exercises worker exceptions with
each C++ runtime and with both loaded. Set `CLANGXX`, `CLANG_FORMAT` or `CLANG_TIDY` to select
versioned executables. CI uses LLVM 21.

Run `Rscript --vanilla tools/check-batch.R` to compare the batch worker with
edge-by-edge accumulation in fitting and fixed-reference projection. It disables
floating-point contraction for this comparison so both loops round products the
same way. It checks gradients and Adam coordinates byte for byte after each epoch
at one and four threads, plus interpolation and direct evaluation at the lookup
table boundaries. It also checks first-draw coverage after seeding Tausworthe
streams for individual rows and edge ranges. Package tests check thread
agreement under normal build flags.

Run `Rscript --vanilla tools/check-interrupts.R` on Unix with **callr** and the
installed build of uwot on the library path. It interrupts child processes during
fitting and projection on either side of the optimizer's 65,536-edge polling
threshold. Each call should signal an R interrupt.

## ThreadSanitizer

This standalone probe exercises parallel in-place fitting, projection and a
batch control on a graph with overlapping edges. All three modes should exit
cleanly. The fitting probe checks for lost additions. Projection checks the
fixed reference and exact agreement with serial updates under deterministic
sampling.

```sh
clang++ -std=c++17 -Iinst/include -g -O1 -pthread -ffp-contract=off -fsanitize=thread \
  tools/check-sgd-race.cpp -o /tmp/uwot-sgd
TSAN_OPTIONS=halt_on_error=1 /tmp/uwot-sgd batch
TSAN_OPTIONS=halt_on_error=1 /tmp/uwot-sgd fit
TSAN_OPTIONS=halt_on_error=1 /tmp/uwot-sgd project
```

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

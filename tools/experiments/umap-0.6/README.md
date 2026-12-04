# uwot experiments from the Python UMAP 0.6 series

## 2026-12-03 · Apple M2, 8 GiB

Of the four coefficient methods, looking up both attraction and repulsion
gave the fastest layouts on the two 70,000-point graphs with both uniform
random and spectral initialization.
Adding attraction saved 13–15% against repulsion-only lookup with random
starts and 14–17% with spectral starts. The combined lookup beat
`approx_pow` for every seed. Sections 4 and 5 report the paired comparisons.
Batch RNG reseeding accounted for only 4–6% of layout time. On the same
saved neighbors, the fused sparse union in section 6 cut complete graph-build
time by 55–56% and peak RSS by 111–121 MiB against the cached-transpose version.
With exact powers, source-local accumulation cut median paired layout time
by 35–40% in 2D, 24–29% in 3D and 22–29% in 10D. All paired embeddings
matched byte-for-byte (sections 7 and 8).
Combining the 2D loop with both lookups saved 74% at one thread and 66–67%
at four threads against generic exact powers. The combined method was fastest
in all 12 seed-matched blocks (section 9).
The combination also won all 24 wider comparisons, saving 45–55% in 3D and
51–59% in 10D (section 10).
With spectral starts the combined method was fastest in every block at all
three dimensions, with median paired savings within 1.2 percentage points
of the uniform-start results (section 11).
In a full 2D `umap2()` fit from saved MNIST neighbors, local accumulation
saved 33% with exact powers and 63% with both lookups (section 12).

On Kang single-cell data at `min_dist = 0.5`, coefficient lookup saved 47.7%
of layout time. The largest paired loss in recall or triplet agreement was
0.091 percentage points (section 15).

Sections 1–12 used private prototypes. Sections 13–15 test the package implementation.
The prototype C++ patch applies to uwot
`31a909a2a2fcb38d1ddd29c69096a645e2f782e6`. The Python inspiration was a
lookup for a smoothly limited radial force and subsequent Adam performance
work. The lookup experiments use uwot’s existing coordinate clipping,
negative sampling and Adam settings. The repulsion-only control uses exact
attraction. [Python radial lookup](https://github.com/lmcinnes/umap/pull/1356)
and [Adam performance work](https://github.com/lmcinnes/umap/pull/1365).

### 1. Repulsive coefficient lookup

Median of three seeds. Recall and label agreement are percentages. Peak RSS is
the high-water mark of a fresh R process during the layout experiment.

| Graph | Coefficients | Layout (s) | Peak RSS (MiB) | Recall@5 | Recall@15 | Label agreement@15 |
|---|---|---:|---:|---:|---:|---:|
| MNIST | Exact | 3.196 | 350.56 | 10.58 | 15.01 | 94.75 |
| MNIST | Existing `approx_pow` | 2.349 | 350.64 | 10.47 | 15.02 | 94.79 |
| MNIST | Repulsion lookup | 2.449 | 350.69 | 10.42 | 14.95 | 94.81 |
| Fashion-MNIST | Exact | 3.338 | 359.44 | 10.95 | 16.13 | 73.66 |
| Fashion-MNIST | Existing `approx_pow` | 2.579 | 359.50 | 10.52 | 15.87 | 74.10 |
| Fashion-MNIST | Repulsion lookup | 2.619 | 359.44 | 10.62 | 16.05 | 74.08 |

The screening threshold was a 10% median paired time saving against exact on
each graph. Median paired savings were **0.750 s (23.4%) on MNIST** and
**0.719 s (21.5%) on Fashion-MNIST**. Against `approx_pow`, lookup took
0.100 s and 0.040 s longer by median paired difference. Run order rotated,
and lookup beat `approx_pow` in one of three pairs on each graph. This
comparison gives no reason to choose lookup over `approx_pow` for speed alone.
[MNIST runs](results/2026-12-03-m2/mnist.csv) and
[Fashion-MNIST runs](results/2026-12-03-m2/fashion.csv).

The table occupies 79,876 bytes (78 KiB). The process-level medians were within
0.2 MiB of exact on both graphs, below the observed variation. The table has
512 linear intervals per octave of squared distance over [2⁻²³, 2¹⁶), with
direct arithmetic outside. The existing `approx_pow` approximates powers in
both attraction and repulsion. For the measured curve, the largest sampled
relative repulsive-coefficient errors were **0.000262%** for lookup and
**5.66%** for `approx_pow`. The probe tested 159,744 squared distances,
including table knots and seven interior points per interval, plus fallback
checks. These are sampled errors for this curve. [Coefficient probe](check-coefficients.cpp).

Lookup passed the preliminary quality screen of at most one percentage point
of loss on each paired metric. Its largest loss against exact was 0.42 points
on Fashion-MNIST recall@5. Three seeds with one initialization per graph
support a screening decision. Global organization and other curve parameters
remain open. Embeddings differed from exact on all seeds. A pristine build
reproduced the experimental build’s exact and approximate MNIST embeddings
byte-for-byte for seed 41. Lookup reproduced its four-thread embedding with
one thread on that seed.

### 2. Serial batch RNG preparation

Separate diagnostic fits timed the actual `rng_factory.reseed()` call on the
main thread each epoch. The table uses medians for MNIST, 200 epochs, three
seeds, four workers, exact coefficients. The percentage is the median of the
three per-run fractions. Seed array sizes follow directly from the factory
types and 70,000 vertices. [Per-seed profile](results/2026-12-03-m2/reseed.csv).

| Batch generator | Public layout (s) | Reseeding (s) | Share of layout | Seed array | Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| PCG | 3.199 | 0.129 | 4.0% | 0.53 MiB | 350.77 |
| Tausworthe | 3.475 | 0.192 | 5.5% | 1.60 MiB | 350.67 |

Even eliminating all reseed work would recover only about 0.13–0.19 s here,
before paying for a replacement. Both fell below the 10% threshold set for
investigating a stream change. The three instrumented PCG embeddings matched
their uninstrumented controls byte-for-byte. This profile covers filling the
seed arrays. Constructing each vertex’s generator and drawing its negatives
happen elsewhere. Revisit if increasing the worker count makes serial setup
a materially larger share of elapsed time.

### 3. Fuzzy graph symmetrization

The current default fuzzy union computes the transpose twice. We tested caching
the first transpose with the same Matrix arithmetic. Six fresh-process pairs
per graph alternated which variant ran first. A separate six-pair profile
timed the union inside the public call. The input was the saved neighbor list.

| Graph | Median public graph build, current → cached (s) | Median paired saving (s) | Peak RSS, current → cached (MiB) | Median paired RSS saving |
|---|---:|---:|---:|---:|
| MNIST | 0.451 → 0.431 | 0.009 | 437.13 → 431.25 | 5.92 MiB |
| Fashion-MNIST | 0.433 → 0.423 | 0.011 | 433.22 → 422.90 | 10.34 MiB |

The uninstrumented graph-build saving varied from −0.082 to +0.064 s on
MNIST and −0.005 to +0.068 s on Fashion-MNIST. All 12 pairs used less peak
memory with the cached transpose. The serialized graph matched in every pair,
and each dataset’s final graph was identical to the one used for layout.
Only the ordinary `set_op_mix_ratio = 1` path was exercised.
[MNIST graph builds](results/2026-12-03-m2/graph-mnist-direct.csv) and
[Fashion-MNIST graph builds](results/2026-12-03-m2/graph-fashion-direct.csv).

The original union occupied about 71% of the public graph-build time in both
profiles. Caching the transpose saved 0.048 s and 0.045 s inside the union
by median paired difference. Only a small fraction of that saving showed up
consistently in complete builds. The internal timer and process RSS cannot
attribute the difference to a specific allocation or garbage collection.
[MNIST union profiles](results/2026-12-03-m2/graph-mnist.csv) and
[Fashion-MNIST union profiles](results/2026-12-03-m2/graph-fashion.csv).

### 4. Attraction and repulsion lookup

Adding a second table for attraction produced the fastest public layout on
each graph for each of the three seeds. It saved **0.331 s (13.4%) on MNIST**
and **0.392 s (15.0%) on Fashion-MNIST** against repulsion-only lookup by
median paired difference. It also beat `approx_pow` in all six pairs.

All four variants ran in the same freshly compiled benchmark build. They used
the original serialized graph, starting coordinates and evaluation vertices
for each dataset, seeds 41–43, four threads and 200 epochs. Run order varied
by seed and reversed between datasets. The machine stayed on AC power, with
one-minute load averages of 2.05, 2.89 and 3.52 at the start, dataset boundary
and finish. The table shows per-method medians, with quality in percent.
[MNIST runs](results/2026-12-03-m2/attraction-mnist.csv) and
[Fashion-MNIST runs](results/2026-12-03-m2/attraction-fashion.csv).

| Graph | Coefficients | Layout (s) | Peak RSS (MiB) | Recall@5 | Recall@15 | Label agreement@15 |
|---|---|---:|---:|---:|---:|---:|
| MNIST | Exact | 3.198 | 351.09 | 10.58 | 15.01 | 94.75 |
| MNIST | Existing `approx_pow` | 2.441 | 351.09 | 10.47 | 15.02 | 94.79 |
| MNIST | Repulsion lookup | 2.472 | 350.92 | 10.42 | 14.95 | 94.81 |
| MNIST | Attraction + repulsion lookup | 2.141 | 351.00 | 10.52 | 14.96 | 94.80 |
| Fashion-MNIST | Exact | 3.472 | 359.67 | 10.95 | 16.13 | 73.66 |
| Fashion-MNIST | Existing `approx_pow` | 2.477 | 359.67 | 10.52 | 15.87 | 74.10 |
| Fashion-MNIST | Repulsion lookup | 2.621 | 359.66 | 10.62 | 16.05 | 74.08 |
| Fashion-MNIST | Attraction + repulsion lookup | 2.287 | 359.78 | 10.75 | 16.21 | 74.19 |

| Graph | Paired saving vs exact | Paired saving vs `approx_pow` | Paired saving vs repulsion-only |
|---|---:|---:|---:|
| MNIST | 1.013 s (32.3%) | 0.257 s (10.8%) | 0.331 s (13.4%) |
| Fashion-MNIST | 1.235 s (35.1%) | 0.198 s (8.0%) | 0.392 s (15.0%) |

The attraction table adds 79,876 bytes and uses the same grid and direct
fallback as the repulsion table. The two tables occupy 156 KiB in total.
The median paired increase in process peak RSS over repulsion-only lookup was
0.09 MiB on MNIST and 0.12 MiB on Fashion-MNIST.

The largest paired loss across the three quality metrics against exact was
**0.52 percentage points**, on MNIST recall@5 for seed 41. Against repulsion-only
lookup it was 0.42 points (the same run and metric). Against `approx_pow` it
was 0.70 points (Fashion-MNIST label agreement, seed 42). Each comparison
fell within the original one-point quality screen. All 18 control embeddings
and their scores reproduced the first experiment exactly. For MNIST seed 41,
the two-table embedding also matched byte-for-byte with one and four threads.

At the benchmark curve (`min_dist = 0.01`), the largest sampled relative
attraction error was 0.000106% with lookup and 5.30% with `approx_pow`.
At `min_dist = 0.1`, a coefficient-only check gave 0.000109% and 5.69%,
respectively. The combined lookup reproduced every sampled repulsion
coefficient from the repulsion-only variant on both curves. These results
support using the two-table prototype for further layout comparisons.
These runs used one fixed random start per graph.
[Coefficient probe](check-coefficients.cpp).

### 5. Four-way comparison from fixed spectral coordinates

Attraction + repulsion lookup was fastest on every seed with spectral
initialization. Median paired savings over repulsion-only lookup were
**0.329 s (13.6%) on MNIST** and **0.475 s (17.1%) on Fashion-MNIST**.
Both datasets passed the original one-percentage-point quality screen.

The 24 fits used the binary, graphs, neighborhood queries, 200 epochs, four
threads, layout seeds 41–43 and method order from section 4. For each graph,
one fresh R process ran `optimize_graph_layout(init = "spectral", n_epochs = 0)`
with seed 8101. Both graphs were connected and used the normalized Laplacian
with RSpectra 0.16-2, followed by uwot’s usual scaling and jitter. Every fit
read the same saved graph and 70,000 × 2 coordinate matrix for its dataset.
Independent setup runs reproduced both input bundles byte-for-byte. The
`input_md5` column in the raw CSVs identifies the bundle for each fit.
[MNIST fits](results/2026-12-03-m2/spectral-mnist.csv) and
[Fashion-MNIST fits](results/2026-12-03-m2/spectral-fashion.csv).

| Graph | Spectral initialization (s), once | Setup process peak RSS (MiB) | Graph and coordinates MD5 |
|---|---:|---:|---|
| MNIST | 0.812 | 332.92 | `b74078dad12401824ef16446eac00fe6` |
| Fashion-MNIST | 1.112 | 350.98 | `b7ad79b9085e8ba9636a71f6b94a9031` |

Initialization timing covers the public zero-epoch call. Setup peak RSS also
includes loading and serializing the bundle. The layout table gives medians
across three fresh fit processes per method, with quality in percent. The
machine stayed on AC power, with one-minute load averages of 2.31, 3.03 and
3.98 at the start, dataset boundary and finish.

| Graph | Coefficients | Layout (s) | Peak RSS (MiB) | Recall@5 | Recall@15 | Label agreement@15 |
|---|---|---:|---:|---:|---:|---:|
| MNIST | Exact | 3.156 | 351.17 | 9.79 | 13.85 | 94.74 |
| MNIST | Existing `approx_pow` | 2.336 | 351.20 | 9.86 | 13.83 | 94.78 |
| MNIST | Repulsion lookup | 2.412 | 351.17 | 9.76 | 13.85 | 94.71 |
| MNIST | Attraction + repulsion lookup | 2.083 | 351.06 | 9.80 | 13.85 | 94.72 |
| Fashion-MNIST | Exact | 3.327 | 359.91 | 10.59 | 15.41 | 73.25 |
| Fashion-MNIST | Existing `approx_pow` | 2.752 | 359.70 | 10.53 | 15.40 | 73.39 |
| Fashion-MNIST | Repulsion lookup | 2.696 | 359.70 | 10.47 | 15.39 | 73.28 |
| Fashion-MNIST | Attraction + repulsion lookup | 2.189 | 359.70 | 10.51 | 15.44 | 73.26 |

| Graph | Paired saving vs exact | Paired saving vs `approx_pow` | Paired saving vs repulsion-only |
|---|---:|---:|---:|
| MNIST | 1.098 s (34.8%) | 0.238 s (10.2%) | 0.329 s (13.6%) |
| Fashion-MNIST | 1.192 s (34.2%) | 0.563 s (20.5%) | 0.475 s (17.1%) |

The combined lookup’s median paired peak RSS difference from repulsion-only
was −0.01 MiB on MNIST and 0.00 MiB on Fashion-MNIST. Across the three
quality metrics its largest paired loss against exact was 0.08 percentage
points (Fashion-MNIST recall@5, seed 42). Its largest loss against any of the
three controls was 0.16 points (Fashion-MNIST label agreement, seed 41,
compared with `approx_pow`).

The choice of start had a larger effect on neighborhood recall than the
choice of coefficient calculation in these runs. For the combined lookup,
median paired recall@15 was 1.12 percentage points lower on MNIST and 0.76
points lower on Fashion-MNIST with the spectral start than with the earlier
random start. This compares one fixed start of each kind on each graph.

### 6. Fused sparse union

The fused union reduced complete graph-build time and peak memory in every
block on both 70,000-point datasets. Against the cached transpose, the median
paired savings were **239.0 ms and 120.7 MiB on MNIST** and **232.5 ms and
110.9 MiB on Fashion-MNIST**. The graphs matched exactly.

| Graph | Union implementation | Full build (ms) | Peak RSS (MiB) |
|---|---|---:|---:|
| MNIST | Current | 446.0 | 437.4 |
| MNIST | Cached transpose | 429.5 | 431.5 |
| MNIST | Fused | 191.0 | 310.8 |
| Fashion-MNIST | Current | 445.5 | 433.4 |
| Fashion-MNIST | Cached transpose | 428.5 | 423.2 |
| Fashion-MNIST | Fused | 194.5 | 312.4 |

Each cell above is a median of six fresh R processes. All three implementations
ran in each block, with each of the six possible orders used once per dataset.
The paired savings below subtract each fused run from the control in the
same block. [MNIST builds](results/2026-12-03-m2/fused-mnist.csv) and
[Fashion-MNIST builds](results/2026-12-03-m2/fused-fashion.csv).

| Graph | Control | Build time saved (ms) | Time reduction | Peak RSS saved (MiB) |
|---|---|---:|---:|---:|
| MNIST | Current | 252.5 | 57.6% | 126.7 |
| MNIST | Cached transpose | 239.0 | 55.6% | 120.7 |
| Fashion-MNIST | Current | 251.0 | 55.4% | 121.1 |
| Fashion-MNIST | Cached transpose | 232.5 | 55.0% | 110.9 |

**What was timed.** Each child warmed up its implementation on iris, loaded
the same saved 16-column neighbor list as section 3, and ran a GC. The timer
covered the complete public `similarity_graph()` call with four graph workers
and the default union (`set_op_mix_ratio = 1`). This includes directed affinity
construction, transpose, result allocation and assembly. The OS child peak
RSS also covers R startup, warmup, neighbor loading and result serialization.
Nearest-neighbor search and disk reads of the saved neighbors were outside
the timer. All builds ran sequentially on the M2 on AC power.

**What changed.** The prototype computes `Matrix::t(X)` once, then merges
the sorted row indices of corresponding columns of the two matrices. One
pass counts nonzero output memberships so the result slots can be allocated
at their final sizes. A second pass writes the row indices and values directly.
This removes the temporary sparse product, sum and difference matrices from
the union. The merge is serial. The new translation unit uses
`-ffp-contract=off` to preserve Matrix’s separate floating-point operations
for the product, subtraction and weighted mixture. [C++ prototype](fused_union.cpp).

**Graph equality.** All 18 outputs for each dataset had the same serialized
digest as the earlier graph in section 3. The retained current, cached and
fused outputs also matched byte-for-byte. MNIST had 1,552,888 stored
memberships and Fashion-MNIST had 1,701,768. Outside the timings, the fused
and current unions also returned identical valid `dgCMatrix` objects for
both full directed affinity matrices at mix ratios 0, 0.35 and 1. The checks
cover dimensions, column pointers, ordered row indices, double values and
metadata. Small fixtures exercised one-sided and reciprocal edges, a diagonal,
explicit zeros, underflow and empty columns. [Equality checks](check-union.R).

The result supports integrating the fused implementation for ordinary
`dgCMatrix` membership graphs. The timing evidence covers Apple silicon and
the default full-union setting.

### 7. Source-local 2D batch Adam accumulation

The 2D loop reduced full layout time in **all 12 seed-matched pairs** on the
Apple M2. The median saving was about four seconds at one thread and a little
over one second at four threads. Individual time reductions spanned
34.3–40.5%. Each row gives medians over three PCG seeds. The saving and
percentage are calculated within seed before taking the median.

| Graph | Threads | Generic layout (s) | 2D layout (s) | Paired time saved | Generic peak RSS (MiB) | 2D peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| MNIST | 1 | 9.899 | 5.993 | 3.916 s (39.5%) | 352.16 | 352.12 |
| MNIST | 4 | 3.146 | 2.034 | 1.110 s (35.4%) | 352.02 | 351.97 |
| Fashion-MNIST | 1 | 10.433 | 6.286 | 4.130 s (39.7%) | 360.62 | 360.80 |
| Fashion-MNIST | 4 | 3.449 | 2.140 | 1.306 s (37.2%) | 360.73 | 360.77 |

Peak memory was similar, with the 2D loop ranging from 1.11 MiB lower to
0.45 MiB higher across individual pairs. The uncompressed embeddings matched
byte-for-byte between loops at each thread count and between one and four
threads for all six dataset/seed combinations. All 24 runs also reproduced
their earlier exact-power embedding digest and all three neighborhood scores
from section 4. Raw runs for [MNIST, one thread](results/2026-12-03-m2/adam-mnist-1.csv),
[MNIST, four threads](results/2026-12-03-m2/adam-mnist-4.csv),
[Fashion-MNIST, one thread](results/2026-12-03-m2/adam-fashion-1.csv) and
[Fashion-MNIST, four threads](results/2026-12-03-m2/adam-fashion-4.csv).

The generic batch loop adds each sampled edge's contribution directly to the
gradient array. The 2D loop loads each source vertex's x and y once, keeps its
two gradient sums in local floats, and writes both sums when it finishes that
source. It uses the same edge order, negative samples, exact powers, clipping,
and end-of-epoch Adam update. Both routines share the same binary and thread
scheduler. [2D loop](batch_2d.h) and [benchmark dispatch](accumulation.patch).

Each dataset used its saved 70,000-point graph and fixed uniform starting
coordinates from section 4. Each pair ran for 200 epochs with the same PCG
seed (41, 42 or 43) and layout thread count. The two methods alternated the
first position across seeds, with the order reversed between thread counts
and between datasets. Each fresh process reported the selected loop during
the iris warmup. The wall timer covered the full public layout call. Peak RSS
covered the whole fit process, including startup, warmup and serialization.
The machine stayed on AC power and its one-minute load average ranged from
2.47 to 3.58 at tranche boundaries. The loop cleared the predeclared 10%
whole-layout threshold in every pair, supporting further shape testing.

### 8. Source-local accumulation in 3D and 10D

The source-local loop saved about 3.1–3.3 seconds in 3D and 4.2–4.4 seconds
in 10D at one thread. At four threads it saved 0.86–1.07 seconds. All eight
dataset, dimension and thread-count combinations exceeded the 10% median
paired threshold. Each row gives medians over three seeds, with time savings
calculated within each seed.

| Dimensions | Dataset | Threads | Generic layout (s) | Local layout (s) | Paired time saved | Generic peak RSS (MiB) | Local peak RSS (MiB) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 3 | MNIST | 1 | 10.861 | 7.773 | 3.107 s (28.6%) | 351.98 | 352.09 |
| 3 | MNIST | 4 | 3.523 | 2.677 | 0.858 s (24.3%) | 352.19 | 352.22 |
| 3 | Fashion-MNIST | 1 | 11.396 | 8.062 | 3.346 s (29.4%) | 360.80 | 360.81 |
| 3 | Fashion-MNIST | 4 | 3.684 | 2.666 | 1.018 s (27.6%) | 360.97 | 360.84 |
| 10 | MNIST | 1 | 14.871 | 10.601 | 4.243 s (28.5%) | 367.69 | 367.69 |
| 10 | MNIST | 4 | 4.546 | 3.414 | 1.065 s (23.8%) | 367.70 | 367.81 |
| 10 | Fashion-MNIST | 1 | 15.613 | 11.123 | 4.433 s (28.3%) | 370.30 | 370.41 |
| 10 | Fashion-MNIST | 4 | 4.759 | 3.698 | 1.057 s (22.2%) | 370.58 | 370.55 |

The serialized embeddings matched byte-for-byte in all 24 method pairs and
between one and four threads for every dataset, dimension and seed. All three
neighborhood scores also matched. A separate unpatched build reproduced
the MNIST four-thread seed-41 embedding at both dimensions. Within the
original 24 pairs, peak RSS ranged
from 0.46 MiB lower to 0.58 MiB higher with the local loop. The raw rows
include input and embedding digests. [All 48 fits](results/2026-12-03-m2/accumulation-3d-10d.csv).

The local loop was faster in 23 of 24 pairs. On 10D Fashion-MNIST at four
threads, seed 43 took 5.101 s locally versus 4.902 s with the generic loop.
A separate repeat of that configuration reordered the seeds to 42, 43, 41.
All three embeddings reproduced their original bytes. The local loop saved
25.4–29.0% in the repeat, including 25.4% for seed 43 (3.774 versus 5.061 s).
The median peak RSS was 370.52 MiB locally and 370.42 MiB for the generic
loop. The generic seed-42 process peaked at 360.83 MiB, giving that pair a
9.69 MiB difference. [Six repeat fits](results/2026-12-03-m2/adam-10d-fashion-4-repeat.csv).

The prototype caches a source vertex's coordinates and accumulates one float
per component in a fixed-size array. It writes the gradient array once per
source per epoch. Both loops use uwot's runtime-width squared-distance routine,
exact powers, edge traversal order, PCG sampling and Adam update.
[3D and 10D prototype](batch_fixed.h).

An initial 10D version also specialized the squared-distance calculation.
On iris at 30 epochs and seed 41 its three neighborhood scores matched, but
the largest absolute coordinate difference was 0.000811. Apple clang compiled
the fixed-width reduction into fused multiply-adds. The generic 10D loop
rounded the vectorized squares before summing them and used fused operations
for the scalar tail. Reusing the existing distance routine preserves that
rounding in the measured build. The table reports the revised version.

Each dataset and dimension used one saved graph and uniform starting matrix
(seed 8101). The first three columns of the 10D start match the 3D start.
Each pair used the same PCG layout seed (41, 42 or 43), 200 epochs and the same
number of layout threads. Each child warmed up its selected loop on iris at
the measured dimension and thread count. Timing covers the public
`optimize_graph_layout()` call. Peak RSS covers the entire fresh fit process.
Neighborhood scoring ran separately.
The laptop stayed on AC power. One-minute load averages at block boundaries
were 1.98–3.50 during the original runs and 4.74 at the end of the repeat.

### 9. Combining 2D source-local accumulation with both lookups

Adding both lookups to the source-local loop cut public layout time by a
further **48–58%**. Starting from generic accumulation with both lookups,
switching to the source-local loop saved **48–55%**. The combination was
fastest for every seed on both graphs at both thread counts.

Each cell below gives median layout time in **seconds / peak RSS in MiB**
over three fresh fit processes. Compared with generic exact powers, the
combined method's peak RSS ranged from 0.22 MiB lower to 0.54 MiB higher
across the 12 matched blocks. [All 48 fits, scores and digests](results/2026-12-03-m2/stacked-2d.csv).

| Dataset | Threads | Generic, exact | Local, exact | Generic, both lookups | Local, both lookups |
|---|---:|---:|---:|---:|---:|
| MNIST | 1 | 9.898 / 351.88 | 6.002 / 352.12 | 5.612 / 352.03 | 2.597 / 352.11 |
| MNIST | 4 | 3.172 / 352.12 | 2.040 / 352.23 | 2.148 / 352.19 | 1.120 / 352.14 |
| Fashion-MNIST | 1 | 10.436 / 360.77 | 6.302 / 360.61 | 5.896 / 360.80 | 2.675 / 360.86 |
| Fashion-MNIST | 4 | 3.302 / 360.95 | 2.120 / 360.86 | 2.266 / 360.72 | 1.090 / 360.81 |

Time savings below are calculated within seed, then summarized by the median.
The last column compares the combined method with generic exact powers.

| Dataset | Threads | Add local to exact | Add local to both lookups | Add lookups to generic | Add lookups to local | Combined saving |
|---|---:|---:|---:|---:|---:|---:|
| MNIST | 1 | 39.2% | 54.0% | 43.3% | 56.7% | 7.275 s (73.7%) |
| MNIST | 4 | 35.1% | 47.9% | 33.8% | 47.9% | 2.081 s (66.2%) |
| Fashion-MNIST | 1 | 39.6% | 54.6% | 43.5% | 57.6% | 7.740 s (74.3%) |
| Fashion-MNIST | 4 | 35.7% | 50.9% | 31.4% | 48.7% | 2.215 s (67.1%) |

For a fixed coefficient method the embeddings matched byte-for-byte across
accumulators and thread counts. Every run also reproduced the corresponding
section 4 embedding digest and quality scores. Switching from exact powers
to both lookups changed the coordinates on every seed. The largest paired
quality loss was 0.52 percentage points on MNIST recall@5 (seed 41), within
the one-point quality screen. Median scores below are percentages and apply
to both accumulators and both thread counts.

| Dataset | Coefficients | Recall@5 | Recall@15 | Label agreement@15 |
|---|---|---:|---:|---:|
| MNIST | Exact | 10.58 | 15.01 | 94.75 |
| MNIST | Both lookups | 10.52 | 14.96 | 94.80 |
| Fashion-MNIST | Exact | 10.95 | 16.13 | 73.66 |
| Fashion-MNIST | Both lookups | 10.75 | 16.21 | 74.19 |

The four variants cross generic or source-local accumulation with exact powers
or the attraction and repulsion coefficient tables from section 4. Both
accumulators use the same gradient implementation for a given coefficient
choice. Each 70,000-point graph used its saved uniform start (seed 8101), PCG
layout seeds 41, 42 and 43, and 200 epochs of 2D batch Adam. All four variants
ran for each seed before moving to the next. Across the 12 blocks, each variant
occupied each run position three times.

All fits ran sequentially on the M2 on AC power using the same private build.
Each fresh R process confirmed the
selected accumulator and coefficient mode during the iris warmup. The wall
timer covers the complete public layout call, including lookup construction.
Peak RSS is the process high-water mark. Recall and label agreement use the
same 4,096 queries as section 4 and were scored in a separate process.

### 10. Combining source-local accumulation with both lookups in 3D and 10D

The combined method was fastest in all 24 four-way comparisons. Relative to
generic accumulation with exact powers, it saved **45–55% in 3D** and
**51–59% in 10D** by median paired time. Both changes still paid off when
the other was enabled. With both lookups already active, source-local
accumulation saved a further 18–27% in 3D and 29–34% in 10D.

Each cell gives median full layout time in **seconds / peak RSS in MiB** over
three seeds on the Apple M2. The timer covers the public layout call, including
table construction. Peak RSS covers the fresh fit process, including warmup,
input loading and output serialization. Quality scoring ran separately.
[All 96 fits, scores and digests](results/2026-12-03-m2/stacked-3d-10d.csv).

| Dim | Dataset | Threads | Generic, exact | Local, exact | Generic, both lookups | Local, both lookups |
|---:|---|---:|---:|---:|---:|---:|
| 3 | MNIST | 1 | 10.864 / 352.09 | 7.687 / 352.17 | 6.418 / 352.08 | 4.916 / 352.11 |
| 3 | MNIST | 4 | 3.489 / 352.12 | 2.583 / 352.22 | 2.633 / 352.12 | 1.884 / 352.19 |
| 3 | Fashion-MNIST | 1 | 11.443 / 360.80 | 8.065 / 360.97 | 6.688 / 360.75 | 5.130 / 360.89 |
| 3 | Fashion-MNIST | 4 | 3.668 / 360.70 | 2.726 / 360.98 | 2.430 / 360.84 | 1.964 / 360.89 |
| 10 | MNIST | 1 | 14.747 / 367.75 | 10.647 / 367.53 | 9.071 / 367.61 | 6.052 / 367.62 |
| 10 | MNIST | 4 | 4.694 / 367.91 | 3.513 / 367.84 | 3.237 / 367.81 | 2.214 / 367.69 |
| 10 | Fashion-MNIST | 1 | 15.472 / 370.56 | 11.141 / 370.27 | 9.511 / 370.52 | 6.344 / 370.44 |
| 10 | Fashion-MNIST | 4 | 4.852 / 370.61 | 3.726 / 370.59 | 3.326 / 370.48 | 2.346 / 370.53 |

Against generic exact powers, combined peak RSS differed by at most 0.70 MiB
in 23 of 24 seed-matched blocks. The exception was 3D MNIST at one thread,
seed 41, where generic exact peaked at 346.33 MiB and local with both
lookups peaked at 352.05 MiB, a 5.72 MiB increase.

Time savings below are calculated within seed before taking the median. The
last column measures the combined change against generic exact powers.

| Dim | Dataset | Threads | Add local to exact | Add local to both lookups | Add lookups to generic | Add lookups to local | Combined saving |
|---:|---|---:|---:|---:|---:|---:|---:|
| 3 | MNIST | 1 | 29.1% | 23.4% | 41.0% | 36.0% | 5.957 s (54.8%) |
| 3 | MNIST | 4 | 26.0% | 26.8% | 27.5% | 26.8% | 1.556 s (45.3%) |
| 3 | Fashion-MNIST | 1 | 29.5% | 23.3% | 41.6% | 36.4% | 6.313 s (55.2%) |
| 3 | Fashion-MNIST | 4 | 25.7% | 18.5% | 32.9% | 28.0% | 1.707 s (46.5%) |
| 10 | MNIST | 1 | 27.6% | 33.5% | 38.7% | 43.4% | 8.687 s (59.0%) |
| 10 | MNIST | 4 | 25.4% | 31.8% | 29.8% | 36.9% | 2.448 s (52.9%) |
| 10 | Fashion-MNIST | 1 | 27.9% | 33.2% | 38.5% | 43.1% | 9.117 s (58.9%) |
| 10 | Fashion-MNIST | 4 | 25.8% | 29.4% | 32.7% | 36.0% | 2.546 s (51.3%) |

**Embedding equality and quality.** All 48 generic/local pairs matched
byte-for-byte within coefficient method. The outputs also matched across
thread counts for every dataset, dimension, seed and coefficient method.
All 48 exact-power outputs reproduced the section 8 embeddings and scores.
The earlier section 9 build independently reproduced the generic lookup
outputs for MNIST seed 41 at four threads in both dimensions.

Median quality scores below are percentages and apply to both accumulators
and thread counts. Switching coefficients changed the embedding for every
seed. The largest paired losses from using the tables were 0.19 percentage
points in 3D (Fashion-MNIST, seed 42, recall@5) and 0.10 points in 10D
(MNIST, seed 41, recall@5). Every paired score stayed within the existing
one-point loss threshold.

| Dim | Dataset | Coefficients | Recall@5 | Recall@15 | Label agreement@15 |
|---:|---|---|---:|---:|---:|
| 3 | MNIST | Exact | 19.18 | 23.24 | 95.37 |
| 3 | MNIST | Both lookups | 19.38 | 23.35 | 95.32 |
| 3 | Fashion-MNIST | Exact | 18.31 | 23.10 | 76.03 |
| 3 | Fashion-MNIST | Both lookups | 18.19 | 22.97 | 76.05 |
| 10 | MNIST | Exact | 23.41 | 26.58 | 95.75 |
| 10 | MNIST | Both lookups | 23.34 | 26.53 | 95.77 |
| 10 | Fashion-MNIST | Exact | 20.37 | 25.04 | 76.87 |
| 10 | Fashion-MNIST | Both lookups | 20.41 | 25.06 | 76.92 |

Each of the four variants used the same section 8 graph and fixed uniform
start for its dataset and dimension. We repeated the section 9 design with
200 epochs of batch Adam, PCG layout seeds 41–43, and one and four threads.
The native build selected the section 8 local loop for both exact powers and
the two coefficient tables, using uwot's runtime-width squared-distance
calculation in both cases. Each fresh process checked the selected loop and
coefficient mode during a warmup at the measured dimension.

### 11. Four-way comparison from spectral starts in 2D, 3D and 10D

With spectral initialization, source-local accumulation plus both lookups was
fastest in all **36 four-way blocks**. Its median paired saving over generic
exact powers was **66–74% in 2D, 45–55% in 3D and 52–59% in 10D**. For every
dataset, dimension and thread count, that percentage was within 1.2 points
of the corresponding uniform-start result in sections 9 and 10.

Each method cell gives median full layout time in **seconds / peak RSS in MiB**
over three seeds. The final column gives the median of the per-seed savings
for local accumulation with both lookups against generic exact powers.
[All 144 fits, quality scores and input and embedding digests](results/2026-12-03-m2/stacked-spectral-2d-3d-10d.csv).

| Dim | Dataset | Threads | Generic, exact | Local, exact | Generic, both lookups | Local, both lookups | Paired time saved |
|---:|---|---:|---:|---:|---:|---:|---:|
| 2 | MNIST | 1 | 9.940 / 352.02 | 5.979 / 352.31 | 5.593 / 352.30 | 2.573 / 352.17 | 7.370 s (74.1%) |
| 2 | MNIST | 4 | 3.147 / 352.28 | 2.045 / 352.34 | 2.153 / 352.16 | 1.055 / 352.33 | 2.085 s (66.4%) |
| 2 | Fashion-MNIST | 1 | 10.415 / 360.67 | 6.310 / 360.81 | 5.925 / 360.83 | 2.687 / 361.00 | 7.704 s (74.2%) |
| 2 | Fashion-MNIST | 4 | 3.312 / 360.88 | 2.138 / 361.03 | 2.234 / 361.02 | 1.108 / 360.88 | 2.209 s (66.7%) |
| 3 | MNIST | 1 | 10.806 / 352.08 | 7.712 / 352.20 | 6.344 / 352.14 | 4.913 / 352.31 | 5.893 s (54.5%) |
| 3 | MNIST | 4 | 3.471 / 352.17 | 2.597 / 352.28 | 2.395 / 352.08 | 1.906 / 352.31 | 1.559 s (45.0%) |
| 3 | Fashion-MNIST | 1 | 11.442 / 360.77 | 8.082 / 360.83 | 6.718 / 360.80 | 5.143 / 360.94 | 6.288 s (55.0%) |
| 3 | Fashion-MNIST | 4 | 3.645 / 361.02 | 2.708 / 360.88 | 2.528 / 360.92 | 1.941 / 360.88 | 1.670 s (45.8%) |
| 10 | MNIST | 1 | 14.837 / 367.56 | 10.590 / 367.66 | 9.026 / 367.67 | 6.083 / 367.81 | 8.762 s (59.1%) |
| 10 | MNIST | 4 | 4.709 / 367.67 | 3.649 / 367.83 | 3.162 / 367.70 | 2.219 / 367.86 | 2.438 s (51.8%) |
| 10 | Fashion-MNIST | 1 | 15.513 / 370.62 | 11.147 / 370.45 | 9.558 / 370.44 | 6.339 / 370.47 | 9.137 s (59.0%) |
| 10 | Fashion-MNIST | 4 | 4.900 / 370.59 | 3.707 / 370.44 | 3.460 / 370.44 | 2.357 / 370.58 | 2.508 s (51.6%) |

With both lookups already enabled, switching to local accumulation saved
another 50.6–54.7% in 2D, 20.6–23.6% in 3D and 29.8–33.7% in 10D. Combined
peak RSS ranged from 1.04 MiB lower to 0.89 MiB higher than generic exact
across individual paired runs.

**Embedding equality and quality.** The generic and local outputs matched
byte-for-byte in all 72 same-seed, same-coefficient pairs. The one- and
four-thread embeddings also matched in every case. All 48 spectral 2D fits
reproduced the corresponding section 5 embedding digest and scores. Using
lookup coefficients changed the coordinates for every seed. The largest
paired quality loss was 0.14 percentage points on 3D MNIST recall@5
(seed 42), within the one-point screen.

These are median percentages for **exact powers → both lookups**. They apply
to both accumulators and both thread counts.

| Dim | Dataset | Recall@5 | Recall@15 | Label agreement@15 |
|---:|---|---:|---:|---:|
| 2 | MNIST | 9.79 → 9.80 | 13.85 → 13.85 | 94.74 → 94.72 |
| 2 | Fashion-MNIST | 10.59 → 10.51 | 15.41 → 15.44 | 73.25 → 73.26 |
| 3 | MNIST | 19.40 → 19.40 | 23.26 → 23.24 | 95.33 → 95.37 |
| 3 | Fashion-MNIST | 18.13 → 18.10 | 22.91 → 22.87 | 75.99 → 76.00 |
| 10 | MNIST | 22.96 → 23.02 | 26.21 → 26.23 | 95.74 → 95.73 |
| 10 | Fashion-MNIST | 20.40 → 20.33 | 24.92 → 24.97 | 76.69 → 76.71 |

The initialization had its largest effect on 2D neighborhood recall. For the
combined method, median paired recall@15 with the spectral start was 1.12
points lower on MNIST and 0.76 points lower on Fashion-MNIST than with the
uniform start. The corresponding differences in 3D and 10D ranged from 0.08
to 0.36 points lower. These comparisons use one start of each kind per graph
and dimension.

We generated one spectral start per dataset and dimension with seed 8101
and a zero-epoch `optimize_graph_layout()` call. Each of the six starts
used the normalized Laplacian with RSpectra and uwot's usual scaling and
jitter. The 2D bundles matched section 5 byte-for-byte. The 3D and 10D
coordinates were computed independently from the same graphs. The input
digest in each fit identifies its saved graph and coordinate matrix. A second
setup run reproduced all four wider bundles byte-for-byte.

Each setup cell gives seconds for the public zero-epoch call / MiB peak RSS
for its process. Each start was reused in 24 measured layouts.
[Setup measurements and input digests](results/2026-12-03-m2/stacked-spectral-setup.csv).

| Dimensions | MNIST setup (s / MiB) | Fashion-MNIST setup (s / MiB) |
|---:|---:|---:|
| 2 | 0.807 / 331.36 | 1.048 / 349.92 |
| 3 | 1.021 / 327.92 | 1.064 / 351.64 |
| 10 | 0.999 / 359.53 | 1.232 / 360.16 |

Each four-way block used a single start and PCG seed for generic and
source-local accumulation crossed with exact powers and the attraction and
repulsion tables. The fits used the section 10 binary, 200 epochs and seeds
41–43 at both thread counts. Variant order was balanced across blocks within
each dimension. The layout timer covers the public call from the saved start,
including table construction. Peak RSS is the fresh fit process high-water
mark. Spectral initialization and neighborhood scoring ran in separate processes.

### 12. Full umap2 fit from saved MNIST neighbors

The measured call included graph construction, spectral initialization and all
500 layout epochs. It started with the 70,000-row neighbor list already in
memory. The call used the ordinary fuzzy union, four threads and the
`umap2()` defaults for 2D, `min_dist = 0.1`, range-scaled spectral
coordinates, batch Adam and PCG. Each seed determined both the spectral start
and the subsequent layout draws. The native diagnostic confirmed the intended
accumulator and coefficient mode for every measured call.

| Accumulator and coefficients | Fit (s) | Paired time saved vs generic exact | Peak RSS (MiB) | Recall@5 (%) | Recall@15 (%) | Label agreement@15 (%) |
|---|---:|---:|---:|---:|---:|---:|
| Generic, exact | 8.632 | — | 492.98 | 8.27 | 12.67 | 94.86 |
| Source-local, exact | 5.788 | 2.811 s (32.7%) | 493.22 | 8.27 | 12.67 | 94.86 |
| Source-local, both lookups | 3.254 | 5.401 s (62.6%) | 493.06 | 8.30 | 12.68 | 94.79 |

Values are medians over seeds 41, 42 and 43. Source-local exact reproduced
the generic embedding byte-for-byte for each seed. Lookup changed all three
embeddings. Its largest paired loss was 0.08 percentage points in label
agreement at seed 42. Combined peak RSS ranged from 0.14 MiB lower to
5.75 MiB higher than generic exact. The largest difference was for seed 41,
whose generic fit had the lowest peak of the nine processes.
[Nine fits and embedding digests](results/2026-12-03-m2/umap2-mnist-full-fit.csv).

To reproduce, use the private build and the `mnist-knn.rds` and `iris-knn.rds`
from the preparation step below. In each fresh R process, set
`UWOT_BENCH_ACCUMULATION` to `generic` or `local_2d`, and set
`UWOT_BENCH_LUT=both` only for the lookup case. Warm up with the iris list,
seed 8103 and eight epochs using the same call. Load MNIST, collect garbage,
then time the call below. The three methods ran in table order for seed 41,
then rotated one position to the left for each subsequent seed. Process peak
RSS includes serialization. Quality used the same 4,096 queries as section 11
in a separate process. The M2 was on AC power and one-minute load was 3.16 at
the start and 3.74 at the end.

```r
uwot::umap2(NULL, nn_method = nn, n_neighbors = 16L, n_threads = 4L,
            seed = seed, verbose = TRUE)
```

### 13. Production batch worker and public coefficient lookup

The package now accumulates each source's gradient locally in all batch
layouts, including projection against a fixed reference. The coefficient
choice is independent. `approx_pow = "lookup"` uses both tables,
`FALSE` uses exact powers, and `TRUE` uses the original approximate power.

These are public MNIST layout times in seconds for the unmodified
`31a909a2` package and the replacement, with exact powers and the same
three PCG seeds. The replacement won all 18 pairs. Each embedding matched its
reference byte-for-byte and reproduced across thread counts, including at
5D, which used runtime-sized sums.
Median peak RSS differed by at most 0.19 MiB in these six configurations.
[All 36 fits with times, peak RSS and embedding digests](results/2026-12-03-m2/production-batch-mnist.csv).

| Dimensions | Threads | Old (s) | New (s) | Median paired saving | Old peak RSS (MiB) | New peak RSS (MiB) |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 9.869 | 6.044 | 3.814 s (38.8%) | 350.66 | 350.81 |
| 2 | 4 | 3.181 | 2.068 | 1.113 s (35.0%) | 350.81 | 350.62 |
| 5 | 1 | 11.721 | 10.040 | 1.681 s (14.3%) | 364.11 | 364.08 |
| 5 | 4 | 3.796 | 3.236 | 0.597 s (15.7%) | 364.08 | 364.22 |
| 10 | 1 | 14.849 | 10.794 | 3.998 s (27.0%) | 366.14 | 366.20 |
| 10 | 4 | 4.639 | 3.550 | 1.097 s (23.6%) | 366.23 | 366.38 |

Early pilots explain two implementation details. Factoring the sampling loop
into a callback-based helper introduced an out-of-line call in the optimized
binary. The first 2D pilot took 3.131 s against 3.145 s for the old loop.
Later versions also exposed rounding differences when caching wider source
coordinates in a separate vector. The final worker keeps the sampling loop
inside the batch traversal. Above 2D it computes distances from the original
coordinate arrays with the original runtime-width reduction.
[Pilot times and embedding digests, including the mismatches](results/2026-12-03-m2/production-batch-pilots.csv).

We also built the same worker with runtime-sized sums at every width above
2D. At four threads, fixed-size sums cut median paired MNIST time by a
further 15.0% in 3D (3.091 to 2.649 s by method medians) and 15.8% in 10D
(4.276 to 3.555 s). All six pairs produced identical embeddings. The package
uses fixed-size sums at 2, 3 and 10 components and the same source-local
algorithm with runtime-sized sums everywhere else.
[Twelve storage comparisons](results/2026-12-03-m2/production-batch-storage.csv).

The native comparison ran 15 epochs at widths 1, 2, 3, 5, 10 and 32,
one and four threads, with PCG, Tausworthe and deterministic sampling, and
all three coefficient choices. All 1,620 gradient arrays and all 1,620
coordinate arrays matched the edge-by-edge reference byte-for-byte on Apple
Clang 21 and GCC 16.2 on the M2. The graph includes empty source rows, unequal
sampling intervals and coincident starting vertices. The test also evaluates
table knots, interval midpoints and distances outside the tables.
[Run the native check](../../check-batch.R).

A separate comparison ran the installed packages through
`optimize_graph_layout()` from the same iris graph and starts. Every epoch
callback and final embedding matched across the same 108 configurations,
using the earlier generic-loop prototype as the lookup reference. Additional
paired fits covered batch SGD and Adam with UMAP, t-UMAP and LargeVis, and
ordinary and density-adjusted fits and projections at 2D, 5D and 10D.
All 120 public comparisons matched.

The M2 source archive passed `R CMD check --no-manual` with status OK
(1,462 test expectations passed, one Windows-specific test skipped).
The lookup model save/load and projection test passed. The density adjustment
and `fast_sgd` overrides retained their existing behavior. Air, the repository
lintr check and targeted clang-tidy checks passed.

On a short, 150-point iris layout, exact and lookup took 3.135 and 3.120 ms
per call respectively (medians of six blocks of 100 calls per method).
Which method finished first varied between blocks. This measures the public
call with fresh tables on every fit, eight epochs and one layout thread.
[Paired short-fit blocks](results/2026-12-03-m2/production-lookup-iris.csv).

To reproduce the timing table, install the baseline and candidate in separate
libraries. Use the saved `mnist-input.rds` graph and generate the start per
width with `set.seed(8101)` and `matrix(runif(n * d, -10, 10), ncol = d)`.
In each fresh process, warm the same layout on iris for eight epochs, collect
garbage, set the layout seed to 41, 42 or 43, and time the call below. Runs
alternated which build went first, with one child at a time on AC power.
Use the child process high-water mark for peak RSS and compare uncompressed
embedding RDS files for each pair.

```r
uwot::optimize_graph_layout(graph, init = start, n_components = d,
  n_epochs = 200, n_sgd_threads = threads, batch = TRUE, rng_type = "pcg",
  approx_pow = FALSE, verbose = FALSE)
```

### 14. Production fused sparse union

The production `similarity_graph()` build used less time and peak memory in all
six paired runs on each dataset. Each of the 24 returned graphs matched the
saved reference RDS byte-for-byte. Separate comparisons on the full directed
affinity matrices matched Matrix arithmetic at mix ratios 0, 0.35 and 1.

| Dataset | Previous build (ms) | Fused build (ms) | Paired time saving | Previous peak (MiB) | Fused peak (MiB) | Paired MiB saved |
|---|---:|---:|---:|---:|---:|---:|
| MNIST | 442.5 | 192.0 | 56.0% | 437.6 | 310.8 | 126.8 |
| Fashion-MNIST | 431.5 | 192.0 | 55.4% | 433.6 | 312.6 | 121.1 |

Medians over six pairs on the M2. The control was commit `6b46c8e`. Each
fresh R process ran the existing `experiment.R graph DATASET WORK current direct`
command with its assigned package library. Builds alternated order within
each dataset, used four threads, and started from the saved 16-column neighbor
list after an iris warmup. Time covers the public graph build at mix ratio 1.
Peak RSS covers the child process through result serialization.
[All runs](results/2026-12-03-m2/production-fused-union.csv).

### 15. Lookup quality on Kang single-cell data

At `min_dist = 0.5`, looking up both attraction and repulsion was faster on
every paired 2D fit. Lookup saved a median 47.7% of layout time and its peak
RSS was within 0.21 MiB of exact on every seed. Both recalls and triplet
agreement stayed within the earlier one-percentage-point quality screen on
all six seeds. This comparison used one spectral start on one single-cell
dataset. [Twelve fits, scores and digests](results/2026-12-03-m2/kang-lookup-quality.csv).

| Metric | Exact median | Lookup median | Median paired change, lookup minus exact |
|---|---:|---:|---:|
| Layout time (s) | 0.437 | 0.229 | −0.209 |
| Process peak RSS (MiB) | 225.99 | 225.88 | −0.10 |
| Recall@5 (%) | 3.99 | 3.96 | −0.027 pp |
| Recall@15 (%) | 7.61 | 7.56 | −0.033 pp |
| Triplet ordering agreement (%) | 76.71 | 76.77 | +0.068 pp |

**Workload.** Kang contains 13,999 observations with 100 input coordinates.
The saved exact Euclidean neighbor list contained self plus 15 nonself
neighbors. After setting the self distances to zero, we built one graph
with 385,138 stored memberships. We saved one normalized-Laplacian spectral
start (RSpectra, R seed 8101). Each method reused that graph and start, with
PCG layout seeds 41–46, four workers, batch Adam, 200 epochs, spread 1 and
`min_dist = 0.5` (a = 0.583030, b = 1.334167). Both methods used production
source-local accumulation at commit `6bad098`.

**Quality.** Recall@5 and @15 measure recovery of the saved nonself neighbors
at the corresponding rank for 4,096 fixed query observations (R seed 8102),
searching the full embedding. For the broader ordering check we used five
saved random target pairs per anchor (triplet seed 1337). We verified every
nonself neighbor distance and both input distances of every triplet against
the feature matrix. Of 69,995 triples, 69,980 had three distinct observations
and a strict input-distance ordering. Agreement is the fraction for which the
same target is closer in the embedding, with half credit for an embedding tie.
There were no embedding ties. Lookup's paired triplet changes ranged from
−0.046 to +0.269 percentage points. The largest paired decline across the
three scores was 0.091 points, on recall@15. An independent SciPy KD-tree
and NumPy calculation reproduced all 36 quality scores from the saved layouts.

**Measurement.** Exact ran first on odd seeds and lookup first on even seeds.
Each layout ran in a fresh R process with an eight-epoch iris warmup. The
timer covered the public layout call including lookup table construction.
Peak RSS covered the child through result serialization. Graph construction,
initialization and scoring ran separately. Measurements used the M2 on AC
power with one active fit and single-threaded BLAS. One-minute load was
2.15 before fitting and 2.29 after scoring.

To reproduce with the production package installed in `R_LIBS_USER`, run
from the repository root with the local drnb data root in `DRNB_HOME`
(default `~/dev/datasets`). Preparation uses data.table and scoring uses FNN.
[Input SHA-256 digests](inputs.sha256).

```sh
bench="$PWD/tools/experiments/umap-0.6"
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla "$bench/kang-lookup.R" prepare "$work"
python3 "$bench/kang-lookup.py" "$work" "$work/runs.csv"
```

### Experiments to run next

Smooth radial limiting would change the force law. Its first control should
calculate that force directly before testing a lookup version. Hard-negative
sampling and recursive initialization can be evaluated separately when those
algorithmic changes become the question.

### Workload and measurement

- MNIST and Fashion-MNIST each had 70,000 observations. The saved exact
  Euclidean TorchKNN tables contained self plus 15 neighbors from the original
  784-dimensional inputs. The loader verified zero-based self indices, finite
  nonnegative ordered distances and label row IDs. It converted indices to
  one-based and zeroed the self-distance column in memory (2 nonzero entries on
  MNIST, 12,145 on Fashion-MNIST). The graphs held 1,552,888 and 1,701,768
  directed stored memberships, respectively. [Input SHA-256 digests](inputs.sha256).
- `optimize_graph_layout()`, 2D batch Adam and four layout workers unless
  specified, learning rate
  1, betas 0.5 / 0.9, epsilon 1e−7, negative sample rate 5, PCG unless
  specified. Spread 1, min_dist 0.01, a = 1.8956058664, b = 0.8006378441,
  repulsion strength 1. Sections 1–4 and 7–10 used fixed uniform [−10, 10] starting
  coordinates. Sections 5 and 11 used fixed spectral coordinates. Both initializers used
  R seed 8101. Layout seeds 41, 42, 43 used the default Mersenne-Twister.
- Each fit ran in a fresh process with an eight-epoch iris warmup and a GC
  before timing. Layout time includes the public wrapper, graph checks and
  edge preparation, table construction and all 200 epochs. Graph timings
  cover the public build from in-memory neighbors after a small graph warmup.
  Peak RSS uses the OS child high-water mark (`wait4`), including startup,
  warmup, input loading and result serialization. Neighbor search, preparation
  of the fixed inputs and quality scoring were separate from measured children.
- Quality used 4,096 fixed uniformly sampled query vertices (seed 8102).
  Recall@k is the fraction of their saved k nearest nonself input neighbors
  recovered among their k nearest embedding neighbors. Label agreement is the fraction
  of 15 embedding neighbors sharing the query label. FNN queried the full
  embedding. Labels were used only for evaluation.
- Apple M2 MacBook Air, 4 performance and 4 efficiency cores, 8 GiB, macOS
  27.2.1. R 4.6.2 arm64, Apple clang 21.0.0, SDK 27.2, C++17 `-g -O2`,
  Matrix 1.7-6, FNN 1.1.4.1, Rcpp 1.1.2, dqrng 0.4.1 and OpenBLAS 0.3.34.
  One benchmark child at a time, BLAS/OpenMP limited to one thread, on AC
  power. The machine was in ordinary desktop use. One-minute load at tranche
  boundaries ranged from about 2.2 to 4.6. Coverage is limited to Apple silicon.

### Reproduce

Development benchmark. Run from the package root with R and uwot’s build
dependencies, FNN, data.table, a C++17 compiler and Python 3 on macOS or Linux.
The graph and layout scores require no feature matrix. Keep bulky RDS files in
scratch and retain dated CSVs for comparisons. The runner creates new CSV files
exclusively. Use a fresh output path on repeat runs.

```sh
bench="$PWD/tools/experiments/umap-0.6"
work=$(mktemp -d)
mkdir -p "$work/src" "$work/lib"
git archive 31a909a2a2fcb38d1ddd29c69096a645e2f782e6 | tar -x -C "$work/src"
(cd "$work/src" && patch -p1 < "$bench/prototype.patch")
(cd "$work/src" && patch -p1 < "$bench/accumulation.patch")
cp "$bench/lookup.h" "$bench/fused_union.cpp" "$bench/batch_2d.h" "$bench/batch_fixed.h" "$work/src/src/"
echo 'fused_union.o: PKG_CXXFLAGS += -ffp-contract=off' >> "$work/src/src/Makevars"
(cd "$work/src" && Rscript --vanilla -e 'Rcpp::compileAttributes()')
R CMD INSTALL --preclean --no-multiarch -l "$work/lib" "$work/src"
export R_LIBS_USER="$work/lib" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

# Standalone coefficient check and small public-API smoke, no external data.
c++ -std=c++17 -O2 -I"$work/src/inst/include" "$bench/check-coefficients.cpp" -o "$work/check"
"$work/check"
Rscript --vanilla "$bench/check-union.R"
Rscript --vanilla "$bench/experiment.R" prepare iris "$work"
python3 "$bench/run.py" iris "$work" "$work/smoke.csv" --epochs 12 --seeds 41 --attraction
python3 "$bench/run.py" iris "$work" "$work/smoke-adam.csv" --epochs 12 --seeds 41 --threads 1 --accumulation

# Full evidence runs using the local drnb dataset root.
export DRNB_HOME="$HOME/dev/datasets"
(cd "$DRNB_HOME" && shasum -a 256 -c "$bench/inputs.sha256")
for d in mnist fashion; do
  Rscript --vanilla "$bench/experiment.R" prepare "$d" "$work"
  python3 "$bench/run.py" "$d" "$work" "$work/$d.csv"
done
# The four-way attraction follow-up reruns all controls in the same build.
for d in mnist fashion; do
  python3 "$bench/run.py" "$d" "$work" "$work/attraction-$d.csv" --attraction
done
# Each spectral run saves one graph + coordinate bundle and reuses it for all 12 fits.
for d in mnist fashion; do
  python3 "$bench/run.py" "$d" "$work" "$work/spectral-$d.csv" --spectral
done
python3 "$bench/run.py" mnist "$work" "$work/reseed.csv" --profile
for mode in profile direct; do
  for d in mnist fashion; do
    python3 "$bench/run.py" "$d" "$work" "$work/graph-$d-$mode.csv" --graph "$mode"
  done
done
for d in mnist fashion; do
  python3 "$bench/run.py" "$d" "$work" "$work/fused-$d.csv" --graph fused
done
Rscript --vanilla "$bench/check-union.R" "$work" mnist fashion
for tranche in mnist-1 fashion-4 fashion-1 mnist-4; do
  python3 "$bench/run.py" "${tranche%-*}" "$work" "$work/adam-$tranche.csv" \
    --accumulation --threads "${tranche#*-}"
done
# The runner checks generic versus 2D for every pair. Check across threads too.
for d in mnist fashion; do
  for seed in 41 42 43; do
    cmp "$work/$d-$seed-1-generic.rds" "$work/$d-$seed-4-generic.rds" || exit 1
  done
done
# Generate each wider start once, then reuse it at both worker counts.
for dim in 3 10; do
  for d in iris mnist fashion; do
    Rscript --vanilla "$bench/experiment.R" prepare-dimensions "$d" "$work" "$dim"
  done
  for threads in 1 4; do
    python3 "$bench/run.py" iris "$work" "$work/smoke-${dim}d-t$threads.csv" \
      --accumulation --components "$dim" --threads "$threads" --epochs 30 --seeds 41
  done
  for tranche in mnist-1 fashion-4 fashion-1 mnist-4; do
    python3 "$bench/run.py" "${tranche%-*}" "$work" "$work/adam-${dim}d-$tranche.csv" \
      --accumulation --components "$dim" --threads "${tranche#*-}"
  done
  for d in mnist fashion; do
    for seed in 41 42 43; do
      cmp "$work/$d-${dim}d-$seed-1-generic.rds" "$work/$d-${dim}d-$seed-4-generic.rds" || exit 1
    done
  done
done

# Repeat the four-thread 10D Fashion-MNIST comparison with the seeds reordered.
mkdir "$work/repeat"
for input in iris-input-10d fashion-input-10d fashion-neighbors; do
  ln -s "$work/$input.rds" "$work/repeat/$input.rds"
done
python3 "$bench/run.py" fashion "$work/repeat" "$work/adam-10d-fashion-4-repeat.csv" \
  --accumulation --components 10 --threads 4 --seeds 42 43 41

# Cross accumulator and coefficient choices on the saved uniform starts.
for dim in 2 3 10; do
  shape=""
  if [ "$dim" != 2 ]; then shape="-${dim}d"; fi
  for t in 1 4; do
    python3 "$bench/run.py" iris "$work" "$work/stacked-iris${shape}-$t.csv" \
      --stacked --components "$dim" --threads "$t" --epochs 30 --seeds 41
  done
  for tranche in mnist-1 fashion-4 fashion-1 mnist-4; do
    python3 "$bench/run.py" "${tranche%-*}" "$work" "$work/stacked${shape}-$tranche.csv" \
      --stacked --components "$dim" --threads "${tranche#*-}"
  done
  # The runner compares accumulators within each block. Also compare threads.
  for d in mnist fashion; do
    for seed in 41 42 43; do
      for coeff in exact lookup_both; do
        cmp "$work/$d${shape}-$seed-1-generic-$coeff.rds" "$work/$d${shape}-$seed-4-generic-$coeff.rds" || exit 1
      done
    done
  done
done

# Repeat the four-way comparison with one saved spectral start per shape.
for dim in 2 3 10; do
  for d in mnist fashion; do
    Rscript --vanilla "$bench/experiment.R" prepare-spectral "$d" "$work" "$dim"
  done
  for tranche in mnist-1 fashion-4 fashion-1 mnist-4; do
    python3 "$bench/run.py" "${tranche%-*}" "$work" "$work/spectral-${dim}d-$tranche.csv" \
      --stacked --spectral --components "$dim" --threads "${tranche#*-}"
  done
  for d in mnist fashion; do
    for seed in 41 42 43; do
      for coeff in exact lookup_both; do
        cmp "$work/$d-spectral-${dim}d-$seed-1-generic-$coeff.rds" "$work/$d-spectral-${dim}d-$seed-4-generic-$coeff.rds" || exit 1
      done
    done
  done
done
```

Each CSV row is one fit or graph build. Raw profiler CSVs in this log use
`graph-<dataset>.csv` and timer-free CSVs use `graph-<dataset>-direct.csv`.
For paired savings, subtract the candidate from its same-seed or same-block
control before taking the median. For paired percentages, divide that difference
by the control within each pair.

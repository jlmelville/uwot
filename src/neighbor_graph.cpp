//  UWOT -- An R package for dimensionality reduction using UMAP
//
//  Copyright (C) 2026 James Melville
//
//  This file is part of UWOT
//
//  UWOT is free software: you can redistribute it and/or modify
//  it under the terms of the GNU General Public License as published by
//  the Free Software Foundation, either version 3 of the License, or
//  (at your option) any later version.
//
//  UWOT is distributed in the hope that it will be useful,
//  but WITHOUT ANY WARRANTY; without even the implied warranty of
//  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//  GNU General Public License for more details.
//
//  You should have received a copy of the GNU General Public License
//  along with UWOT.  If not, see <http://www.gnu.org/licenses/>.

#include <Rcpp.h>

#include <cmath>
#include <limits>
#include <vector>

// Read the supplied matrices directly. Integer and double input are both
// common, and coercing either matrix would cost a full copy of the graph.
// [[Rcpp::export(rng = false)]]
void check_neighbor_rows(SEXP idx, SEXP dist, SEXP n_reference, int block) {
  if (!Rf_isMatrix(idx) || !Rf_isMatrix(dist) ||
      Rf_nrows(idx) != Rf_nrows(dist) || Rf_ncols(idx) != Rf_ncols(dist) ||
      Rf_nrows(idx) < 1) {
    Rcpp::stop("Invalid neighbor graph dimensions");
  }
  if ((TYPEOF(idx) != INTSXP && TYPEOF(idx) != REALSXP) ||
      (TYPEOF(dist) != INTSXP && TYPEOF(dist) != REALSXP)) {
    Rcpp::stop("Neighbor indices and distances must be numeric");
  }
  const int n = Rf_nrows(idx);
  const int k = Rf_ncols(idx);
  const bool query = !Rf_isNull(n_reference);
  const int limit = query ? Rcpp::as<int>(n_reference) : n;
  if (limit < 1) {
    Rcpp::stop("Invalid reference size");
  }
  // A row number marks a visit, so no clearing is needed between rows.
  std::vector<int> seen(k > 1 ? limit : 0, -1);
  auto check = [&](const auto *ids, const auto *distances) {
    for (int row = 0; row < n; ++row) {
      if (row % 65536 == 0) {
        Rcpp::checkUserInterrupt();
      }
      double previous = 0;
      for (int col = 0; col < k; ++col) {
        const auto pos = static_cast<std::size_t>(col) * n + row;
        const double id = ids[pos];
        if (!std::isfinite(id) || id < 1 || id != std::trunc(id)) {
          Rcpp::stop(
              "Neighbor block %d, row %d indices must be positive integers",
              block, row + 1);
        }
        if (id > limit) {
          if (query) {
            Rcpp::stop(
                "neighbor index exceeds the number of training observations");
          }
          Rcpp::stop(
              "Invalid neighbors: max index exceeds number of observations");
        }
        if (k > 1) {
          auto &mark = seen[static_cast<int>(id) - 1];
          if (mark == row) {
            Rcpp::stop("Neighbor block %d, row %d has a duplicate neighbor ID",
                       block, row + 1);
          }
          mark = row;
        }
        const double d = distances[pos];
        if (!std::isfinite(d) || d < 0) {
          Rcpp::stop("Neighbor block %d, row %d distances must be finite and "
                     "non-negative",
                     block, row + 1);
        }
        if (d < previous) {
          Rcpp::stop(
              "Neighbor block %d, row %d distances must be non-decreasing",
              block, row + 1);
        }
        previous = d;
      }
    }
  };
  auto check_dist = [&](const auto *ids) {
    if (TYPEOF(dist) == INTSXP) {
      check(ids, INTEGER(dist));
    } else {
      check(ids, REAL(dist));
    }
  };
  if (TYPEOF(idx) == INTSXP) {
    check_dist(INTEGER(idx));
  } else {
    check_dist(REAL(idx));
  }
}

// The k by n table stores one source per column. Count by destination, then
// visit sources in order so the CSC row indices are already sorted.
// [[Rcpp::export(rng = false)]]
SEXP directed_graph_cpp(Rcpp::IntegerMatrix idx, Rcpp::NumericVector weights) {
  const int k = idx.nrow(), n = idx.ncol();
  if (idx.size() != weights.size())
    Rcpp::stop("Expected one weight per neighbor");

  Rcpp::IntegerVector pointers(static_cast<R_xlen_t>(n) + 1);
  Rcpp::IntegerVector next(n, -1);
  for (int row = 0; row < n; ++row) {
    if (row % 4096 == 0)
      Rcpp::checkUserInterrupt();
    const R_xlen_t start = static_cast<R_xlen_t>(row) * k;
    for (R_xlen_t pos = start; pos < start + k; ++pos) {
      const int id = idx[pos];
      if (id < 1 || id > n)
        Rcpp::stop("Neighbor index out of range");
      if (id == row + 1 || weights[pos] == 0)
        continue;
      // Let Matrix sum duplicates from a search backend in its usual order.
      if (next[id - 1] == row)
        return R_NilValue;
      next[id - 1] = row;
      ++pointers[id];
    }
  }

  // Reuse the row markers as write positions for the second pass.
  R_xlen_t total = 0;
  for (int col = 0; col < n; ++col) {
    next[col] = pointers[col];
    total += pointers[col + 1];
    if (total > std::numeric_limits<int>::max())
      Rcpp::stop("Too many nonzeros for a dgCMatrix");
    pointers[col + 1] = static_cast<int>(total);
  }
  Rcpp::IntegerVector rows(Rcpp::no_init(total));
  Rcpp::NumericVector values(Rcpp::no_init(total));
  for (int row = 0; row < n; ++row) {
    if (row % 4096 == 0)
      Rcpp::checkUserInterrupt();
    const R_xlen_t start = static_cast<R_xlen_t>(row) * k;
    for (R_xlen_t pos = start; pos < start + k; ++pos) {
      const int col = idx[pos] - 1;
      if (col == row || weights[pos] == 0)
        continue;
      const int dest = next[col]++;
      rows[dest] = row;
      values[dest] = weights[pos];
    }
  }
  Rcpp::S4 result("dgCMatrix");
  result.slot("Dim") = Rcpp::IntegerVector::create(n, n);
  result.slot("p") = pointers;
  result.slot("i") = rows;
  result.slot("x") = values;
  return result;
}

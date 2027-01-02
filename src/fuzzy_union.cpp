// Symmetrization of a square dgCMatrix and its transpose.
#include "uwot/supervised.h"
#include <Rcpp.h>
#include <algorithm>
#include <limits>

namespace {
struct Columns {
  const Rcpp::IntegerVector p, i;
  const Rcpp::NumericVector x;

  explicit Columns(const Rcpp::S4 &matrix)
      : p(matrix.slot("p")), i(matrix.slot("i")), x(matrix.slot("x")) {}
};

double membership(double a, double b, double mix) {
  if (mix == 1 && uwot::has_full_membership(a, b))
    return 1;
  // Matrix materializes these products before the additions. Preserve that
  // rounding even on targets with fused multiply-add instructions.
  const volatile double product = a * b;
  if (mix == 0)
    return product;
  const double united = (a + b) - product;
  if (mix == 1)
    return united;
  const volatile double union_part = mix * united;
  const volatile double intersection_part = (1 - mix) * product;
  return union_part + intersection_part;
}

// CSC row indices increase within each column. Visit each distinct row once,
// including a one-sided edge with zero membership in the other direction.
template <typename Combine, typename Emit>
void merge_column(const Columns &left, const Columns &right, int col, int nrows,
                  Combine combine, Emit emit) {
  int a = left.p[col], b = right.p[col];
  const int a_end = left.p[col + 1], b_end = right.p[col + 1];
  while (a < a_end || b < b_end) {
    const int row_a = a < a_end ? left.i[a] : nrows;
    const int row_b = b < b_end ? right.i[b] : nrows;
    const int row = std::min(row_a, row_b);
    const double x = row_a == row ? left.x[a++] : 0;
    const double y = row_b == row ? right.x[b++] : 0;
    combine(row, x, y, emit);
  }
}

template <typename Combine>
Rcpp::S4 merge_columns(const Rcpp::S4 &x, const Rcpp::S4 &xt, Combine combine) {
  const Columns left(x), right(xt);
  const Rcpp::IntegerVector dim = x.slot("Dim");
  const int n = dim[0];
  Rcpp::IntegerVector pointers(static_cast<R_xlen_t>(n) + 1);
  R_xlen_t total = 0;
  for (int col = 0; col < n; ++col) {
    if (col % 4096 == 0)
      Rcpp::checkUserInterrupt();
    merge_column(left, right, col, n, combine, [&](int, double) { ++total; });
    if (total > std::numeric_limits<int>::max())
      Rcpp::stop("Too many nonzeros for a dgCMatrix");
    pointers[col + 1] = static_cast<int>(total);
  }

  Rcpp::IntegerVector rows(Rcpp::no_init(total));
  Rcpp::NumericVector values(Rcpp::no_init(total));
  for (int col = 0; col < n; ++col) {
    if (col % 4096 == 0)
      Rcpp::checkUserInterrupt();
    int dest = pointers[col];
    merge_column(left, right, col, n, combine, [&](int row, double value) {
      rows[dest] = row;
      values[dest++] = value;
    });
  }
  Rcpp::S4 result("dgCMatrix");
  result.slot("Dim") = dim;
  result.slot("Dimnames") = x.slot("Dimnames");
  result.slot("p") = pointers;
  result.slot("i") = rows;
  result.slot("x") = values;
  return result;
}
} // namespace

// [[Rcpp::export]]
Rcpp::S4 fused_union_cpp(Rcpp::S4 x, Rcpp::S4 xt, double mix) {
  return merge_columns(x, xt, [mix](int row, double a, double b, auto emit) {
    const double value = membership(a, b, mix);
    if (value != 0)
      emit(row, value);
  });
}

// [[Rcpp::export(rng = false)]]
Rcpp::S4 half_sum_cpp(Rcpp::S4 x, Rcpp::S4 xt) {
  return merge_columns(x, xt, [](int row, double a, double b, auto emit) {
    // Matrix keeps the slot even when halving a subnormal rounds to zero.
    emit(row, (a + b) * 0.5);
  });
}

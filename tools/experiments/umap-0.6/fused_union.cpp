// Benchmark prototype for square, finite dgCMatrix membership graphs.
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
  const double product = a * b;
  if (mix == 0)
    return product;
  const double united = (a + b) - product;
  if (mix == 1)
    return united;
  return mix * united + (1 - mix) * product;
}

// CSC row indices increase within each column. Visit each distinct row once,
// including a one-sided edge with zero membership in the other direction.
template <typename Emit>
void merge_column(const Columns &left, const Columns &right, int col, int nrows,
                  double mix, Emit emit) {
  int a = left.p[col], b = right.p[col];
  const int a_end = left.p[col + 1], b_end = right.p[col + 1];
  while (a < a_end || b < b_end) {
    const int row_a = a < a_end ? left.i[a] : nrows;
    const int row_b = b < b_end ? right.i[b] : nrows;
    const int row = std::min(row_a, row_b);
    const double x = row_a == row ? left.x[a++] : 0;
    const double y = row_b == row ? right.x[b++] : 0;
    const double value = membership(x, y, mix);
    if (value != 0)
      emit(row, value);
  }
}
} // namespace

// x and xt are the directed affinity matrix and its Matrix::t() transpose.
// [[Rcpp::export]]
Rcpp::S4 fused_union_cpp(Rcpp::S4 x, Rcpp::S4 xt, double mix) {
  const Columns left(x), right(xt);
  const Rcpp::IntegerVector dim = x.slot("Dim");
  const int n = dim[0];
  Rcpp::IntegerVector pointers(static_cast<R_xlen_t>(n) + 1);
  R_xlen_t total = 0;
  for (int col = 0; col < n; ++col) {
    merge_column(left, right, col, n, mix, [&](int, double) { ++total; });
    if (total > std::numeric_limits<int>::max())
      Rcpp::stop("Too many nonzeros for a dgCMatrix");
    pointers[col + 1] = static_cast<int>(total);
  }

  Rcpp::IntegerVector rows(Rcpp::no_init(total));
  Rcpp::NumericVector values(Rcpp::no_init(total));
  for (int col = 0; col < n; ++col) {
    int dest = pointers[col];
    merge_column(left, right, col, n, mix, [&](int row, double value) {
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

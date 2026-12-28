// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "moment_sequence.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <ranges>
#include <span>
#include <string>
#include <tuple>
#include <utility>  // IWYU pragma: keep
#include <vector>

namespace preseq {

// clang-format off
// LCOV_EXCL_START
NLOHMANN_DEFINE_TYPE_NON_INTRUSIVE_ONLY_SERIALIZE(
  preseq::moment_sequence_t,
  moments,
  alpha,
  beta
);
// LCOV_EXCL_STOP
// clang-format on

[[nodiscard]] auto
moment_sequence_t::tostring() const -> std::string {
  return nlohmann::json(*this).dump();
}

/// Get measure moments from a histogram of counts. See Good & Toulmin (1953)
/// pp. 49, formula for r*.
///
/// h: a counts histogram, where the entry at index 0 is ignored and the size is
///    at least 2.
[[nodiscard]] static auto
get_measure_moments(const std::span<const double> h) -> std::vector<double> {
  // mu_r = (r + 1)! n_{r+1} / n_1
  assert(std::cmp_greater(std::size(h), 1));
  const auto log_h1 = std::log(h[1]);
  std::vector<double> measure_moments;
  for (auto i = 1; i < std::ssize(h) && h[i] > 0.0; ++i) {
    const auto m = std::exp(std::lgamma(static_cast<double>(i) + 1.0) +
                            std::log(h[i]) - log_h1);
    if (!std::isfinite(m))
      break;
    measure_moments.push_back(m);
  }
  return measure_moments;
}

[[nodiscard]] static constexpr auto
not_positive(const double x) {
  return x <= 0.0 || !std::isfinite(x);
}

// check the moment sequence to avoid non-positive elements and truncate at
// first non-positive element if found
static auto
truncate_before_non_positive(std::vector<double> &moments) {
  const auto lambda = [&](const auto x) { return not_positive(x); };
  const auto first_non_positive = std::ranges::find_if(moments, lambda);
  moments.resize(std::distance(std::begin(moments), first_non_positive));
}

static void
unmodified_chebyshev(moment_sequence_t &ms) {
  const auto n_points = std::ssize(ms.moments) / 2;  // must be floor
  auto a = std::vector(n_points, 0.0);
  auto b = std::vector(n_points - 1, 0.0);
  const auto dim = 2 * n_points;  // down to odd number ??
  auto sigma = std::vector(dim, std::vector(dim, 0.0));
  a[0] = ms.moments[1] / ms.moments[0];  // initialization
  // ADS: sigma[-1][l] = 0??
  // clang-format off
  for (auto l = 0; l < dim; ++l) sigma[0][l] = ms.moments[l];
  for (auto k = 1; k <= n_points; ++k) {
    for (auto l = k; l < dim - k; ++l) {
      sigma[k][l] = sigma[k-1][l + 1] - a[k-1] * sigma[k-1][l];
      if (k > 1) sigma[k][l] -= b[k-2] * sigma[k-2][l];
    }
    if (k == n_points) continue;
    a[k] = sigma[k][k+1] / sigma[k][k] - sigma[k-1][k] / sigma[k-1][k-1];
    b[k-1] = sigma[k][k] / sigma[k-1][k-1];
  }
  // clang-format on
  std::swap(ms.alpha, a);
  std::swap(ms.beta, b);
}

moment_sequence_t::moment_sequence_t(const std::span<const double> m) :
  moments{std::cbegin(m), std::cend(m)} {
  truncate_before_non_positive(moments);
  unmodified_chebyshev(*this);  // calculate 3-term recurrence
}

static void
LU_decomp(std::vector<std::vector<double>> &A, std::vector<int> &P) {
  const auto N = std::ssize(A);
  P = std::views::iota(0, N + 1) | std::ranges::to<std::vector>();

  for (auto i = 0L; i < N; ++i) {
    double maxA{};
    std::int64_t max_i = i;

    for (auto k = i; k < N; ++k) {
      auto absA = std::fabs(A[k][i]);
      if (absA > maxA) {
        maxA = absA;
        max_i = k;
      }
    }

    if (max_i != i) {
      std::swap(P[i], P[max_i]);  // pivoting P
      std::swap(A[i], A[max_i]);  // pivoting rows of A
      ++P[N];  // counting pivots starting from N (for determinant)
    }

    for (auto j = i + 1; j < N; ++j) {
      A[j][i] /= A[i][i];
      for (auto k = i + 1; k < N; ++k)
        A[j][k] -= A[j][i] * A[i][k];
    }
  }
}

[[nodiscard]] static auto
LU_determinant(const std::vector<std::vector<double>> &A,
               const std::span<const int> P) -> double {
  assert(std::size(A) < std::size(P));
  const auto N = std::size(A);
  double det = 1.0;
  for (auto i = 0LU; i < N; ++i)
    det *= A[i][i];
  return (((P[N] - N) % 2 == 0) ? 1 : -1) * det;
}

[[nodiscard]] static auto
get_hankel_matrix(const auto &moments, const auto n)
  -> std::vector<std::vector<double>> {
  assert(std::cmp_less(2 * n - 1, std::size(moments)));
  auto hankel_matrix = std::vector(n, std::vector(n, 0.0));
  for (auto col = 0; col < n; ++col)
    for (auto row = 0; row < n; ++row)
      hankel_matrix[col][row] = moments[col + row];
  return hankel_matrix;
}

[[nodiscard]] static auto
get_shifted_hankel(const auto &moments, const auto n)
  -> std::vector<std::vector<double>> {
  assert(std::cmp_less(2 * n - 1, std::size(moments)));
  auto shifted_hankel_matrix = std::vector(n, std::vector(n, 0.0));
  for (auto col = 0; col < n; ++col)
    for (auto row = 0; row < n; ++row)
      shifted_hankel_matrix[col][row] = moments[col + row + 1];
  return shifted_hankel_matrix;
}

// test Hankel moment matrix to ensure the moment sequence is positive
// definite
[[nodiscard]] auto
get_posdef_moment_sequence(const std::span<const double> hist,
                           const std::uint32_t n_points_max)
  -> std::tuple<std::int64_t, std::vector<double>> {
  static constexpr auto tolerance = 1e-20;
  static constexpr auto min_hankel_dimension = 2LU;

  auto moments = preseq::get_measure_moments(hist);
  if (2 * n_points_max < std::size(moments))
    moments.resize(2 * n_points_max);

  std::int64_t dim = min_hankel_dimension;
  const auto lim = std::ssize(moments) / 2 + 1;
  for (auto dim_attempt = dim; dim_attempt < lim; ++dim_attempt) {
    // do Hankel matrix
    auto hankel_matrix = get_hankel_matrix(moments, dim_attempt);
    std::vector<int> hankel_perm;
    LU_decomp(hankel_matrix, hankel_perm);
    const auto hankel_matrix_det = LU_determinant(hankel_matrix, hankel_perm);

    // do shifted Hankel matrix
    auto shifted = get_shifted_hankel(moments, dim_attempt);
    std::vector<int> shifted_perm;
    LU_decomp(shifted, shifted_perm);
    const auto shifted_det = LU_determinant(shifted, shifted_perm);

    // check that determinants are good
    if (hankel_matrix_det < tolerance || shifted_det < tolerance)
      break;
    dim = dim_attempt;
  }
  moments.resize(2 * (dim + 1));
  return std::tuple{dim, std::move(moments)};
}

/// 3 term relations

/// check 3 term recurrence to avoid non-positive elements truncate if
/// non-positive element found
static void
check_three_term_relation(std::vector<double> &a, std::vector<double> &b) {
  // abort if first entry is zero or smaller
  if (a[0] <= 0.0) {
    a.clear();
    b.clear();
  }
  for (std::uint64_t i = 0; i < std::size(b); ++i)
    // ADS: some strange logic here
    if (b[i] <= 0.0 || !std::isfinite(b[i]) || a[i + 1] <= 0.0 ||
        !std::isfinite(a[i + 1])) {
      b.resize(i);
      a.resize(i + 1);
      break;
    }
}

/// un-normalized 3 term recurrence
void
moment_sequence_t::full_three_term_recurrence(std::vector<double> &full_alpha,
                                              std::vector<double> &full_beta) {
  const auto n_points = std::ssize(moments) / 2;  // floor is required
  auto a = std::vector(n_points, 0.0);
  auto b = std::vector(n_points - 1, 0.0);
  const auto dim = 2 * n_points;
  auto sigma = std::vector(dim, std::vector(dim, 0.0));
  a[0] = moments[1] / moments[0];  // initialization
  // sigma[-1][l] = 0
  for (auto l = 0; l < dim; ++l)
    sigma[0][l] = moments[l];
  for (auto k = 1; k <= n_points; ++k) {
    for (auto l = k; l < dim - k; ++l) {
      sigma[k][l] = sigma[k - 1][l + 1] - a[k - 1] * sigma[k - 1][l];
      if (k > 1)
        sigma[k][l] -= b[k - 2] * sigma[k - 2][l];
    }
    if (k != n_points) {
      a[k] =
        sigma[k][k + 1] / sigma[k][k] - sigma[k - 1][k] / sigma[k - 1][k - 1];
      b[k - 1] = sigma[k][k] / sigma[k - 1][k - 1];
    }
  }
  std::swap(full_alpha, a);
  std::swap(full_beta, b);
}

/// Quadrature Methods

/// one iteration of QR:
/// following eq's 3.3 of Golub & Welsh
/// one iteration is Z_N-1*Z_N-2*...*Z_1*X*Z_1*...*Z_N-1
/// Z_j is givens matrix to zero out the j+1,j'th element of X
static void
QR_iteration(std::vector<double> &alpha,
             std::vector<double> &beta,
             std::vector<double> &weights) {
  // initialize variables
  const auto alpha_dim = std::size(alpha);
  auto sin_theta = std::vector(alpha_dim, 0.0);
  auto cos_theta = std::vector(alpha_dim, 0.0);

  auto a = std::vector(alpha_dim, 0.0);
  auto a_bar = std::vector(alpha_dim, 0.0);
  a_bar[0] = alpha[0];

  auto b = beta;
  auto b_bar = std::vector(alpha_dim, 0.0);
  b_bar[0] = alpha[0];
  auto b_tilde = std::vector(alpha_dim, 0.0);
  b_tilde[0] = beta[0];

  auto d = std::vector(alpha_dim, 0.0);
  d[0] = beta[0];

  auto z = weights;
  auto z_bar = std::vector(std::size(weights), 0.0);
  z_bar[0] = z[0];

  for (std::uint64_t j = 0; j + 1 < alpha_dim; ++j) {
    // for d and b_bar, j here is j-1 in G&W
    if (d[j] == 0.0 && b_bar[j] == 0.0) {  // ADS: need tolerance here
      sin_theta[j] = 0.0;
      cos_theta[j] = 1.0;
    }
    else {
      sin_theta[j] = d[j] / std::sqrt(d[j] * d[j] + b_bar[j] * b_bar[j]);
      cos_theta[j] = b_bar[j] / std::sqrt(d[j] * d[j] + b_bar[j] * b_bar[j]);
    }

    a[j] = (a_bar[j] * cos_theta[j] * cos_theta[j] +
            2 * b_tilde[j] * cos_theta[j] * sin_theta[j] +
            alpha[j + 1] * sin_theta[j] * sin_theta[j]);

    a_bar[j + 1] = (a_bar[j] * sin_theta[j] * sin_theta[j] -
                    2 * b_tilde[j] * cos_theta[j] * sin_theta[j] +
                    alpha[j + 1] * cos_theta[j] * cos_theta[j]);

    if (j != 0)
      b[j - 1] = std::sqrt(d[j] * d[j] + b_bar[j] * b_bar[j]);

    b_bar[j + 1] = ((a_bar[j] - alpha[j + 1]) * sin_theta[j] * cos_theta[j] +
                    b_tilde[j] * (sin_theta[j] * sin_theta[j] -
                                  cos_theta[j] * cos_theta[j]));

    b_tilde[j + 1] = -beta[j + 1] * cos_theta[j];

    d[j + 1] = beta[j + 1] * sin_theta[j];

    z[j] = z_bar[j] * cos_theta[j] + weights[j + 1] * sin_theta[j];

    z_bar[j + 1] = z_bar[j] * sin_theta[j] - weights[j + 1] * cos_theta[j];
  }

  // last entries set equal to final "holding" values
  a.back() = a_bar.back();
  b.back() = b_bar.back();
  z.back() = z_bar.back();

  std::swap(alpha, a);
  std::swap(beta, b);
  std::swap(weights, z);
}

[[nodiscard]] static auto
check_positivity(const std::span<const double> v) -> bool {
  const auto lambda = [&](const auto x) { return not_positive(x); };
  return std::ranges::find_if(v, lambda) == std::cend(v);
}

auto
moment_sequence_t::lower_quadrature_rules(const std::uint64_t n_points,
                                          const std::uint64_t max_iter)
  -> std::tuple<std::vector<double>, std::vector<double>> {
  static constexpr auto tol = 1e-20;
  const auto abs_sum = [](const auto a, const auto b) {
    return a + std::fabs(b);
  };
  const auto abs_sum_vec = [&](const auto &v) {
    return std::reduce(std::cbegin(v), std::cend(v), 0.0, abs_sum);
  };
  // make sure that the number of points will be at most n_points
  auto a = alpha;
  if (n_points < std::size(a))
    a.resize(n_points);
  auto b = beta;
  if (n_points < std::size(b) + 1)
    b.resize(n_points - 1);

  check_three_term_relation(a, b);

  // See Gautschi pgs 10-13,
  // the nu here is the square of the off-diagonal of the Jacobi matrix
  std::ranges::for_each(b, [](auto &b_val) { b_val = std::sqrt(b_val); });

  auto eigenvec = std::vector(std::size(a), 0.0);
  eigenvec[0] = 1.0;
  auto eigenvals = a;
  auto qr_beta = b;

  // in QR, off-diagonals go to zero use off diags for convergence
  auto error_sum = abs_sum_vec(qr_beta);
  for (auto iter = 0LU; iter < max_iter && error_sum > tol; ++iter) {
    QR_iteration(eigenvals, qr_beta, eigenvec);
    error_sum = abs_sum_vec(qr_beta);
  }

  // eigenvalues are on diagonal of J
  if (!check_positivity(eigenvals))
    return {};

  // square entries in the weights vector
  std::ranges::for_each(eigenvec, [](auto &x) { x *= x; });

  return std::tuple{std::move(eigenvals), std::move(eigenvec)};
}

}  // namespace preseq

[[nodiscard]] auto
to_string(const preseq::moment_sequence_t &x) -> std::string {
  return x.tostring();
}

[[nodiscard]] auto
to_string(const std::span<const preseq::moment_sequence_t> x) -> std::string {
  static constexpr auto n_indent = 4;
  return nlohmann::json(x).dump(n_indent);
}

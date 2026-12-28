// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#ifndef MOMENT_SEQUENCE_HPP_
#define MOMENT_SEQUENCE_HPP_

#include <cstdint>
#include <format>
#include <ostream>
#include <random>
#include <ranges>
#include <span>
#include <string>
#include <vector>

namespace preseq {

// test Hankel moment matrix to ensure the moment sequence is positive definite
[[nodiscard]] auto
get_posdef_moment_sequence(const std::span<const double> hist,
                           const std::uint32_t n_points_max)
  -> std::tuple<std::int64_t, std::vector<double>>;

struct moment_sequence_t {
  moment_sequence_t() = default;
  explicit moment_sequence_t(const std::span<const double> observed_moments);
  moment_sequence_t(const std::span<const double> alpha,
                    const std::span<const double> beta) :
    alpha(std::cbegin(alpha), std::cend(alpha)),
    beta(std::cbegin(beta), std::cend(beta)) {};

  // quadrature rules using QR on Jacobi matrix
  [[nodiscard]] auto
  lower_quadrature_rules(const std::uint64_t n_points,
                         const std::uint64_t max_iter)
    -> std::tuple<std::vector<double>, std::vector<double>>;

  auto
  operator<=>(const moment_sequence_t &) const = default;

  [[nodiscard]] auto
  tostring() const -> std::string;

  void
  full_three_term_recurrence(std::vector<double> &full_alpha,
                             std::vector<double> &full_beta);

  std::vector<double> moments;
  std::vector<double> alpha;  // alpha from 3-term recurrence
  std::vector<double> beta;   // beta from 3-term recurrence
};

}  // namespace preseq

[[nodiscard]] auto
to_string(const preseq::moment_sequence_t &) -> std::string;

[[nodiscard]] auto
to_string(const std::span<const preseq::moment_sequence_t>) -> std::string;

#endif  // MOMENT_SEQUENCE_HPP_

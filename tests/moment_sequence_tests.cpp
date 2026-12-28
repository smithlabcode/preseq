// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include <moment_sequence.hpp>

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <format>
#include <ranges>
#include <sstream>
#include <vector>

TEST(moment_sequence_tests, default_constructor) {
  preseq::moment_sequence_t ms{};
  EXPECT_EQ(ms, preseq::moment_sequence_t{});
}

// clang-format off
static constexpr auto counts_hist = {
  0.0,
  982419.0,
  6060.0,
  214.0,
  63.0,
  32.0,
  21.0,
  14.0,
  9.0,
  6.0,
  3.0,
  6.0,
  2.0,
  2.0,
  2.0,
  3.0,
  2.0,
  0.0,
  0.0,
  0.0,
  0.0,
  0.0,
  0.0,
  0.0,
  2.0,
  0.0,
  0.0,
  0.0,
  0.0,
  0.0,
  0.0,
  1.0,
};
// clang-format on

static constexpr auto measure_moments = {
  1.0,
  0.012336894950118023,
  0.0013069779798639885,
  0.0015390581818959124,
  0.003908719192116598,
  0.015390581818959114,
  0.07182271515514259,
  0.3693739636550193,
  2.2162437819301104,
  11.081218909650564,
  243.78681601231247,
  975.1472640492466,
  12676.914432640246,
  177476.80205696283,
  3993228.046281677,
  42594432.49367112,
};

TEST(moment_sequence_tests, get_posdef_moment_sequence) {
  static constexpr auto n_points_expected = 4;
  static constexpr auto posdef_moments_size_expected = 10;
  const auto [n_points, posdef_moments] = preseq::get_posdef_moment_sequence(
    measure_moments, std::size(measure_moments));
  EXPECT_EQ(n_points, n_points_expected);
  EXPECT_EQ(std::size(posdef_moments), posdef_moments_size_expected);
}

TEST(moment_sequence_tests, lower_quadrature_rules) {
  static constexpr auto n_points = 4;
  static constexpr auto max_iter = 100;
  preseq::moment_sequence_t ms(measure_moments);
  auto [points, weights] = ms.lower_quadrature_rules(n_points, max_iter);
  EXPECT_EQ(std::size(points), n_points);
  EXPECT_EQ(std::size(points), std::size(weights));
}

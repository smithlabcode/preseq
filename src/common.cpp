// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "common.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

void
write_complexity_curve(const std::string &outfile,
                       const std::span<const std::string> header,
                       const std::span<const double> points,
                       const std::span<const double> estimates,
                       const std::span<const double> lower_ci,
                       const std::span<const double> upper_ci) {
  static constexpr auto row_fmt = "{}\t{}\t{}\t{}";
  if (std::size(header) != 4)
    throw std::runtime_error("incorrect header size (must be 4)");
  const auto n_points = std::size(points);
  if (n_points != std::size(estimates) || n_points != std::size(lower_ci) ||
      n_points != std::size(upper_ci))
    throw std::runtime_error(
      "unequal sized vectors in write_predicted_complexity_curve");
  std::ofstream out(outfile);
  if (!out)
    throw std::runtime_error("failed to open output file: " + outfile);
  std::println(out, row_fmt, header[0], header[1], header[2], header[3]);
  const auto toi = [](const auto x) -> std::int64_t { return std::round(x); };
  for (auto i = 0; i < std::ssize(estimates); ++i)
    std::println(out, row_fmt,       //
                 toi(points[i]),     //
                 toi(estimates[i]),  //
                 toi(lower_ci[i]),   //
                 toi(upper_ci[i]));
}

void
write_complexity_curve(const std::string &outfile,
                       const std::span<const std::string> header,
                       const std::span<const double> points,
                       const std::span<const double> estimates) {
  static constexpr auto row_fmt = "{}\t{}";
  if (std::size(header) != 2)
    throw std::runtime_error("incorrect header size (must be 2)");
  if (std::size(points) != std::size(estimates))
    throw std::runtime_error("unequal sized vectors in write_complexity_curve");
  std::ofstream out(outfile);
  if (!out)
    throw std::runtime_error("failed to open output file: " + outfile);
  std::println(out, row_fmt, header[0], header[1]);
  const auto toi = [](const auto x) -> std::int64_t { return std::round(x); };
  for (auto i = 0ul; i < std::size(estimates); ++i)
    std::println(out, row_fmt, toi(points[i]), toi(estimates[i]));
}

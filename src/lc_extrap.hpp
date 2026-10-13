// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#ifndef SRC_LC_EXTRAP_HPP_
#define SRC_LC_EXTRAP_HPP_

#include <span>

constexpr auto lc_extrap_about_msg =
  R"(Estimate an extrapolated complexity curve)";

auto
lc_extrap_main(const std::span<char *> args) -> int;

#endif  // SRC_LC_EXTRAP_HPP_

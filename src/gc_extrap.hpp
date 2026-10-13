// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#ifndef SRC_GC_EXTRAP_HPP_
#define SRC_GC_EXTRAP_HPP_

#include <span>

static constexpr auto gc_extrap_about_msg =
  R"(Estimate the fraction of the genome covered by reads)";

auto
gc_extrap_main(const std::span<char *> args) -> int;

#endif  // SRC_GC_EXTRAP_HPP_

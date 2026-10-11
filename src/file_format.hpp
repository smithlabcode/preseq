// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#ifndef SRC_FILE_FORMAT_HPP_
#define SRC_FILE_FORMAT_HPP_

#include "nlohmann/json.hpp"

#include <array>
#include <cstdint>
#include <format>
#include <span>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <variant>

namespace preseq {
enum class file_format : std::uint8_t {
  unknown,
  bed,
  bam,
  sam,
  counts_histogram,
  counts,
};

// clang-format off
static constexpr auto file_format_names_impl = std::array{
  "unknown",
  "bed",
  "BAM",
  "SAM",
  "counts histogram",
  "counts",
};
// clang-format on

static constexpr std::span file_format_names = file_format_names_impl;

// clang-format off
// NOLINTNEXTLINE
NLOHMANN_JSON_SERIALIZE_ENUM(
  file_format,
  {
    {file_format::unknown, "unknown"},
    {file_format::bed, "bed"},
    {file_format::bam, "BAM"},
    {file_format::sam, "SAM"},
    {file_format::counts_histogram, "counts histogram"},
    {file_format::counts, "counts"},
  })
// clang-format on

[[nodiscard]] inline constexpr auto
is_unknown(const file_format f) {
  return f == file_format::unknown;
}

[[nodiscard]] inline constexpr auto
is_bed(const file_format f) {
  return f == file_format::bed;
}

[[nodiscard]] inline constexpr auto
is_bam(const file_format f) {
  return f == file_format::bam;
}

[[nodiscard]] inline constexpr auto
is_sam(const file_format f) {
  return f == file_format::sam;
}

[[nodiscard]] inline constexpr auto
is_counts(const file_format f) {
  return f == file_format::counts;
}

[[nodiscard]] inline constexpr auto
is_counts_histogram(const file_format f) {
  return f == file_format::counts_histogram;
}

[[nodiscard]] inline constexpr auto
is_mapped_reads(const file_format f) {
  return is_bam(f) || is_sam(f);
}

}  // namespace preseq

template <>
struct std::formatter<preseq::file_format> : std::formatter<std::string> {
  auto
  format(const preseq::file_format &f, auto &ctx) const {
    return std::formatter<std::string>::format(
      preseq::file_format_names[std::to_underlying(f)], ctx);
  }
};

[[nodiscard]] auto
get_file_format(const std::string &filename)
  -> std::tuple<preseq::file_format, std::string>;

#endif  // SRC_FILE_FORMAT_HPP_

// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#ifndef SRC_LOAD_DATA_FOR_COMPLEXITY_HPP_
#define SRC_LOAD_DATA_FOR_COMPLEXITY_HPP_

#include <cstddef>
#include <cstdint>
#include <string>
#include <tuple>
#include <vector>

[[nodiscard]] auto
load_coverage_counts(const std::string &input_file_name,
                     const std::uint32_t seed,
                     const std::size_t bin_size,
                     const std::size_t max_width)
  -> std::tuple<std::size_t, std::size_t, std::vector<double>>;

[[nodiscard]] auto
load_histogram(const std::string &filename)
  -> std::tuple<std::size_t, std::vector<double>>;

[[nodiscard]] auto
load_counts(const std::string &input_file_name)
  -> std::tuple<std::size_t, std::vector<double>>;

[[nodiscard]] auto
load_counts_bed(const std::string &input_file_name)
  -> std::tuple<std::size_t, std::vector<double>>;

[[nodiscard]] auto
load_counts_bam(const std::uint32_t n_threads,
                const std::string &input_file_name)
  -> std::tuple<std::size_t, std::vector<double>>;

[[nodiscard]] auto
load_coverage_counts_bam(const std::uint32_t n_threads,
                         const std::string &input_file_name,
                         const std::uint32_t seed,
                         const std::size_t bin_size,
                         const std::size_t max_width)
  -> std::tuple<std::size_t, std::size_t, std::vector<double>>;

#endif  // SRC_LOAD_DATA_FOR_COMPLEXITY_HPP_

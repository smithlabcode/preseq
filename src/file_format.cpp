// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "file_format.hpp"

#include <htslib/sam.h>

#include <array>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>

[[nodiscard]] auto
get_file_format_impl(const std::string &filename)
  -> std::tuple<preseq::file_format, std::string> {
  // ADS: this seems like it might not always be 'format' is 'unknown'
  static constexpr auto max_lines = 10;
  std::uint32_t n_lines{};
  std::uint32_t hist_count_1{};
  std::uint32_t hist_count_2{};
  std::uint32_t count_1{};
  std::string remainder{};
  bool counts_histogram_ok{true};
  bool counts_ok{true};
  std::ifstream in(filename);
  std::string line;
  while (std::getline(in, line) && n_lines++ < max_lines) {
    std::istringstream iss(line);
    if (!(iss >> hist_count_1 >> hist_count_2))
      counts_histogram_ok = false;
    else if (iss >> remainder)
      counts_histogram_ok = false;

    iss.clear();
    iss.seekg(0);
    if (!(iss >> count_1))
      counts_ok = false;
    else if (iss >> remainder)
      counts_ok = false;
  }
  if (counts_histogram_ok)
    return {preseq::file_format::counts_histogram, "counts histogram"};
  if (counts_ok)
    return {preseq::file_format::counts, "counts"};
  return {preseq::file_format::unknown, "unknown file format"};
}

[[nodiscard]] auto
get_file_format(const std::string &filename)
  -> std::tuple<preseq::file_format, std::string> {
  const auto [fmt, descr] = [&] {
    const std::unique_ptr<htsFile, int (*)(htsFile *)> fp(
      hts_open(std::data(filename), "r"), &hts_close);
    if (!fp)
      throw std::runtime_error("failed to open file: " + filename);
    const auto fmt = hts_get_format(fp.get());
    const auto descr = std::string{std::unique_ptr<char, void (*)(void *)>(
                                     hts_format_description(fmt), &free)
                                     .get()};
    return std::tuple{fmt, descr};
  }();
  if (fmt->format == bam)
    return {preseq::file_format::bam, descr};
  if (fmt->format == sam)
    return {preseq::file_format::sam, descr};
  if (fmt->format == bed)
    return {preseq::file_format::bed, descr};
  return get_file_format_impl(filename);
}

// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "file_format.hpp"

#include <htslib/sam.h>

#include <cstdlib>
#include <fstream>
#include <iterator>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>

[[nodiscard]] static auto
get_file_format_impl(const std::string &filename)
  -> std::tuple<preseq::file_format, std::string> {
  // ADS: this seems like it might not always be 'format' is 'unknown'
  static constexpr auto max_lines = 10;
  std::uint32_t n_lines{};
  std::uint32_t hist_count_1{};
  std::uint32_t hist_count_2{};
  std::uint32_t count_1{};
  std::string remainder{};

  // ADS: need to check for BED format that uses spaces and not tabs
  std::string chrom_name;
  std::int32_t bed_start{};  // same type as hts_pos_t
  std::int32_t bed_stop{};   // same type as hts_pos_t
  std::string name{};
  double score{};
  std::string strand_str{};  // string for parsing; only first char tested

  bool counts_histogram_ok{true};
  bool counts_ok{true};
  bool bed_ok{true};
  std::ifstream in(filename);
  std::string line;
  while (std::getline(in, line) && n_lines++ < max_lines) {
    std::istringstream iss(line);
    // check for histogram
    if (!(iss >> hist_count_1 >> hist_count_2))
      counts_histogram_ok = false;
    else if (iss >> remainder)
      counts_histogram_ok = false;

    // check for counts
    iss.clear();
    iss.seekg(0);
    if (!(iss >> count_1))
      counts_ok = false;
    else if (iss >> remainder)
      counts_ok = false;

    // check for bed
    iss.clear();
    iss.seekg(0);
    if (!(iss >> chrom_name >> bed_start >> bed_stop) || bed_start < 0 ||
        bed_stop < bed_start)
      bed_ok = false;
    else {
      if (iss >> remainder) {
        // Only check remaining columns if they exist
        std::istringstream iss_full(line);
        bed_ok = bed_ok &&
                 (iss_full >> chrom_name >> bed_start >> bed_stop >> name >>
                  score >> strand_str) &&
                 (strand_str[0] == '+' || strand_str[0] == '-');
      }
    }
  }

  if (bed_ok)
    return {preseq::file_format::bed, "BED (not all tab separated)"};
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

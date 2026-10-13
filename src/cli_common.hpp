// SPDX-License-Identifier: MIT; Copyright 2026 Andrew D Smith

#ifndef SRC_CLI_COMMON_HPP_
#define SRC_CLI_COMMON_HPP_

#define CLI11_ENABLE_EXTRA_VALIDATORS 1

#include <CLI11/CLI11.hpp>

#include <cctype>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {
static constexpr std::int64_t gigabases = 1'000'000'000;
static constexpr std::int64_t megabases = 1'000'000;
static constexpr std::int64_t kilobases = 1'000;
using std::string_literals::operator""s;
const auto size_from_units_map = std::map{
  std::pair{"G"s, gigabases},
  {"M"s, megabases},
  {"k"s, kilobases},
};

class preseq_formatter : public CLI::Formatter {
  static constexpr auto total_output_width_ = 80;

public:
  preseq_formatter() : Formatter() {
    CLI::FormatterBase::enable_default_flag_values_ = false;
  }
  auto
  make_option_desc(const CLI::Option *opt) const -> std::string override {
    const auto max_descr_width = right_column_width_;
    std::istringstream iss{opt->get_description()};
    const std::vector<std::string> words{
      std::istream_iterator<std::string>{iss}, {}};
    std::string r{words[0]};
    std::uint32_t width = std::size(words[0]);
    for (auto i = 1u; i < std::size(words); ++i) {
      if (width == 0 || width + std::size(words[i]) < max_descr_width) {
        r += ' ';
        ++width;
      }
      else {
        r += '\n';
        width = 0;
      }
      r += words[i];
      width += std::size(words[i]);
    }
    return r;
  }
  auto
  column_width(const std::size_t val) -> void {
    column_width_ = val;
    right_column_width_ = total_output_width_ - column_width_;
  }
};
}  // namespace

inline auto
setup_app(CLI::App &app,
          const std::string &about_msg,
          const std::string &cmd_name,
          const std::string &footer_msg,
          const int column_width,
          const double alignment_ratio) -> void {
  app.description(about_msg);
  app.failure_message(
    [&](const CLI::App *a, const CLI::Error &b) -> std::string {
      return std::format("preseq command: {}\n", cmd_name) +
             CLI::FailureMessage::simple(a, b);
    });
  app.usage(std::format("Usage: preseq {} [OPTIONS]", cmd_name));
  if (!footer_msg.empty())
    app.footer(footer_msg);
  app.formatter(std::make_shared<preseq_formatter>());
  // NOLINTBEGIN(cppcoreguidelines-avoid-magic-numbers)
  app.get_formatter()->column_width(column_width);
  app.get_formatter()->long_option_alignment_ratio(alignment_ratio);
  // NOLINTEND(cppcoreguidelines-avoid-magic-numbers)
}

static inline const auto size_from_units =
  CLI::AsNumberWithUnit(size_from_units_map);

#endif  // SRC_CLI_COMMON_HPP_

// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "cli_common.hpp"

#include <CLI11/CLI11.hpp>

#include <format>
#include <memory>
#include <string>

auto
setup_app(CLI::App &app,
          const std::string &about_msg,
          const std::string &cmd_name,
          const std::string &footer_msg,
          const int column_width,
          const double alignment_ratio) -> void {
  app.description(about_msg);
  app.failure_message(
    [cmd_name](const CLI::App *a, const CLI::Error &b) -> std::string {
      return std::format("preseq command: {}\n", cmd_name) +
             CLI::FailureMessage::simple(a, b);
    });
  app.usage(std::format("Usage: preseq {} [OPTIONS]", cmd_name));
  if (!footer_msg.empty())
    app.footer(footer_msg);
  app.formatter(std::make_shared<preseq_formatter>());
  app.get_formatter()->column_width(column_width);
  app.get_formatter()->long_option_alignment_ratio(
    static_cast<float>(alignment_ratio));
}

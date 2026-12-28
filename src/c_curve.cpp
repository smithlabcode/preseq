// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "c_curve.hpp"
#include "cli_common.hpp"
#include "common.hpp"
#include "file_format.hpp"
#include "load_data_for_complexity.hpp"

#include <libpreseq.hpp>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <format>
#include <iterator>
#include <memory>
#include <numeric>
#include <print>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

auto
c_curve_main(const std::span<char *> args) -> int {
  static constexpr auto cmd_name = "c_curve";
  static constexpr auto n_points_default = 100;

  double step_size{};
  std::string outfile;
  std::string infile;
  std::string histogram_outfile;

  bool verbose{};

  std::uint32_t n_threads{1};
  std::uint32_t n_points{n_points_default};

  CLI::App app{c_curve_about_msg};
  app.failure_message(
    [&](const CLI::App *a, const CLI::Error &b) -> std::string {
      return std::format("preseq command: {}\n", cmd_name) +
             CLI::FailureMessage::simple(a, b);
    });
  app.usage(std::format("Usage: preseq {} [OPTIONS]", cmd_name));
  if (std::ssize(args) >= 2)
    app.footer(" ");  // DESCRIPTION

  // NOLINTBEGIN(cppcoreguidelines-avoid-magic-numbers)
  app.formatter(std::make_shared<preseq_formatter>());
  app.get_formatter()->column_width(22);
  app.get_formatter()->long_option_alignment_ratio(0.2);
  // NOLINTEND(cppcoreguidelines-avoid-magic-numbers)

  // clang-format off
  app.add_option("INPUT", infile, "input file (hist/BED/BAM/SAM/values)")
    ->required()
    ->option_text("FILE")
    ->check(CLI::ExistingFile);
  app.add_option("-o,--output", outfile, "Output file. Two columns, has header.")
    ->required()
    ->option_text("FILE");
  const auto step_size_opt =
    app.add_option("-s,--step", step_size,
                   "Step size. Must be smaller than data size.")
    ->option_text("FLOAT");
  app.add_option("-p,--points", n_points,
                 "Number of interpolation points. Excludes step size.")
    ->option_text("INT")
    ->excludes(step_size_opt);
  app.add_option("-t,--threads", n_threads,
                 std::format("threads for reading BAM (this machine supports: {})",
                             std::thread::hardware_concurrency()))
    ->option_text(std::format("[{}]", n_threads));
  app.add_option("--hist", histogram_outfile, "save coverage histogram (for debugging)")
    ->group("")  // Hidden option
    ->option_text("FILE");
  app.add_flag("-v,--verbose", verbose, "print more info about the data");
  // clang-format on

  if (std::ssize(args) == 1) {
    std::println("{}", app.help());
    return EXIT_SUCCESS;
  }
  CLI11_PARSE(app, std::ssize(args), std::data(args));

  const auto [input_format, input_descr] = get_file_format(infile);
  if (is_unknown(input_format)) {
    std::println("error reading {}: {}", infile, input_descr);
    return EXIT_FAILURE;
  }

  if (verbose)
    std::println("{}: {}\n"
                 "loading reads...",
                 infile, input_descr);

  const auto [n_reads, counts_hist] = [&] {
    switch (input_format) {
    case preseq::file_format::counts_histogram:
      return load_histogram(infile);
    case preseq::file_format::counts:
      return load_counts(infile);
    case preseq::file_format::bam:
    case preseq::file_format::sam:
      return load_counts_bam(infile, n_threads);
    case preseq::file_format::bed:
      return load_counts_bed(infile);
    default:
      throw std::runtime_error(std::format("bad format: {}", input_format));
    }
  }();

  const auto n_total = get_counts_from_hist(counts_hist);
  if (step_size > 0)
    n_points = static_cast<std::uint32_t>(as_frac(n_total, step_size));

  if (verbose) {
    const auto gt0 = [](const auto c) { return c > 0.0; };
    const auto distinct_counts = std::ranges::count_if(counts_hist, gt0);
    const auto max_observed_count = std::size(counts_hist) - 1;
    const double distinct_obs =
      std::reduce(std::cbegin(counts_hist), std::cend(counts_hist));
    std::println("data characteristics");
    std::println("  total reads:     {}\n"
                 "  distinct reads:  {}\n"
                 "  reads seen once: {}\n"
                 "  distinct counts: {}\n"
                 "  max count:       {}\n",
                 n_reads,              //
                 distinct_obs,         //
                 counts_hist[1],       //
                 distinct_counts,      //
                 max_observed_count);  //
  }
  if (!histogram_outfile.empty())
    report_histogram(histogram_outfile, counts_hist);

  if (n_points < 2) {
    std::println("too few interpolation points; change step size");
    return EXIT_FAILURE;
  }

  const auto interps =
    step_size_opt->empty()
      ? libpreseq::interpolate_distinct_points(counts_hist, n_points)
      : libpreseq::interpolate_distinct_step(counts_hist, step_size);
  using std::string_literals::operator""s;
  const auto header = std::vector({
    "N_TOTAL"s,
    "N_DISTINCT"s,
  });
  auto points = std::vector(1, 0.0);
  auto estimates = std::vector(1, 0.0);
  for (const auto &[p, v] : interps) {
    points.emplace_back(p);
    estimates.emplace_back(v);
  }
  write_complexity_curve(outfile, header, points, estimates);

  return EXIT_SUCCESS;
}

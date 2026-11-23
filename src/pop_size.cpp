// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "pop_size.hpp"

#include "cli_common.hpp"
#include "common.hpp"
#include "file_format.hpp"
#include "load_data_for_complexity.hpp"

#include <CLI11/CLI11.hpp>
#include <libpreseq.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <numeric>
#include <print>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

auto
pop_size_main(const std::span<char *> args) -> int {
  static constexpr auto cmd_name = "pop_size";
  static constexpr auto diagonal{0};
  static constexpr auto max_extrap_default = 10'000'000'000.0;
  static constexpr auto max_terms_default = 100;
  static constexpr auto step_size_default = 1'000'000.0;
  static constexpr auto n_bootstraps_default = 100;
  static constexpr auto c_level_default = 0.95;
  static constexpr auto min_required_counts = 4;
  static const std::string min_required_counts_error_message =
    std::format("max count before zero is less than min required count ({}) "
                "duplicates removed",
                min_required_counts);

  std::string outfile;
  std::string infile;

  std::uint64_t max_terms{max_terms_default};
  double max_extrap{max_extrap_default};
  double step_size{step_size_default};
  std::size_t n_bootstraps{n_bootstraps_default};
  double c_level{c_level_default};
  std::uint32_t seed{};

  bool verbose{};
  bool single_estimate{};
  bool allow_defects{};

  std::uint32_t n_threads{1};

  CLI::App app{pop_size_about_msg};
  auto argv = app.ensure_utf8(std::data(args));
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
  app.get_formatter()->column_width(24);
  app.get_formatter()->long_option_alignment_ratio(0.20);
  // NOLINTEND(cppcoreguidelines-avoid-magic-numbers)

  // clang-format off
  app.set_help_flag("-h,--help", "print a detailed help message and exit");
  app.add_option("INPUT", infile, "input file (hist/BED/BAM/SAM/values)")
    ->required()
    ->option_text(" ")
    ->check(CLI::ExistingFile)
    ->check(CLI::ReadPermissions);
  app.add_option("-o,--output", outfile, "output filename (directory must exist)")
    ->option_text("FILE")
    ->required();
  app.add_option("-e,--extrap", max_extrap, "maximum extrapolation (must be integer)")
    ->option_text("INT")
    ->check(CLI::PositiveNumber);
  app.add_option("-s,--step", step_size, "extrapolation step size");
  app.add_option("-n,--boots", n_bootstraps, "number of bootstraps");
  app.add_option("-c,--cval", c_level, "level for confidence intervals");
  app.add_option("-x,--terms", max_terms, "maximum terms in estimator");
  app.add_option("-r,--seed", seed, "seed for random number generator");
  app.add_flag("-q,--quick", single_estimate, "no bootstraps for confidence intervals");
  app.add_flag("-d,--defects", allow_defects, "no testing for defects");
  app.add_flag("-v,--verbose", verbose, "print more info");
  // clang-format on

  if (std::ssize(args) < 2) {
    std::println("{}", app.help());
    return EXIT_SUCCESS;
  }
  CLI11_PARSE(app, std::ssize(args), argv);

  if (!positive_integer(max_extrap)) {
    std::println("not integer: {}", max_extrap);
    return EXIT_FAILURE;
  }

  const auto [input_format, input_descr] = get_file_format(infile);
  if (is_unknown(input_format)) {
    std::println("error reading {}: {}", infile, input_descr);
    return EXIT_FAILURE;
  }

  if (verbose)
    std::println("{}: {}\n"
                 "reading data...",
                 infile, input_descr);

  const auto [n_observations, counts_hist] = [&] {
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

  const std::uint64_t max_observed_count = std::size(counts_hist) - 1;
  const auto distinct_reads =
    std::accumulate(std::cbegin(counts_hist), std::cend(counts_hist), 0.0);

  // ensure that the max terms are acceptable
  const auto first_zero = preseq::get_first_zero(counts_hist);
  max_terms = std::min(max_terms, first_zero - 1);
  max_terms = max_terms - (max_terms % 2 == 1);
  if (max_extrap == 0.0)
    max_extrap = max_extrap_default * distinct_reads;

  /// ADS: need logic for this
  // const auto step_size = as_frac(max_extrap - distinct_reads,
  // n_desired_steps);
  const auto distinct_counts =
    std::ranges::count_if(counts_hist, [](const auto x) { return x > 0.0; });

  if (verbose)
    std::println("TOTAL READS     = {}"
                 "DISTINCT READS  = {}"
                 "DISTINCT COUNTS = {}"
                 "MAX COUNT       = {}"
                 "COUNTS OF 1     = {}"
                 "MAX TERMS       = {}",
                 n_observations,      //
                 distinct_reads,      //
                 distinct_counts,     //
                 distinct_counts,     //
                 max_observed_count,  //
                 counts_hist[1],      //
                 max_terms            //
    );

  // check to make sure library is not overly saturated
  const double two_fold_extrap = preseq::good_toulmin_2x(counts_hist);
  if (two_fold_extrap < 0.0)
    throw std::runtime_error(
      "Saturation expected at double initial sample size."
      " Unable to extrapolate");

  // check that min required count is satisfied
  if (max_terms < min_required_counts)
    throw std::runtime_error(min_required_counts_error_message);

  if (verbose)
    std::println("[ESTIMATING YIELD CURVE]");

  if (single_estimate) {
    const auto estimates = preseq::extrapolate_once(
      counts_hist, max_terms, diagonal, allow_defects, step_size, max_extrap);
    if (estimates.empty())
      throw std::runtime_error(
        "single estimate failed, run full mode for estimates");

    std::ofstream of;
    if (!outfile.empty())
      of.open(outfile.data());
    std::ostream out(outfile.empty() ? std::cout.rdbuf() : of.rdbuf());

    std::println(out, "TOTAL_READS\tEXPECTED_DISTINCT");
    std::println(out, "0\t0");
    for (auto i = 0LU; i < std::size(estimates); ++i)
      std::println(out, "{}\t{}",
                   std::round(static_cast<double>(i + 1) * step_size),
                   estimates[i]);
  }
  else {
    if (verbose)
      std::println("[BOOTSTRAPPING HISTOGRAM]");

    const std::uint64_t max_iter = 100 * n_bootstraps;
    const auto cfa = preseq::cfa_t{
      .max_terms = max_terms,
      .diagonal = diagonal,
      .allow_defects = allow_defects,
      .rng_seed = seed,
      .target_bootstraps = n_bootstraps,
      .max_iterations = max_iter,
      .step_size = step_size,
      .max_extrap = max_extrap,
    };
    const auto estimates = extrapolate_bootstrap(cfa, counts_hist);
    if (verbose)
      std::println("[COMPUTING CONFIDENCE INTERVALS]");
    auto [medians, lower_ci_lognorms, upper_ci_lognorms] =
      median_and_ci_md(estimates, c_level);
    if (verbose)
      std::println("[WRITING OUTPUT]");

    std::ofstream of;
    if (!outfile.empty())
      of.open(outfile);
    std::ostream out(outfile.empty() ? std::cout.rdbuf() : of.rdbuf());
    if (!outfile.empty() && !out)
      throw std::runtime_error("failed to open outfile file: " + outfile);

    const std::uint64_t n_ests = std::size(medians) - 1;
    if (n_ests < 2)
      throw std::runtime_error("problem with number of estimates in pop_size");

    const bool converged = (medians[n_ests] - medians[n_ests - 1] < 1.0);

    std::println(out, "pop_size_estimate\t"
                      "lower_ci\t"
                      "upper_ci");
    std::println(out, "{}\t{}\t{}", medians.back(), lower_ci_lognorms.back(),
                 upper_ci_lognorms.back());
    if (!converged)
      std::println(out, "\tnot_converged");
  }
  return EXIT_SUCCESS;
}

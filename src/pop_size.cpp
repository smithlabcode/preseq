// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "pop_size.hpp"

#include "cli_common.hpp"
#include "common.hpp"
#include "file_format.hpp"
#include "load_data_for_complexity.hpp"

#include <libpreseq.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <format>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <print>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

namespace pop_size_defaults {
static constexpr auto c_level = 0.95;
// static constexpr auto max_extrap = 10'000'000'000LU;
static constexpr auto max_terms = 20;
static constexpr auto max_terms_max = 100;
static constexpr auto n_samples = 1000;
static constexpr auto n_samples_max = 10'000;
static constexpr auto step_size = 1'000'000UL;
// static constexpr auto max_step_size = 100'000'000UL;
static constexpr auto fold_extrap = 10'000.0;
static constexpr auto fold_extrap_max = 100'000.0;
}  // namespace pop_size_defaults

auto
pop_size_main(const std::span<char *> args) -> int {
  static constexpr auto cmd_name = "pop_size";
  static constexpr auto diagonal{0};
  static constexpr auto epsilon = std::numeric_limits<double>::epsilon();
  static constexpr auto min_required_counts = 4;
  static constexpr auto min_required_counts_error_message =
    R"""(max count before zero is les than min required count (4), sample not
sufficiently deep or duplicates removed)""";

  std::string outfile;
  std::string infile;

  std::uint64_t max_terms{pop_size_defaults::max_terms};
  double fold_extrap{pop_size_defaults::fold_extrap};
  double step_size{pop_size_defaults::step_size};
  std::size_t n_samples{pop_size_defaults::n_samples};
  double c_level{pop_size_defaults::c_level};
  std::uint32_t seed{std::numeric_limits<std::uint32_t>::max()};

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
  app.get_formatter()->long_option_alignment_ratio(0.28);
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
  app.add_option("-e,--extrap", fold_extrap, "maximum fold extrapolation")
    ->option_text("FLOAT")
    ->check(CLI::Range(epsilon, pop_size_defaults::fold_extrap_max));
  app.add_option("-s,--step", step_size, "extrapolation step size");
  app.add_option("-n,--samples", n_samples, "number of samples")
    ->option_text(std::format("[{}]", pop_size_defaults::n_samples))
    ->check(CLI::Range(1, pop_size_defaults::n_samples_max));
  app.add_option("-c,--cval", c_level, "level for confidence intervals");
  app.add_option("-x,--terms", max_terms, "maximum terms in estimator")
    ->option_text(std::format("[{}]", pop_size_defaults::max_terms))
    ->check(CLI::Range(1, pop_size_defaults::max_terms_max));
  app.add_option("-r,--seed", seed, "seed for random number generator");
  app.add_option("--threads", n_threads,
                 std::format("threads for parsing BAM (this machine supports: {})",
                             std::thread::hardware_concurrency()))
    ->option_text(std::format("[{}]", n_threads));
  app.add_flag("-q,--quick", single_estimate, "do not estimate confidence intervals");
  app.add_flag("-d,--defects", allow_defects, "allow defects in estimators");
  app.add_flag("-v,--verbose", verbose, "print more info");
  // clang-format on

  if (std::ssize(args) < 2) {
    std::println("{}", app.help());
    return EXIT_SUCCESS;
  }
  CLI11_PARSE(app, std::ssize(args), argv);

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

  const auto distinct_obs =
    std::reduce(std::cbegin(counts_hist), std::cend(counts_hist));

  // ensure that the max terms are acceptable
  const auto first_zero = preseq::get_first_zero(counts_hist);
  max_terms = std::min(max_terms, first_zero - 1);
  max_terms = max_terms - (max_terms % 2 == 1);
  const auto max_extrap = fold_extrap * distinct_obs;

  /// ADS: need logic for this
  // const auto step_size = as_frac(max_extrap - distinct_obs,
  // n_desired_steps);
  const auto distinct_counts =
    std::ranges::count_if(counts_hist, [](const auto x) { return x > 0.0; });

  if (verbose) {
    std::println("data characteristics");
    std::println("  total reads:     {}\n"
                 "  distinct reads:  {}\n"
                 "  reads seen once: {}\n"
                 "  distinct counts: {}\n"
                 "  max count:       {}\n",
                 n_observations,               //
                 distinct_obs,                 //
                 counts_hist[1],               //
                 distinct_counts,              //
                 std::size(counts_hist) - 1);  // max_observed_count
  }

  // check to make sure library is not overly saturated
  const double two_fold_extrap = preseq::good_toulmin_2x(counts_hist);
  if (two_fold_extrap < 0.0)
    throw std::runtime_error(
      "Saturation expected at double initial sample size."
      " Unable to extrapolate");

  // check that min required count is satisfied
  if (max_terms < min_required_counts)
    throw std::runtime_error(min_required_counts_error_message);

  if (single_estimate) {
    if (verbose)
      std::println("estimating yield curve...");
    const auto estimates = preseq::extrapolate_once(
      counts_hist, max_terms, diagonal, allow_defects, step_size, max_extrap);
    if (estimates.empty())
      throw std::runtime_error(
        "single estimate failed, run full mode for estimates");

    const auto output_data = nlohmann::json({
      {"total_observations",
       std::size(estimates) * static_cast<std::uint64_t>(step_size)},
      {"population_size", estimates.back()},
    });

    std::ofstream out(outfile);
    if (!out)
      throw std::runtime_error("failed to open output file: " + outfile);

    std::println(out, "{}", output_data.dump(4));
  }
  else {
    static constexpr auto max_iter_per_sample = 10;
    const auto max_iter = max_iter_per_sample * n_samples;
    const auto cfa = preseq::cfa_t{
      .max_terms = max_terms,
      .diagonal = diagonal,
      .allow_defects = allow_defects,
      .rng_seed = seed,
      .target_samples = n_samples,
      .max_iterations = max_iter,
      .step_size = step_size,
      .max_extrap = max_extrap,
    };
    if (verbose) {
      std::println("continued fraction approximation parameters:\n{}\n", cfa);
      std::println("estimating confidence intervals...");
    }
    auto samples = preseq::extrapolate_samples(cfa, counts_hist);
    auto [medians, low_ci, high_ci] = median_and_ci_md(samples, c_level);
    const std::uint64_t n_ests = std::size(medians) - 1;
    if (n_ests < 2)
      throw std::runtime_error("problem with number of estimates in pop_size");

    const bool converged = (medians[n_ests] - medians[n_ests - 1] < 1.0);
    const auto trunc = [](const auto x, const auto dig) {
      const auto mult = std::pow(10, dig);
      return std::round(x * mult) / mult;
    };
    const auto c_level_int = std::round(c_level * 100);
    const auto low_label = std::format("lower_{}ci", c_level_int);
    const auto high_label = std::format("upper_{}ci", c_level_int);
    const auto output_data = nlohmann::json({
      {"total_observations",
       std::size(medians) * static_cast<std::uint64_t>(step_size)},
      {"population_size", trunc(medians.back(), 2)},
      {low_label, trunc(low_ci.back(), 2)},
      {high_label, trunc(high_ci.back(), 2)},
      {"converged", converged},
    });

    std::ofstream out(outfile);
    if (!out)
      throw std::runtime_error("failed to open output file: " + outfile);

    std::println(out, "{}", output_data.dump(4));
  }
  return EXIT_SUCCESS;
}

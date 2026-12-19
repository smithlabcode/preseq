// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "lc_extrap.hpp"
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
#include <limits>
#include <numeric>
#include <print>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

constexpr auto lc_extrap_footer_msg =
  R"(This is the approach described in Daley & Smith (2013). The method applies
rational function approximation via continued fractions with the original goal
of estimating the number of distinct reads that a sequencing library would yield
upon deeper sequencing.  This method has been used for many different purposes
since then.
)";

namespace lc_extrap_defaults {
static constexpr auto c_level = 0.90;
static constexpr auto max_extrap = 100'000'000'000LU;
static constexpr auto max_terms = 20;
static constexpr auto max_terms_max = 100;
static constexpr auto n_samples = 100;
static constexpr auto n_samples_max = 10'000;
static constexpr auto n_points = 1'000LU;
static constexpr auto step_size = 1'000'000LU;
static constexpr auto max_step_size = 100'000'000LU;
static constexpr auto max_fold_extrap = 100.0;
}  // namespace lc_extrap_defaults

auto
lc_extrap_main(const std::span<char *> args) -> int {
  using std::string_literals::operator""s;
  static constexpr auto cmd_name = "lc_extrap";
  static constexpr auto epsilon = std::numeric_limits<double>::epsilon();
  static constexpr auto diagonal{0};
  static constexpr auto min_required_counts = 4;
  static constexpr auto min_required_counts_error_message =
    R"""(max count before zero is les than min required count (4), sample not
sufficiently deep or duplicates removed)""";
  static constexpr auto saturation_error_message =
    R"(Saturation expected at 2x initial sample size. Unable to extrapolate.)";

  std::string outfile;
  std::string infile;
  std::string histogram_outfile;

  std::uint64_t max_terms{lc_extrap_defaults::max_terms};
  double max_extrap{lc_extrap_defaults::max_extrap};
  double step_size{lc_extrap_defaults::step_size};
  std::size_t n_samples{lc_extrap_defaults::n_samples};
  std::uint64_t n_points{lc_extrap_defaults::n_points};
  double c_level{lc_extrap_defaults::c_level};
  std::uint32_t seed{std::numeric_limits<std::uint32_t>::max()};

  bool verbose{};
  bool single_estimate{};
  bool allow_defects{};

  std::uint32_t n_threads{1};

  CLI::App app;
  setup_app(app, lc_extrap_about_msg, cmd_name,
            std::ssize(args) > 1 ? lc_extrap_footer_msg : ""s,  //
            24, 0.20);  // NOLINT(cppcoreguidelines-avoid-magic-numbers)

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
  app.add_option("-e,--extrap", max_extrap, "max extrap in reads (default: 100x data size)")
    ->option_text("UINT")
    ->check(CLI::Range(1LU, lc_extrap_defaults::max_extrap))
    ->check(CLI::PositiveNumber)
    ->capture_default_str()
    ->transform(size_from_units);
  const auto step_size_opt =
    app.add_option("-s,--step", step_size, "extrapolation step size (in reads)")
    ->option_text("UINT")
    ->check(CLI::Range(1LU, lc_extrap_defaults::max_step_size))
    ->check(CLI::PositiveNumber)
    ->capture_default_str()
    ->transform(size_from_units);
  app.add_option("-p,--points", n_points, "number of estimation points (excludes step size)")
    ->option_text("UINT")
    ->excludes(step_size_opt);
  app.add_option("-n,--samples", n_samples, "number of samples for confidence interval")
    ->option_text(std::format("[{}]", lc_extrap_defaults::n_samples))
    ->check(CLI::Range(1, lc_extrap_defaults::n_samples_max));
  const auto c_level_opt =
  app.add_option("-c,--cval", c_level, "level for confidence intervals (0.5 to 1.0)")
    ->option_text(std::format("[{}]", lc_extrap_defaults::c_level))
    ->check(CLI::Range(0.5, 1.0 - epsilon));
  app.add_option("-x,--terms", max_terms, "maximum terms in estimator (1 to 100)")
    ->option_text(std::format("[{}]", lc_extrap_defaults::max_terms))
    ->check(CLI::Range(1, lc_extrap_defaults::max_terms_max));
  app.add_option("-r,--seed", seed, "random number seed (default: no seed)")
    ->option_text(" ");
  app.add_option("-t,--threads", n_threads,
                 std::format("threads for reading BAM (this machine supports: {})",
                             std::thread::hardware_concurrency()))
    ->option_text(std::format("[{}]", n_threads));
  app.add_option("--hist", histogram_outfile, "save coverage histogram (for debugging)")
    ->group("")  // Hidden option
    ->option_text("FILE");
  app.add_flag("-q,--quick", single_estimate, "no samples (no confidence intervals)")
    ->option_text(" ")
    ->excludes(c_level_opt);
  app.add_flag("-d,--defects", allow_defects, "allow defects in estimators");
  app.add_flag("-v,--verbose", verbose, "print more info");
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

  const auto [n_observations, counts_hist] = [&] {
    using preseq::file_format;
    switch (input_format) {
    case file_format::counts_histogram:
      return load_histogram(infile);
    case file_format::counts:
      return load_counts(infile);
    case file_format::bam:
    case file_format::sam:
      return load_counts_bam(infile, n_threads);
    case file_format::bed:
      return load_counts_bed(infile);
    default:
      throw std::runtime_error(std::format("bad format: {}", input_format));
    }
  }();
  // check to make sure library is not overly saturated
  const double two_fold_extrap = preseq::good_toulmin_2x(counts_hist);
  if (two_fold_extrap < 0.0)
    throw std::runtime_error(saturation_error_message);
  // check that min required count is satisfied
  max_terms = preseq::get_max_terms(counts_hist, max_terms);
  if (std::cmp_less(max_terms, min_required_counts))
    throw std::runtime_error(min_required_counts_error_message);

  if (max_extrap == 0)
    max_extrap =
      static_cast<double>(n_observations) * lc_extrap_defaults::max_fold_extrap;
  if (step_size_opt->empty())
    step_size = as_frac(max_extrap, n_points);

  if (verbose) {
    const double distinct_obs =
      std::reduce(std::cbegin(counts_hist), std::cend(counts_hist));
    const auto distinct_counts = std::ranges::count_if(
      counts_hist, [](const double x) { return x > 0.0; });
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
  if (!histogram_outfile.empty())
    report_histogram(histogram_outfile, counts_hist);

  static constexpr auto max_iter_per_boot = 10;
  const auto max_iter = max_iter_per_boot * n_samples;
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

  if (single_estimate) {
    if (verbose)
      std::println("estimating yield curve...");
    auto estimates = preseq::extrapolate_once(cfa, counts_hist);
    if (estimates.empty())
      throw std::runtime_error("single estimate failed; run in full mode");
    auto points = get_points(std::ssize(estimates), step_size);
    points.insert(std::cbegin(points), 0.0);
    estimates.insert(std::cbegin(estimates), 0.0);
    const auto header = std::vector({
      "TOTAL_OBSERVATIONS"s,
      "EXPECTED_DISTINCT"s,
    });
    write_complexity_curve(outfile, header, points, estimates);
  }
  else {
    if (verbose) {
      std::println("continued fraction approximation parameters:\n{}\n", cfa);
      std::println("estimating confidence intervals...");
    }
    auto [medians, low_ci, high_ci] =
      preseq::extrapolate_medians_with_ci(cfa, counts_hist);
    auto points = get_points(std::ssize(medians), step_size);
    points.insert(std::cbegin(points), 0.0);
    medians.insert(std::cbegin(medians), 0.0);
    low_ci.insert(std::cbegin(low_ci), 0.0);
    high_ci.insert(std::cbegin(high_ci), 0.0);
    const auto header = std::vector{{
      "TOTAL_OBSERVATIONS"s,
      "EXPECTED_DISTINCT"s,
      std::format("LOWER_{}CI", 100.0 * c_level),
      std::format("UPPER_{}CI", 100.0 * c_level),
    }};
    write_complexity_curve(outfile, header, points, medians, low_ci, high_ci);
  }

  return EXIT_SUCCESS;
}

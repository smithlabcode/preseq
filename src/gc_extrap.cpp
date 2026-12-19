// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "gc_extrap.hpp"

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

static constexpr auto gc_extrap_footer_msg =
  R"(This approach is described in Daley & Smith (2014). The method is the same as
for lc_extrap: using rational function approximation to a power-series
expansion for the number of "unobserved" bases in the initial sample. The
gc_extrap method is adapted to deal with individual nucleotides rather than
distinct reads.)";

static auto
mult_all(const auto x, auto &&v) {
  std::ranges::transform(v, std::begin(v), [x](const auto a) { return x * a; });
}

static auto
mult_all(const auto x, auto &&...args) {
  (mult_all(x, args), ...);
}

namespace gc_extrap_defaults {
static constexpr auto c_level = 0.90;
static constexpr auto max_extrap = 10'000'000'000'000LU;
static constexpr auto max_terms = 20;
static constexpr auto max_terms_max = 100;
static constexpr auto n_samples = 100;
static constexpr auto n_samples_max = 10'000;
static constexpr auto n_points = 1'000LU;
// static constexpr auto step_size = 1'000'000UL;
// static constexpr auto max_step_size = 100'000'000UL;
static constexpr auto max_fold_extrap = 100.0;
static constexpr auto bin_size = 10;
static constexpr auto max_length = 10'000;
static constexpr auto base_step_size_max = 10'000'000'000LU;
}  // namespace gc_extrap_defaults

auto
gc_extrap_main(const std::span<char *> args) -> int {
  using std::string_literals::operator""s;
  static constexpr auto cmd_name = "gc_extrap";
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

  std::uint64_t max_terms{gc_extrap_defaults::max_terms};
  std::uint32_t bin_size{gc_extrap_defaults::bin_size};
  std::uint32_t max_length{gc_extrap_defaults::max_length};
  std::uint64_t max_extrap{};
  std::uint32_t n_samples{gc_extrap_defaults::n_samples};
  std::uint64_t n_points{gc_extrap_defaults::n_points};
  double c_level{gc_extrap_defaults::c_level};
  double base_step_size{};
  std::uint32_t seed{std::numeric_limits<std::uint32_t>::max()};

  bool allow_defects{};
  bool use_strand{};
  bool single_estimate{};
  bool verbose{};

  std::uint32_t n_threads{1};

  CLI::App app;
  setup_app(app, gc_extrap_about_msg, cmd_name,
            std::ssize(args) > 1 ? gc_extrap_footer_msg : ""s,  //
            24, 0.28);  // NOLINT(cppcoreguidelines-avoid-magic-numbers)

  // clang-format off
  app.set_help_flag("-h,--help", "print a detailed help message and exit");
  app.add_option("INPUT", infile, "input file (BED/BAM/SAM)")
    ->required()
    ->option_text(" ")
    ->check(CLI::ExistingFile)
    ->check(CLI::ReadPermissions);
  app.add_option("-o,--output", outfile, "output filename (directory must exist)")
    ->option_text("FILE")
    ->required();
  const auto max_length_opt =
    app.add_option("-l,--max-len", max_length, "max read length (longer are truncated)")
    ->option_text("UINT");
  app.add_option("--max_width", max_length, "for backwards compatibility")
    ->excludes(max_length_opt)
    ->group("");
  const auto bin_size_opt =
    app.add_option("-b,--bin-size", bin_size, "genomic bin size in bp (splits reads)")
    ->option_text(std::format("[{}]", gc_extrap_defaults::bin_size))
    ->capture_default_str()
    ->transform(size_from_units);
  app.add_option("--bin_size", bin_size, "for backwards compatibility")
    ->excludes(bin_size_opt)
    ->group("");
  app.add_option("-e,--extrap", max_extrap, "max extrap in bp (default: 100x data size)")
    ->option_text("UINT")
    ->check(CLI::Range(1LU, gc_extrap_defaults::max_extrap))
    ->check(CLI::PositiveNumber)
    ->capture_default_str()
    ->transform(size_from_units);
  const auto step_size_opt =
    app.add_option("-s,--step", base_step_size, "extrap step size in bp (G/M/K units ok)")
    ->option_text("UINT")
    ->check(CLI::Range(1LU, gc_extrap_defaults::base_step_size_max))
    ->check(CLI::PositiveNumber)
    ->capture_default_str()
    ->transform(size_from_units);
  app.add_option("-p,--points", n_points, "number of estimation points (excludes step size)")
    ->option_text("UINT")
    ->excludes(step_size_opt);
  app.add_option("-n,--samples", n_samples, "number of samples for confidence interval")
    ->option_text(std::format("[{}]", gc_extrap_defaults::n_samples))
    ->check(CLI::Range(1, gc_extrap_defaults::n_samples_max));
  const auto c_level_opt =
  app.add_option("-c,--cval", c_level, "level for confidence intervals (0.5 to 1.0)")
    ->option_text(std::format("[{}]", gc_extrap_defaults::c_level))
    ->check(CLI::Range(0.5, 1.0 - epsilon));
  app.add_option("-x,--terms", max_terms, "maximum terms in estimator (1 to 100)")
    ->option_text(std::format("[{}]", gc_extrap_defaults::max_terms))
    ->check(CLI::Range(1, gc_extrap_defaults::max_terms_max));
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
  app.add_flag("--strand", use_strand, "use strand info if available (note: can 2x estimates)")
    ->group("")  // Hidden option
    ->option_text(" ");
  app.add_flag("-d,--defects", allow_defects, "allow defects in estimators");
  app.add_flag("-v,--verbose", verbose, "print more info");
  // clang-format on

  if (std::ssize(args) < 2) {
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

  const auto [n_reads, total_bases, coverage_hist] =
    is_mapped_reads(input_format)
      ? load_coverage_counts_bam(infile, n_threads, seed, bin_size, max_length,
                                 use_strand)
      : load_coverage_counts(infile, seed, bin_size, max_length, use_strand);

  // check to make sure library is not overly saturated
  const double two_fold_extrap = preseq::good_toulmin_2x(coverage_hist);
  if (two_fold_extrap < 0.0)
    throw std::runtime_error(saturation_error_message);
  // check that min required count is satisfied
  max_terms = preseq::get_max_terms(coverage_hist, max_terms);
  if (std::cmp_less(max_terms, min_required_counts))
    throw std::runtime_error(min_required_counts_error_message);

  const auto total_bins = get_counts_from_hist(coverage_hist);
  if (max_extrap == 0)
    max_extrap =
      static_cast<std::uint64_t>(total_bins) *
      static_cast<std::uint64_t>(gc_extrap_defaults::max_fold_extrap);
  if (step_size_opt->empty())
    base_step_size = as_frac(max_extrap, n_points);

  const auto distinct_bins =
    std::reduce(std::cbegin(coverage_hist), std::cend(coverage_hist));
  if (verbose) {
    std::println("data characteristics");
    std::println("  total reads:          {}\n"
                 "  total bases:          {}\n"
                 "  bases covered (apx.): {}\n",
                 n_reads, total_bases, distinct_bins * bin_size);
  }
  if (!histogram_outfile.empty())
    report_histogram(histogram_outfile, coverage_hist);

  const auto bin_step_size = as_frac(base_step_size, bin_size);
  if (verbose) {
    const auto avg_bins_per_read = as_frac(total_bins, n_reads);
    const auto max_observed_count = std::size(coverage_hist) - 1;
    std::println("estimation parameters");
    // clang-format off
    std::println("  bin size:            {}\n"
                 "  bin step size:       {:.1f}\n"
                 "  base step size:      {}\n"
                 "  total bins:          {}\n"
                 "  bins per read:       {:.3f}\n"
                 "  distinct bins:       {}\n"
                 "  max bin coverage:    {}\n"
                 "  bins covered 1 time: {}\n",
                 bin_size,
                 bin_step_size,
                 base_step_size,
                 total_bins,
                 avg_bins_per_read,
                 distinct_bins,
                 max_observed_count,
                 coverage_hist[1]
    );
    // clang-format on
  }

  static constexpr auto max_iter_per_boot = 100;
  const auto max_iter = max_iter_per_boot * n_samples;
  const auto cfa = preseq::cfa_t{
    .max_terms = max_terms,
    .diagonal = diagonal,
    .allow_defects = allow_defects,
    .rng_seed = seed,
    .target_samples = n_samples,
    .max_iterations = max_iter,
    .step_size = bin_step_size,
    .max_extrap = as_frac(max_extrap, bin_size),
  };

  if (single_estimate) {
    if (verbose)
      std::println("estimating coverage yield curve...");
    const auto coverage_estimates =
      preseq::extrapolate_once(cfa, coverage_hist);
    if (coverage_estimates.empty()) {
      std::println("Single estimate failed. Run in full mode for estimates");
      return EXIT_FAILURE;
    }
    const auto points =
      get_points(std::ssize(coverage_estimates), base_step_size);
    const auto header = std::vector({
      "TOTAL_BASES"s,
      "EXPECTED_DISTINCT"s,
    });
    write_complexity_curve(outfile, header, points, coverage_estimates);
  }
  else {  // not single estimate
    if (verbose)
      std::println("continued fraction approximation parameters:\n{}\n"
                   "estimating confidence intervals...",
                   cfa);
    auto [medians, low_ci, high_ci] =
      preseq::extrapolate_medians_with_ci(cfa, coverage_hist);
    mult_all(bin_size, medians, low_ci, high_ci);
    auto points = get_points(std::ssize(medians), base_step_size);
    points.insert(std::cbegin(points), 0.0);
    medians.insert(std::cbegin(medians), 0.0);
    low_ci.insert(std::cbegin(low_ci), 0.0);
    high_ci.insert(std::cbegin(high_ci), 0.0);
    const auto header = std::vector{{
      "TOTAL_BASES"s,
      "EXPECTED_COVERED_BASES"s,
      std::format("LOWER_{}CI", 100.0 * c_level),
      std::format("UPPER_{}CI", 100.0 * c_level),
    }};
    write_complexity_curve(outfile, header, points, medians, low_ci, high_ci);
  }
  return EXIT_SUCCESS;
}

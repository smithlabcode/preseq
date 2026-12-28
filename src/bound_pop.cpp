// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

constexpr auto bound_pop_footer_msg =
  R"(Estimate the size of the underlying population based on counts of observed
species in an initial sample. This approach is described in the PhD Dissertation
of Tim Daley.
)";

#include "bound_pop.hpp"
#include "cli_common.hpp"
#include "file_format.hpp"
#include "load_data_for_complexity.hpp"
#include "moment_sequence.hpp"

#include <libpreseq.hpp>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <format>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <numeric>
#include <print>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

[[nodiscard]] static auto
median_from_sorted(const std::span<const double> data) -> double {
  static constexpr auto two = 2.0;
  assert(std::ranges::is_sorted(data));
  const std::uint64_t n = std::size(data);
  if (n == 0 || data.empty())
    return 0.0;
  const auto lhs = (n - 1) / 2;
  const auto rhs = n / 2;
  return lhs == rhs ? data[lhs] : (data[lhs] + data[rhs]) / two;
}

[[nodiscard]] static auto
quantile_from_sorted(const std::span<const double> data, const double f)
  -> double {
  assert(std::ranges::is_sorted(data));
  const std::uint64_t n = std::size(data);
  const auto index = f * static_cast<double>(n - 1);
  const std::uint64_t lhs = std::floor(index);
  const auto delta = index - static_cast<double>(lhs);
  if (n == 0 || data.empty())
    return 0.0;
  return static_cast<std::uint64_t>(lhs + 1) == n
           ? data[lhs]
           : (1 - delta) * data[lhs] + delta * data[lhs + 1];
}

namespace bound_pop_defaults {
static constexpr auto n_points_max = 20;
static constexpr auto n_samples = 1000;
static constexpr auto c_level = 0.95;
static constexpr auto max_iter = 100;
}  // namespace bound_pop_defaults

// bounding n_0
auto
bound_pop_main(const std::span<char *> args) -> int {
  static constexpr auto cmd_name = "bound_pop";
  const auto normalize =
    [](auto &x) {  // cppcheck-suppress[constParameterReference]
      const auto d = std::reduce(std::cbegin(x), std::cend(x));
      std::ranges::transform(x, std::begin(x),
                             [&](const auto y) { return y / d; });
    };

  bool verbose{};
  bool quick_mode{};
  bool report_samples{};

  std::string infile;
  std::string outfile;

  double c_level{bound_pop_defaults::c_level};
  std::uint32_t n_points_max{bound_pop_defaults::n_points_max};
  std::uint32_t n_samples{bound_pop_defaults::n_samples};
  std::uint32_t max_iter{bound_pop_defaults::max_iter};
  std::uint32_t rng_seed{std::numeric_limits<std::uint32_t>::max()};
  std::uint32_t n_threads{1};

  CLI::App app;
  setup_app(app, bound_pop_about_msg, cmd_name,
            std::ssize(args) > 1 ? bound_pop_footer_msg : ""s,  //
            25, 0.20);  // NOLINT(cppcoreguidelines-avoid-magic-numbers)

  // clang-format off
  app.add_option("INPUT", infile, "input file (hist/BED/BAM/SAM/values)")
    ->required()
    ->option_text(" ")
    ->check(CLI::ExistingFile)
    ->check(CLI::ReadPermissions);
  app.add_option("-o,--output", outfile, "output file")
    ->option_text("FILE");
  app.add_option("-m,--max-points", n_points_max,
                 "max points in estimates by quadrature")
    ->option_text(std::format("[{}]", n_points_max))
    ->check(CLI::PositiveNumber);
  const auto n_samples_opt =
    app.add_option("-n,--samples", n_samples, "number of samples to use")
    ->option_text(std::format("[{}]", n_samples));
  const auto c_level_opt =
    app.add_option("-c,--cval", c_level, "level for confidence intervals")
    ->option_text(std::format("[{}]", c_level));
  app.add_option("-r,--seed", rng_seed, "seed for random number generator");
  app.add_option("-t,--threads", n_threads,
                 std::format("threads for reading BAM (this machine supports: {})",
                             std::thread::hardware_concurrency()))
    ->option_text(std::format("[{}]", n_threads));
  const auto quick_mode_opt =
    app.add_flag("-q,--quick", quick_mode, "no samples when making estimates (excludes -n and -c)")
    ->excludes(n_samples_opt)
    ->excludes(c_level_opt)
    ->option_text(" ");
  app.add_flag("-k,--keep-samples", report_samples, "keep samples in output (excludes -q)")
    ->option_text(" ")
    ->excludes(quick_mode_opt);
  app.add_flag("-v,--verbose", verbose, "print moments and boostraps with output");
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

  const double distinct_obs =
    std::reduce(std::cbegin(counts_hist), std::cend(counts_hist));

  std::vector<nlohmann::json> samples;
  std::vector<preseq::moment_sequence_t> moment_sequences;
  nlohmann::json output;

  auto [n_points, observed_moments] =
    preseq::get_posdef_moment_sequence(counts_hist, n_points_max);

  if (quick_mode) {
    preseq::moment_sequence_t obs_mom_seq(observed_moments);
    auto [points, weights] =
      obs_mom_seq.lower_quadrature_rules(n_points, max_iter);
    normalize(weights);
    const auto n_1 = counts_hist[1];
    const auto term = [n_1](const auto w, const auto p) { return n_1 * w / p; };
    auto estimated_unobserved =
      std::inner_product(std::cbegin(weights), std::cend(weights),
                         std::cbegin(points), 0.0, std::plus<>(), term);
    estimated_unobserved = std::max(estimated_unobserved, 0.0) + distinct_obs;
    if (estimated_unobserved == distinct_obs)
      n_points = 0;

    output = {
      {"quadrature_estimated_unobserved", estimated_unobserved},
      {"n_points", n_points},
    };
  }
  else {
    // do samples
    auto resampler = libpreseq::hist_resampler(counts_hist, rng_seed);
    std::vector<double> quad_estimates;
    for (auto i = 0U; i < n_samples; ++i) {
      const auto sampled_hist = resampler.resample();
      const auto sampled_distinct =
        std::reduce(std::cbegin(sampled_hist), std::cend(sampled_hist));
      auto [n_points, moments] =
        preseq::get_posdef_moment_sequence(sampled_hist, n_points_max);
      preseq::moment_sequence_t obs_mom_seq(moments);
      auto [points, weights] =
        obs_mom_seq.lower_quadrature_rules(n_points, max_iter);
      normalize(weights);
      const auto n_1 = counts_hist[1];
      const auto prod_term = [n_1](const auto w, const auto p) {
        return n_1 * w / p;
      };
      auto estimated_unobserved =
        std::inner_product(std::cbegin(weights), std::cend(weights),
                           std::cbegin(points), 0.0, std::plus{}, prod_term);
      estimated_unobserved =
        std::max(estimated_unobserved, 0.0) + sampled_distinct;
      if (report_samples) {
        samples.push_back(nlohmann::json({
          {"moments", moments},
          {"points", points},
          {"weights", weights},
          {"estimated_unobserved", estimated_unobserved},
        }));
        moment_sequences.emplace_back(obs_mom_seq);
      }
      quad_estimates.push_back(estimated_unobserved);
    }

    std::ranges::sort(quad_estimates);
    const auto alpha = 1.0 - c_level;

    output = {
      {"median_estimated_unobserved", median_from_sorted(quad_estimates)},
      {"lower_ci", quantile_from_sorted(quad_estimates, alpha / 2)},
      {"upper_ci", quantile_from_sorted(quad_estimates, 1.0 - alpha / 2)},
    };
  }

  if (verbose)  // ADS: verbose output happens before 'output' grows too big
    std::println("{}", output.dump(4));

  std::ofstream out(outfile);
  if (!out)
    throw std::runtime_error("failed to open output file: " + outfile);
  output["total_observations"] = n_observations;
  output["distinct_observations"] = distinct_obs;
  output["max_count"] = std::size(counts_hist) - 1;
  output["observed_moments"] = observed_moments;
  if (report_samples) {
    output["moment_sequences"] =
      nlohmann::json::parse(to_string(moment_sequences));
    output["samples"] = samples;
  }
  std::println(out, "{}", output.dump(4));

  return EXIT_SUCCESS;
}

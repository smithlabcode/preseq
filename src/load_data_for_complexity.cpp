// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "load_data_for_complexity.hpp"

#include "Interval6.hpp"

#include "bam_record_utils.hpp"
#include "bamxx/bamxx.hpp"
#include <htslib/sam.h>

#include <algorithm>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>  // IWYU pragma: keep
#include <iterator>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>  // IWYU pragma: keep
#include <utility>
#include <vector>

namespace {
// clang-format off
struct genomic_interval {
  std::int32_t tid{-1};  // indicates uninitialized or unmapped
  hts_pos_t start{};
  hts_pos_t stop{};
  auto operator<=>(const genomic_interval &) const = default;
  [[nodiscard]] auto size() const -> std::size_t { return stop - start; }
};

struct aln_pos_t {
  std::int32_t tid{-1};
  hts_pos_t pos{};
  auto operator<=>(const aln_pos_t &) const = default;
};
// clang-format on

[[nodiscard]] static auto
make_aln_pos_t(const auto &aln) -> aln_pos_t {
  return aln_pos_t{get_tid(aln), get_pos(aln)};
}

}  // namespace

template <typename T>
[[nodiscard]] static inline auto
width(const T &x) -> std::uint32_t {
  return x.stop - x.start;
}

static auto
update_counts_hist(const auto &curr,
                   const auto &prev,
                   std::vector<double> &counts_hist,
                   std::size_t &current_count) {
  if (curr.chrom != prev.chrom || curr.start != prev.start) {
    if (std::size(counts_hist) < current_count + 1)
      counts_hist.resize(current_count + 1, 0.0);
    ++counts_hist[current_count];
    current_count = 1;
  }
  else  // next read is same, update current_count
    ++current_count;
}

using read_pq = std::
  priority_queue<Interval6, std::vector<Interval6>, std::greater<Interval6>>;

static auto
is_ready_to_pop(const read_pq &pq,
                const Interval6 &interval,
                const std::size_t max_width) -> bool {
  return pq.top().chrom != interval.chrom ||
         pq.top().stop + max_width < interval.start;
}

[[nodiscard]] static constexpr auto
precedes_by_start(const auto &a, const auto &b) -> bool {
  return (a.chrom < b.chrom || (a.chrom == b.chrom && a.start < b.start));
}

[[nodiscard]] static constexpr auto
wrong_order(const auto &a, const auto &b) -> bool {
  return !precedes_by_start(a, b);
}

static void
empty_pq(Interval6 &prev,
         std::size_t &current_count,
         std::vector<double> &counts_hist,
         read_pq &read_pq,
         const std::string &input_file_name) {
  const auto curr = read_pq.top();  // ADS: consider move
  if (wrong_order(prev, curr))
    throw std::runtime_error("reads unsorted in: " + input_file_name);
  read_pq.pop();
  update_counts_hist(curr, prev, counts_hist, current_count);
  prev = curr;
}

[[nodiscard]] auto
load_counts_bed(const std::string &input_file_name)
  -> std::tuple<std::size_t, std::vector<double>> {
  std::vector<double> counts_hist(2, 0.0);
  std::ifstream in(input_file_name);
  if (!in)
    throw std::runtime_error("problem opening file: " + input_file_name);
  std::size_t n_reads{};
  std::size_t current_count{};
  Interval6 prev;
  std::string line;
  while (std::getline(in, line)) {
    ++n_reads;
    const auto curr = Interval6(line);
    if (precedes_by_start(curr, prev))
      throw std::runtime_error("reads unsorted in: " + input_file_name);
    update_counts_hist(curr, prev, counts_hist, current_count);
    prev = curr;
  }
  // to account for the last read compared to the one before it.
  if (std::size(counts_hist) < current_count + 1)
    counts_hist.resize(current_count + 1, 0.0);
  ++counts_hist[current_count];
  return std::make_tuple(n_reads, std::move(counts_hist));
}

[[nodiscard]] auto
load_counts(const std::string &infile)
  -> std::tuple<std::size_t, std::vector<double>> {
  std::ifstream in(infile);
  if (!in)
    throw std::runtime_error("failed to open file: " + infile);
  const std::vector<double> vals((std::istream_iterator<double>(in)),
                                 std::istream_iterator<double>());
  if (vals.empty())
    return std::make_tuple(0, std::vector<double>{});
  const auto max_val = std::ranges::max(vals);
  auto counts_hist = std::vector(max_val + 1, 0.0);
  std::ranges::for_each(vals, [&](const auto v) { ++counts_hist[v]; });
  const auto n_reads = std::accumulate(std::cbegin(vals), std::cend(vals), 0LU);
  return std::make_tuple(n_reads, std::move(counts_hist));
}

[[nodiscard]] auto
load_histogram(const std::string &filename)
  -> std::tuple<std::size_t, std::vector<double>> {
  std::ifstream in(filename);
  if (!in)
    throw std::runtime_error("could not open histogram: " + filename);
  std::vector<double> counts_hist;
  std::size_t n_reads = 0;
  std::size_t line_count = 0LU;
  std::size_t prev_read_count = 0LU;
  std::string buffer;
  while (std::getline(in, buffer)) {
    ++line_count;
    std::size_t read_count = 0LU;
    double frequency = 0.0;
    std::istringstream is(buffer);
    // error reading input
    if (!(is >> read_count >> frequency))
      throw std::runtime_error("bad histogram line format:\n" + buffer + "\n" +
                               "(line " + std::to_string(line_count) + ")");
    // histogram is out of order?
    if (read_count < prev_read_count)
      throw std::runtime_error("bad line order in file " + filename + "\n" +
                               "(line " + std::to_string(line_count) + ")");
    counts_hist.resize(read_count + 1, 0.0);
    counts_hist[read_count] = frequency;
    if (std::cmp_equal(read_count, 0))
      throw std::runtime_error("counts histograms may not "
                               "include an entry for zero");
    prev_read_count = read_count;
    n_reads += static_cast<std::size_t>(read_count * frequency);
  }
  return std::make_tuple(n_reads, std::move(counts_hist));
}

// Loading coverage counts

// probabilistically split intervals into mutiple intervals of width
// equal to bin_size
[[nodiscard]] static auto
split_genomic_interval(Interval6 interval,
                       std::mt19937 &generator,
                       const std::uint32_t bin_size) -> std::vector<Interval6> {
  const auto frac = static_cast<double>(interval.start % bin_size) / bin_size;
  const auto w = width(interval);

  // ADS: this seems like a bunch of duplicated code just for a single
  // function difference
  std::uniform_real_distribution<double> dist(0.0, 1.0);
  const auto start_diff = dist(generator) > frac ? 0 : bin_size - 1;
  interval.start = ((interval.start + start_diff) / bin_size) * bin_size;
  interval.stop = interval.start + w;

  std::vector<Interval6> parts;
  for (auto i = 0u; i < std::size(interval); i += bin_size) {
    const std::uint32_t curr_start = interval.start + i;
    const double curr_end = std::min(interval.stop, curr_start + bin_size);
    if (dist(generator) <= (curr_end - curr_start) / bin_size)
      parts.emplace_back(interval.chrom, curr_start, curr_start + bin_size,
                         interval.name, interval.score, interval.strand);
  }
  return parts;
}

[[nodiscard]] auto
load_coverage_counts(const std::string &infile,
                     const std::uint32_t seed,
                     const std::size_t bin_size,
                     const std::size_t max_width)
  -> std::tuple<std::size_t, std::size_t, std::vector<double>> {
  std::mt19937 generator(seed);

  std::ifstream in(infile);
  if (!in)
    throw std::runtime_error("problem opening file: " + infile);

  read_pq pq;  // prioirty queue to reorder the split reads
  Interval6 prev;
  std::size_t n_reads{};
  std::size_t current_count{1};
  std::size_t total_bases{};
  std::vector<double> coverage_hist;

  std::string line;
  while (std::getline(in, line)) {
    Interval6 interval(line);
    total_bases += std::size(interval);
    auto splits =
      split_genomic_interval(std::move(interval), generator, bin_size);
    const auto n_splits = std::size(splits);
    const auto last_split = splits.back();
    // add split intervals to the priority queue
    for (auto &&i : splits)
      pq.push(std::move(i));

    if (n_splits > 0)
      while (!pq.empty() && is_ready_to_pop(pq, last_split, max_width))
        empty_pq(prev, current_count, coverage_hist, pq, infile);
    ++n_reads;
  }

  while (!pq.empty())
    empty_pq(prev, current_count, coverage_hist, pq, infile);

  return std::make_tuple(n_reads, total_bases, std::move(coverage_hist));
}

[[nodiscard]] inline constexpr auto
as_frac(const auto a, const auto b) {
  return static_cast<double>(a) / static_cast<double>(b);
}

struct position_rounder {
  std::mt19937 gen;
  std::uniform_real_distribution<double> d{0.0, 1.0};
  std::uint64_t bin_size{};
  explicit position_rounder(const std::uint64_t bin_size,
                            const std::uint32_t seed = 0) :
    gen(seed > 0 ? seed : (std::random_device())()),  //
    bin_size{bin_size}                                //
  {}
  [[nodiscard]] auto
  operator()(const auto position) -> double {
    const auto frac = d(gen);
    const auto pos_bin = as_frac(position, bin_size);
    const auto left = std::floor(pos_bin);
    const auto right = std::ceil(pos_bin);
    return (frac < (pos_bin - left) ? left : right) * bin_size;
  }
};

// [[nodiscard]] static inline auto
// round_position(const std::uint32_t position,
//                const std::uint32_t bin_size,
//                const double frac) -> double {
//   // probabilisticly round read ends so they are at bin boundaries
//   const auto pos_bin = as_frac(position, bin_size);
//   const auto left = std::floor(pos_bin);
//   const auto right = std::ceil(pos_bin);
//   return (frac < (pos_bin - left) ? left : right) * bin_size;
// }

// split a mapped read into multiple genomic intervals based on the number of
// base pairs in each
static auto
split_genomic_interval(const genomic_interval &gi,
                       position_rounder &rounder,
                       const std::uint64_t bin_size) -> std::vector<aln_pos_t> {
  // could shorten or lengthen; postcond: ends are at bin boundaries
  const hts_pos_t r_start = rounder(gi.start);
  const hts_pos_t r_stop = rounder(gi.stop);
  std::vector<aln_pos_t> parts;  // gather all the parts at bin offsets
  for (auto pos = r_start; pos < r_stop; pos += bin_size)
    parts.emplace_back(gi.tid, pos);
  return parts;
}

static inline auto
not_mapped(const bamxx::bam_rec &aln) -> bool {
  return get_tid(aln) == -1;
}

template <typename T>
static inline void
update_counts_hist_bam(const T &curr,
                       const T &prev,
                       std::vector<double> &counts_hist,
                       std::size_t &current_count) {
  if (prev != curr) {
    // next read is new, update counts_hist to include current_count
    if (std::size(counts_hist) < current_count + 1) {
      // histogram is too small, resize
      counts_hist.resize(current_count + 1, 0.0);
    }
    ++counts_hist[current_count];
    current_count = 1;
  }
  else  // next read is same, update current_count
    ++current_count;
}

[[nodiscard]] auto
load_counts_bam(const std::uint32_t n_threads, const std::string &infile)
  -> std::tuple<std::size_t, std::vector<double>> {
  bamxx::bam_tpool tp(n_threads);
  bamxx::bam_in hts(infile);  // assume already checked
  bamxx::bam_header hdr(hts);
  if (!hdr)
    throw std::runtime_error("failed to read header");

  if (n_threads > 1)
    tp.set_io(hts);

  // to check that reads are sorted properly
  std::vector<bool> chroms_seen(get_n_targets(hdr), false);

  // start with count of 1 for first read seen
  std::size_t n_reads{};
  std::size_t current_count{1};

  std::vector<double> counts_hist;

  bamxx::bam_rec aln;
  aln_pos_t prev{};  // start with prev_aln being first read

  while (hts.read(hdr, aln)) {
    if (not_mapped(aln))
      continue;  // skip unmapped reads
    ++n_reads;
    const auto curr = make_aln_pos_t(aln);
    if (curr < prev)
      throw std::runtime_error("reads unsorted in: " + infile);
    if (curr.tid != prev.tid) {  // check that reads are sorted
      if (chroms_seen[curr.tid])
        throw std::runtime_error("input not sorted");
      chroms_seen[curr.tid] = true;
    }
    // ADS: check that mapped read is not secondary?
    update_counts_hist_bam(curr, prev, counts_hist, current_count);
    prev = curr;
  }
  // update_counts_hist_bam(curr, prev, counts_hist, current_count);

  // account for the last read
  if (std::size(counts_hist) < current_count + 1)
    counts_hist.resize(current_count + 1, 0.0);
  ++counts_hist[current_count];

  return std::make_tuple(n_reads, std::move(counts_hist));
}

static void
update_coverage_hist(const auto &curr,
                     const auto &prev,
                     std::vector<double> &counts_hist,
                     std::size_t &current_count) {
  if (curr != prev) {
    if (std::size(counts_hist) < current_count + 1)  // histogram too small
      counts_hist.resize(current_count + 1, 0.0);
    ++counts_hist[current_count];
    current_count = 1;
  }
  else  // next read is same, update current_count
    ++current_count;
}

auto
load_coverage_counts_bam(const std::uint32_t n_threads,
                         const std::string &infile,
                         const std::uint32_t seed,
                         const std::size_t bin_size,
                         const std::size_t max_width)
  -> std::tuple<std::size_t, std::size_t, std::vector<double>> {
  std::mt19937 generator(seed);

  bamxx::bam_tpool tp(n_threads);
  bamxx::bam_in hts(infile);
  bamxx::bam_header hdr(hts);
  if (!hdr)
    throw std::runtime_error("failed to read header");

  if (n_threads > 1)
    tp.set_io(hts);

  // to check reads are sorted properly
  std::vector<bool> chroms_seen(get_n_targets(hdr), false);

  // start with count of 1 for first read seen
  std::size_t current_count = 1;

  // initialize prioirty queue to reorder the split reads
  std::priority_queue<aln_pos_t, std::vector<aln_pos_t>, std::greater<>> pq;
  bamxx::bam_rec aln;
  aln_pos_t prev_part;
  genomic_interval prev;

  // max_dist indicates when we think we can assume the read parts will be
  // sorted and can be processed; not the same as the full reads being sorted
  const hts_pos_t max_dist = bin_size + max_width;

  std::size_t n_reads{};
  std::size_t total_bases{};
  std::vector<double> coverage_hist;

  auto rounder = position_rounder(bin_size);

  while (hts.read(hdr, aln)) {
    if (not_mapped(aln))
      continue;  // check that read is mapped

    const hts_pos_t len = rlen_from_cigar(aln);
    total_bases += len;
    const genomic_interval curr{
      .tid = get_tid(aln),
      .start = get_pos(aln),
      .stop = (get_pos(aln) + len),
    };

    if (curr.tid != prev.tid) {
      if (chroms_seen[curr.tid])
        throw std::runtime_error("input not sorted");
      chroms_seen[curr.tid] = true;
    }

    if (width(curr) > max_width)
      throw std::runtime_error("read " + std::string(bam_get_qname(aln)) +
                               " covers " + std::to_string(width(curr)) +
                               "bp; increase max width or reconsider data");

    const auto parts = split_genomic_interval(curr, rounder, bin_size);

    // add split intervals to the priority queue
    const auto last = parts.back();  // keep a copy for test below
    for (const auto &i : parts)
      pq.push(i);

    const auto can_pop = [&pq, &last, max_dist]() {
      return pq.top().tid != last.tid || pq.top().pos + max_dist < last.pos;
    };

    // remove genomic interval parts from the priority queue
    while (!pq.empty() && can_pop()) {
      const aln_pos_t curr_part = pq.top();
      pq.pop();
      // update counts hist
      update_coverage_hist(curr_part, prev_part, coverage_hist, current_count);
      prev_part = curr_part;
    }
    prev = curr;
    ++n_reads;
  }

  // take care of remaining parts in priority queue
  while (!pq.empty()) {
    const aln_pos_t curr_part = pq.top();
    pq.pop();
    // update counts hist
    update_coverage_hist(curr_part, prev_part, coverage_hist, current_count);
    prev_part = curr_part;
  }
  return std::make_tuple(n_reads, total_bases, std::move(coverage_hist));
}

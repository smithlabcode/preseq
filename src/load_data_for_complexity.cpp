// SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

#include "load_data_for_complexity.hpp"

#include "common.hpp"

#include <htslib/sam.h>
#include <htslib/thread_pool.h>

#include <algorithm>
#include <cassert>
#include <cerrno>
#include <charconv>
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <format>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
// clang-format off
struct genomic_interval {
  int tid{-1};  // indicates uninitialized or unmapped
  hts_pos_t start{};
  hts_pos_t stop{};
  int strand{'+'};
  auto operator<=>(const genomic_interval &) const = default;
  [[nodiscard]] auto size() const -> std::uint64_t { return stop - start; }
  auto
  initialize(const std::string &line,
             std::string &prev_chrom,
             int &prev_tid,
             std::unordered_map<std::string, int> &lookup) -> bool;
};
// clang-format on

[[nodiscard]] auto
to_string(const genomic_interval &g) -> std::string {
  return std::format("{}\t{}\t{}\t{}", g.tid, g.start, g.stop, g.strand);
}

[[nodiscard]] static auto
make_genomic_interval(const auto &aln) -> genomic_interval {
  const auto tid = aln->core.tid;
  const auto pos = aln->core.pos;
  const auto rlen = bam_cigar2rlen(aln->core.n_cigar, bam_get_cigar(aln));
  return genomic_interval{tid, pos, pos + rlen, bam_is_rev(aln) ? '-' : '+'};
}

auto
genomic_interval::initialize(const std::string &line,
                             std::string &prev_chrom,
                             int &prev_tid,
                             std::unordered_map<std::string, int> &lookup)
  -> bool {
  constexpr auto is_sep = [](const char x) { return x == ' ' || x == '\t'; };
  constexpr auto not_sep = [](const char x) { return x != ' ' && x != '\t'; };
  const auto c = std::string_view{line};
  const auto c_end = std::cend(c);
  bool is_valid = true;

  // ADS: the pointer-arithmetic warnings are a bug in clang-tidy which assumes
  // iterators into a std::string_view are raw pointers

  // NOLINTBEGIN(cppcoreguidelines-pro-bounds-pointer-arithmetic)

  // chrom
  auto field_s = std::cbegin(c);
  auto field_e = std::find_if(field_s, c_end, is_sep);
  is_valid = field_e != c_end;

  const auto d = std::distance(field_s, field_e);
  const auto chrom = std::string(field_s, field_s + d);
  if (chrom != prev_chrom) {
    const auto l = lookup.find(chrom);
    if (l != std::cend(lookup))
      throw std::runtime_error("genomic intervals not sorted");
    const auto curr_tid = static_cast<std::int32_t>(std::ssize(lookup));
    lookup[chrom] = curr_tid;
    tid = curr_tid;
    prev_chrom = chrom;
    prev_tid = tid;
  }
  else
    tid = prev_tid;

  // start
  field_s = std::find_if(field_e, c_end, not_sep);
  field_e = std::find_if(field_s, c_end, is_sep);
  is_valid = is_valid && (field_e != c_end);
  {
    const auto [ptr, ec] = std::from_chars(field_s, field_e, start);
    is_valid = is_valid && (ec == std::errc{});
  }

  // stop
  field_s = std::find_if(field_e, c_end, not_sep);
  field_e = std::find_if(field_s, c_end, is_sep);
  {
    const auto [ptr, ec] = std::from_chars(field_s, field_e, stop);
    is_valid = is_valid && (ec == std::errc{});
  }

  // Ok to return after this point if there are no more fields
  if (field_e == c_end)
    return is_valid;

  // name (ignored)
  field_s = std::find_if(field_e, c_end, not_sep);
  field_e = std::find_if(field_s, c_end, is_sep);
  if (field_s == c_end || field_e == c_end)
    return is_valid;

  // score (ignored)
  field_s = std::find_if(field_e, c_end, not_sep);
  field_e = std::find_if(field_s, c_end, is_sep);
  if (field_s == c_end || field_e == c_end)
    return is_valid;

  // strand (no 'field_e' because just one char needed)
  field_s = std::find_if(field_e, c_end, not_sep);
  if (field_s == c_end)
    return is_valid;
  strand = static_cast<int>(static_cast<unsigned char>(*field_s));
  is_valid = is_valid && (strand == '-' || strand == '+');

  // NOLINTEND(cppcoreguidelines-pro-bounds-pointer-arithmetic)

  return is_valid;
}

}  // namespace

namespace {
using bam1_t_u = std::unique_ptr<bam1_t, decltype(&bam_destroy1)>;
using sam_hdr_t_u = std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)>;
using hts_tpool_u = std::unique_ptr<hts_tpool, decltype(&hts_tpool_destroy)>;
using samFile_u = std::unique_ptr<samFile, decltype(&hts_close)>;
}  // namespace

[[nodiscard]] static inline constexpr auto
width(const auto &x) {
  return x.stop - x.start;
}

static auto
update_counts_hist(const auto &curr,
                   const auto &prev,
                   std::vector<double> &counts_hist,
                   std::uint64_t &current_count) {
  if (curr == prev) {
    ++current_count;
    return;
  }
  if (std::size(counts_hist) < current_count + 1)
    counts_hist.resize(current_count + 1, 0.0);
  ++counts_hist[current_count];
  current_count = 1;
}

[[nodiscard]] static constexpr auto
precedes_by_start(const auto &a, const auto &b) -> bool {
  return (a.tid < b.tid || (a.tid == b.tid && a.start < b.start));
}

using genomic_interval_pq = std::priority_queue<genomic_interval,
                                                std::vector<genomic_interval>,
                                                std::greater<>>;

[[nodiscard]] auto
load_counts_bed(const std::string &intervals_file)
  -> std::tuple<std::uint64_t, std::vector<double>> {
  std::vector<double> counts_hist;
  std::uint64_t n_reads{};
  std::uint64_t current_count{1};  // ADS: start at 1 for first read seen

  std::unordered_map<std::string, int> lookup;
  std::ifstream in(intervals_file);
  if (!in)
    throw std::runtime_error("failed to open file: " + intervals_file);
  std::string line;
  genomic_interval prev;
  std::string prev_chrom;
  std::int32_t prev_tid{-1};
  while (getline(in, line)) {
    ++n_reads;
    genomic_interval curr;
    curr.initialize(line, prev_chrom, prev_tid, lookup);
    if (curr < prev)
      throw std::runtime_error("reads unsorted in bed file: " + intervals_file);
    if (prev.tid != -1)
      update_counts_hist(curr, prev, counts_hist, current_count);
    prev = curr;
  }
  // to include the last read's count
  if (std::size(counts_hist) < current_count + 1)
    counts_hist.resize(current_count + 1, 0.0);
  ++counts_hist[current_count];

  return std::make_tuple(n_reads, std::move(counts_hist));
}

[[nodiscard]] auto
load_counts(const std::string &infile)
  -> std::tuple<std::uint64_t, std::vector<double>> {
  std::ifstream in(infile);
  if (!in)
    throw std::runtime_error("failed to open file: " + infile);
  const std::vector<double> vals((std::istream_iterator<double>(in)),
                                 std::istream_iterator<double>());
  if (vals.empty())
    return std::make_tuple(0, std::vector<double>{});
  const auto max_val = static_cast<std::uint64_t>(std::ranges::max(vals));
  auto counts_hist = std::vector(max_val + 1, 0.0);
  std::ranges::for_each(vals, [&](const auto v) { ++counts_hist[v]; });
  const auto n_reads = std::accumulate(std::cbegin(vals), std::cend(vals), 0LU);
  return std::make_tuple(n_reads, std::move(counts_hist));
}

[[nodiscard]] auto
load_histogram(const std::string &filename)
  -> std::tuple<std::uint64_t, std::vector<double>> {
  std::ifstream in(filename);
  if (!in)
    throw std::runtime_error("could not open histogram: " + filename);
  std::vector<double> counts_hist;
  std::uint64_t n_reads = 0;
  std::uint64_t line_count = 0LU;
  std::uint64_t prev_read_count = 0LU;
  std::string buffer;
  while (std::getline(in, buffer)) {
    ++line_count;
    std::uint64_t read_count = 0LU;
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
    n_reads += read_count * static_cast<std::uint64_t>(frequency);
  }
  return std::make_tuple(n_reads, std::move(counts_hist));
}

namespace {
struct position_rounder {
  std::mt19937 gen;
  std::uniform_real_distribution<double> d{0.0, 1.0};
  std::uint64_t bin_size{};
  explicit position_rounder(
    const std::uint64_t bin_size,
    const std::uint32_t seed = std::numeric_limits<std::uint32_t>::max()) :
    gen(seed != std::numeric_limits<std::uint32_t>::max()
          ? seed
          : (std::random_device())()),
    bin_size{bin_size} {}
  [[nodiscard]] auto
  operator()(const auto position) -> hts_pos_t {
    const auto frac = d(gen);
    const auto pos_bin = as_frac(position, bin_size);
    const auto left = static_cast<hts_pos_t>(std::floor(pos_bin));
    const auto right = static_cast<hts_pos_t>(std::ceil(pos_bin));
    return (frac < (pos_bin - left) ? left : right) *
           static_cast<hts_pos_t>(bin_size);
  }
};
}  // namespace

// split a mapped read into multiple genomic intervals based on the number of
// base pairs in each and probabilistically include the ending segments
static auto
split_genomic_interval(const genomic_interval &gi,
                       position_rounder &rounder,
                       const hts_pos_t bin_size)
  -> std::vector<genomic_interval> {
  // could shorten or lengthen; postcond: ends are at bin boundaries
  const hts_pos_t r_start = rounder(gi.start);
  const hts_pos_t r_stop = rounder(gi.stop);
  assert((r_stop - r_stop) % rounder.bin_size == 0);
  std::vector<genomic_interval> parts;  // gather all the parts at bin offsets
  for (auto pos = r_start; pos < r_stop; pos += bin_size)
    parts.emplace_back(gi.tid, pos, pos + bin_size, gi.strand);
  return parts;
}

static void
update_coverage_hist(const auto &curr,
                     const auto &prev,
                     std::vector<double> &counts_hist,
                     std::uint64_t &current_count) {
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
load_coverage_counts(const std::string &infile,
                     const std::uint32_t rng_seed,
                     const std::uint32_t bin_size,
                     const std::int64_t max_width,
                     const bool use_strand)
  -> std::tuple<std::uint64_t, std::uint64_t, std::vector<double>> {
  static constexpr auto bad_width_message =
    R"""({}: covers {}bp; increase max width)""";

  // to check that chroms are together
  std::unordered_map<std::string, int> lookup;

  genomic_interval_pq pq;
  genomic_interval prev_part;
  genomic_interval prev;
  std::string prev_chrom;
  std::int32_t prev_tid{-1};
  std::uint64_t current_count{1};  // ADS: start at 1 for first read seen

  // max dist helps identify when read parts will be sorted and can be
  // processed; this is not the same as the full reads being sorted
  const hts_pos_t max_dist = bin_size + max_width;

  std::uint64_t n_reads{};
  std::uint64_t total_bases{};
  std::vector<double> coverage_hist;

  auto rounder = position_rounder(bin_size, rng_seed);

  std::ifstream in(infile);
  if (!in)
    throw std::runtime_error("failed to open: " + infile);

  std::string line;
  while (std::getline(in, line)) {
    genomic_interval curr;
    curr.initialize(line, prev_chrom, prev_tid, lookup);
    if (!use_strand)  // ADS: if no request to use strand, set it to '+'
      curr.strand = '+';
    if (width(curr) > max_width)
      throw std::runtime_error(
        std::format(bad_width_message, to_string(curr), width(curr)));
    const auto len = std::size(curr);
    const auto parts = split_genomic_interval(curr, rounder, bin_size);
    const auto last = parts.back();
    std::ranges::for_each(parts, [&](auto &&p) { pq.push(p); });

    const auto can_pop = [&pq, &last, max_dist]() {
      return pq.top().tid != last.tid || pq.top().start + max_dist < last.start;
    };

    while (!pq.empty() && can_pop()) {
      const auto curr_part = pq.top();
      pq.pop();
      update_coverage_hist(curr_part, prev_part, coverage_hist, current_count);
      prev_part = curr_part;
    }

    ++n_reads;
    total_bases += len;

    prev = curr;
  }

  while (!pq.empty()) {
    const auto curr_part = pq.top();
    pq.pop();
    update_coverage_hist(curr_part, prev_part, coverage_hist, current_count);
    prev_part = curr_part;
  }
  return std::make_tuple(n_reads, total_bases, std::move(coverage_hist));
}

template <typename T>
static inline void
update_counts_hist_bam(const T &curr,
                       const T &prev,
                       std::vector<double> &counts_hist,
                       std::uint64_t &current_count) {
  if (prev == curr) {
    ++current_count;
    return;
  }
  if (std::size(counts_hist) < current_count + 1)
    counts_hist.resize(current_count + 1, 0.0);
  ++counts_hist[current_count];
  current_count = 1;
}

[[nodiscard]] auto
load_counts_bam(const std::string &infile,
                [[maybe_unused]] const std::uint32_t n_threads)
  -> std::tuple<std::uint64_t, std::vector<double>> {
  const auto not_mapped = [](const auto aln) -> bool {
    return aln->core.tid == -1;
  };
  const auto get_err = [&](const auto e) {
    return std::make_error_code(std::errc(e));
  };

  const hts_tpool_u tp(hts_tpool_init(static_cast<std::int32_t>(n_threads)),
                       &hts_tpool_destroy);
  if (!tp)
    throw std::runtime_error("failed to create threads");
  htsThreadPool tpool{.pool = tp.get(), .qsize = 0};
  const samFile_u in(hts_open(std::data(infile), "r"), &hts_close);
  if (!in)
    throw std::system_error(get_err(errno), "failed to open file: " + infile);
  const sam_hdr_t_u h(sam_hdr_read(in.get()), &sam_hdr_destroy);
  if (!h)
    throw std::system_error(get_err(errno), "failed to read header: " + infile);
  const bam1_t_u aln(bam_init1(), &bam_destroy1);
  if (!aln)
    throw std::system_error(get_err(errno), "failed to allocate bam record");
  const int ret = hts_set_thread_pool(in.get(), &tpool);
  if (ret < 0)
    throw std::runtime_error("failed to set thread pool");

  // to check that chroms are together
  const auto n_targets = h.get()->n_targets;
  std::vector<bool> chroms_seen(n_targets, false);

  std::uint64_t n_reads{};
  std::uint64_t current_count{1};  // ADS: start at 1 for first read seen

  std::vector<double> counts_hist;

  genomic_interval prev{};  // start with prev_aln being first read

  int r{};
  while ((r = sam_read1(in.get(), h.get(), aln.get())) >= 0) {
    if (not_mapped(aln.get()))
      continue;  // check that read is mapped
    ++n_reads;
    const auto curr = make_genomic_interval(aln.get());
    if (precedes_by_start(curr, prev))
      throw std::runtime_error("reads unsorted in: " + infile + "\n" +
                               to_string(prev) + "\n" + to_string(curr));
    if (curr.tid != prev.tid) {  // check that reads are sorted
      if (chroms_seen[curr.tid])
        throw std::runtime_error("input not sorted");
      chroms_seen[curr.tid] = true;
    }
    // ADS: check that mapped read is not secondary?
    update_counts_hist_bam(curr, prev, counts_hist, current_count);
    prev = curr;
  }
  if (r < -1)
    throw std::runtime_error("error reading file: " + infile);

  // account for the last read
  if (std::size(counts_hist) < current_count + 1)
    counts_hist.resize(current_count + 1, 0.0);
  ++counts_hist[current_count];

  return std::make_tuple(n_reads, std::move(counts_hist));
}

auto
load_coverage_counts_bam(const std::string &infile,
                         const std::uint32_t rng_seed,
                         const std::uint32_t bin_size,
                         const std::int64_t max_width,
                         const std::uint32_t n_threads,
                         const bool use_strand)
  -> std::tuple<std::uint64_t, std::uint64_t, std::vector<double>> {
  static constexpr auto bad_width_message =
    R"""({}: covers {}bp; increase max width)""";

  const auto rlen_from_cig = [](const auto aln) {
    return bam_cigar2rlen(aln->core.n_cigar, bam_get_cigar(aln));
  };
  const auto get_pos = [](const auto aln) -> hts_pos_t {
    return aln->core.pos;
  };
  const auto not_mapped = [](const auto aln) -> bool {
    return aln->core.tid == -1;
  };
  const auto get_err = [&](const auto e) {
    return std::make_error_code(std::errc(e));
  };

  const hts_tpool_u tp(hts_tpool_init(static_cast<std::int32_t>(n_threads)),
                       &hts_tpool_destroy);
  if (!tp)
    throw std::runtime_error("failed to create threads");
  htsThreadPool tpool{.pool = tp.get(), .qsize = 0};
  const samFile_u in(hts_open(std::data(infile), "r"), &hts_close);
  if (!in)
    throw std::system_error(get_err(errno), "failed to open file: " + infile);
  const sam_hdr_t_u h(sam_hdr_read(in.get()), &sam_hdr_destroy);
  if (!h)
    throw std::system_error(get_err(errno), "failed to read header: " + infile);
  const bam1_t_u aln(bam_init1(), &bam_destroy1);
  if (!aln)
    throw std::system_error(get_err(errno), "failed to allocate bam record");
  const int ret = hts_set_thread_pool(in.get(), &tpool);
  if (ret < 0)
    throw std::runtime_error("failed to set thread pool");

  // to check that chroms are together
  const auto n_targets = h.get()->n_targets;
  std::vector<bool> chroms_seen(n_targets, false);

  genomic_interval_pq pq;
  genomic_interval prev_part;
  genomic_interval prev;
  std::uint64_t current_count{1};  // ADS: start at 1 for first read seen

  // max dist helps identify when read parts will be sorted and can be
  // processed; this is not the same as the full reads being sorted
  const hts_pos_t max_dist = bin_size + max_width;

  std::uint64_t n_reads{};
  std::uint64_t total_bases{};
  std::vector<double> coverage_hist;

  auto rounder = position_rounder(bin_size, rng_seed);

  int r{};
  while ((r = sam_read1(in.get(), h.get(), aln.get())) >= 0) {
    if (not_mapped(aln.get()))
      continue;  // check that read is mapped

    const hts_pos_t len = rlen_from_cig(aln.get());
    const auto pos = get_pos(aln.get());
    const auto curr = genomic_interval{
      .tid = aln.get()->core.tid,
      .start = pos,
      .stop = pos + len,
      // ADS: if no request to use strand, set it to '+'
      .strand = use_strand && bam_is_rev(aln.get()) ? '-' : '+',
    };

    if (curr.tid != prev.tid) {
      if (chroms_seen[curr.tid])
        throw std::runtime_error("input not sorted");
      chroms_seen[curr.tid] = true;
    }

    if (width(curr) > max_width)
      throw std::runtime_error(
        std::format(bad_width_message, bam_get_qname(aln.get()), width(curr)));

    auto parts = split_genomic_interval(curr, rounder, bin_size);
    const auto last = parts.back();
    std::ranges::for_each(parts, [&](auto &&p) { pq.push(p); });

    const auto can_pop = [&pq, &last, max_dist]() {
      return pq.top().tid != last.tid || pq.top().start + max_dist < last.start;
    };

    while (!pq.empty() && can_pop()) {
      const auto curr_part = pq.top();
      pq.pop();
      update_coverage_hist(curr_part, prev_part, coverage_hist, current_count);
      prev_part = curr_part;
    }

    ++n_reads;
    total_bases += len;

    prev = curr;
  }
  if (r < -1)
    throw std::runtime_error("error reading file: " + infile);

  while (!pq.empty()) {
    const auto curr_part = pq.top();
    pq.pop();
    update_coverage_hist(curr_part, prev_part, coverage_hist, current_count);
    prev_part = curr_part;
  }
  return std::make_tuple(n_reads, total_bases, std::move(coverage_hist));
}

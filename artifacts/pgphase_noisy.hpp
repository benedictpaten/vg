#ifndef VG_PGPHASE_NOISY_HPP_INCLUDED
#define VG_PGPHASE_NOISY_HPP_INCLUDED

/** \file
 * Low-complexity interval detection (SDUST + tandem repeats) and region-splitting helpers.
 */

#include <cstddef>
#include <string_view>
#include <utility>
#include <vector>

namespace vg {
namespace pgphase_noisy {

/// Default SDUST score threshold (T/10 = 0.5).
constexpr int kDefaultSdustT = 5;
/// Default SDUST window length.
constexpr int kDefaultSdustW = 20;
/// Default maximum tandem repeat period.
constexpr int kDefaultTractMaxPeriod = 6;
/// Default minimum tandem repeat tract length.
constexpr int kDefaultTractMinLen = 10;
/// Default maximum tandem repeat tract length.
constexpr int kDefaultTractMaxLen = 500;
/// Default flank around repeats/candidates when splitting oversized regions.
constexpr int kDefaultSplitFlank = 30;

/// Half-open 0-based interval [beg, end).
struct Interval {
    int beg = 0;
    int end = 0;

    bool operator==(const Interval& other) const {
        return beg == other.beg && end == other.end;
    }
    int size() const { return end > beg ? end - beg : 0; }
};

/// Sorted, merged exact tandem repeat intervals of period 1..`max_period`, length
/// [`min_len`, `max_len`], and at least `min_copies` copies, padded by `pad` bases
/// (0-based, half-open, case-insensitive).
std::vector<Interval> tandem_repeat_intervals(std::string_view seq,
                                              int max_period = kDefaultTractMaxPeriod,
                                              int min_len = kDefaultTractMinLen,
                                              int max_len = kDefaultTractMaxLen,
                                              int min_copies = 3,
                                              int pad = 0);

/// Detect a leading exact tandem repeat in `seq` (period 1..`max_period`, minimum
/// length `min_len`, at least two copies). Returns `{period, run_len}`, or `{0, 0}`.
std::pair<size_t, size_t> leading_tandem_repeat(std::string_view seq,
                                                int max_period = kDefaultTractMaxPeriod,
                                                size_t min_len = 4);

/// Union of `sdust_intervals(seq, sdust_t, sdust_w)` and
/// `tandem_tracts(seq, max_period, min_len, max_len, 1)`, sorted and merged
/// (0-based, half-open).
std::vector<Interval> extension_intervals(std::string_view seq,
                                          int sdust_t = kDefaultSdustT,
                                          int sdust_w = kDefaultSdustW,
                                          int max_period = kDefaultTractMaxPeriod,
                                          int min_len = kDefaultTractMinLen,
                                          int max_len = kDefaultTractMaxLen);

/// Widen [beg, end) (0-based, half-open) to include every interval in the sorted,
/// merged `intervals` list that overlaps it. Returns the widened [beg, end).
Interval widen_interval(const std::vector<Interval>& intervals, int beg, int end);

/// Return true if [lo, hi) (0-based, half-open) contains any contiguous stretch
/// of at least `min_len` bases not covered by any interval in the sorted, merged
/// `intervals` list.
bool has_uncovered_stretch(const std::vector<Interval>& intervals,
                           int lo,
                           int hi,
                           int min_len);

}  // namespace pgphase_noisy
}  // namespace vg

#endif  // VG_PGPHASE_NOISY_HPP_INCLUDED

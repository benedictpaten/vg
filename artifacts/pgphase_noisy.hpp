#ifndef VG_PGPHASE_NOISY_HPP_INCLUDED
#define VG_PGPHASE_NOISY_HPP_INCLUDED

/** \file
 * Pure-C++ port of pgphaseMojo's low-complexity interval detection and
 * region-splitting helpers (pgphase/noisy.mojo and periodos/sdust.mojo).
 */

#include <cstddef>
#include <string_view>
#include <utility>
#include <vector>

namespace vg {
namespace pgphase_noisy {

/// Default SDUST score threshold (T/10 = 0.5), matching pgphase/noisy.mojo.
constexpr int kDefaultSdustT = 5;
/// Default SDUST window length, matching pgphase/noisy.mojo.
constexpr int kDefaultSdustW = 20;
/// Default maximum tandem repeat period, matching pgphase/noisy.mojo.
constexpr int kDefaultTractMaxPeriod = 6;
/// Default minimum tandem repeat tract length, matching pgphase/noisy.mojo.
constexpr int kDefaultTractMinLen = 10;
/// Default maximum tandem repeat tract length, matching pgphase/noisy.mojo.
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

/// Sort and merge overlapping or adjacent (cur.beg <= prev.end) half-open intervals.
std::vector<Interval> merge_intervals(std::vector<Interval> intervals);

/// SDUST low-complexity intervals over `seq` (0-based, half-open, merged).
/// Port of periodos/sdust.mojo (byte-identical to lh3/sdust -t T -w W).
std::vector<Interval> sdust_intervals(std::string_view seq,
                                      int threshold = kDefaultSdustT,
                                      int window = kDefaultSdustW);

/// Perfect tandem-repeat tracts over `seq` (period 1..max_period, >= 3 copies,
/// length in [min_len, max_len], padded by `pad` bp on each side and clamped to
/// [0, seq.size()]). Returned sorted and merged (0-based, half-open).
std::vector<Interval> tandem_tracts(std::string_view seq,
                                    int max_period = kDefaultTractMaxPeriod,
                                    int min_len = kDefaultTractMinLen,
                                    int max_len = kDefaultTractMaxLen,
                                    int pad = 1);

/// Union of `sdust_intervals(seq, sdust_t, sdust_w)` and
/// `tandem_tracts(seq, max_period, min_len, max_len, 1)`, sorted and merged
/// (0-based, half-open). Matches pgphase/noisy.mojo's `extension_intervals()`.
std::vector<Interval> extension_intervals(std::string_view seq,
                                          int sdust_t = kDefaultSdustT,
                                          int sdust_w = kDefaultSdustW,
                                          int max_period = kDefaultTractMaxPeriod,
                                          int min_len = kDefaultTractMinLen,
                                          int max_len = kDefaultTractMaxLen);

/// Widen [beg, end) (0-based, half-open) to include every interval in the sorted,
/// merged `intervals` list that overlaps it. Returns the widened [beg, end).
Interval widen_interval(const std::vector<Interval>& intervals, int beg, int end);

/// Return the midpoint of the widest gap within [lo, hi) (0-based, half-open)
/// that is not covered by any interval in the sorted, merged `tight` list, or
/// -1 if no uncovered base exists. Matches `widest_gap_middle()` in noisy.mojo.
int widest_gap_middle(const std::vector<Interval>& tight, int lo, int hi);

/// Return true if no interval in the sorted, merged `intervals` list overlaps
/// [pos - split_flank, pos + split_flank).
bool is_split_flank_clean(const std::vector<Interval>& intervals,
                          int pos,
                          int split_flank = kDefaultSplitFlank);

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

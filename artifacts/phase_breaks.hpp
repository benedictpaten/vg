#ifndef VG_PHASE_BREAKS_HPP_INCLUDED
#define VG_PHASE_BREAKS_HPP_INCLUDED

/** \file
 * Where reads do not say how the two assembled alleles of a site go on as two strands.
 */

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// A stretch of a pair of alleles that reads do not link across: what is before it and what is after
/// it are of two phase sets.
struct PhaseBreak {
    /// The stretch of each allele, as 0-based half-open offsets. It is empty where the allele has no
    /// bases there.
    array<pair<size_t, size_t>, 2> stretch;
    /// The offset in each allele where the strands are cut: the middle of its stretch.
    array<size_t, 2> cut;
    bool operator==(const PhaseBreak&) const = default;
};

/// Places that are the same on the two alleles, as reads aligned to both have them: the offset on
/// each.
using AllelePlaces = vector<array<size_t, 2>>;

/**
 * Return the breaks of a pair of alleles, in order on both, where `unlinked` has the stretches of
 * each allele that too few of its own strand's reads link. Either allele's stretch is a break of
 * both: along one of them alone, reads of both strands may be linked by a base that the other has
 * wrong. `alike` gives where a stretch of one is on the other; stretches that meet on either are
 * one break. `known` are breaks whose stretch of each allele is known already, joined with them.
 */
vector<PhaseBreak> join_breaks(const array<vector<pair<size_t, size_t>>, 2>& unlinked, AllelePlaces alike,
                               const array<size_t, 2>& lengths, const vector<PhaseBreak>& known = {});

/// The breaks of a pair of alleles, with what tells whether a site is called as that pair.
struct PairBreaks {
    /// The number of bases of each allele, and the `std::hash` of its bases.
    array<size_t, 2> length{0, 0};
    array<size_t, 2> hash{0, 0};
    vector<PhaseBreak> breaks;

    /// Return which allele each strand has, of strands with these bases: 0 where strand 0 has allele
    /// 0, 1 where it has allele 1, and nothing where the strands are not the pair.
    optional<int> first_allele(const array<optional<string>, 2>& strands) const;
};

/// A site's strands cut at the breaks of its alleles, for what is written.
struct CutSite {
    /// The number of bases of each strand between the site's bounds.
    array<size_t, 2> length{0, 0};
    /// The stretch of each strand that each cut is in, and the offset in it of the cut, in order.
    array<vector<pair<size_t, size_t>>, 2> stretches;
    array<vector<size_t>, 2> cuts;
    /// The `PS` of the piece before the first cut and of that after each cut. The first is the site's
    /// and the last is that of the heterozygous site after it, which it is phased with. Those between are of no
    /// other site.
    vector<size_t> phase_sets;
    /// A name for the piece after each cut that no phase block of the contig has.
    vector<size_t> blocks;
};

/**
 * Return a site's strands cut at `pair.breaks`, where they have the bases `strands`, or nothing where
 * there is no break or they are not the pair. `phase_set` is the site's `PS`, `next` that of the
 * contig's next heterozygous site or nothing where there is none, and `position` the site's: the pieces between
 * take the numbers after it, which are of bases inside the site.
 */
optional<CutSite> cut_site(const PairBreaks& pair, const array<optional<string>, 2>& strands, size_t phase_set,
                           const optional<size_t>& next, size_t position);

/// Return the breaks of the alleles `pair`, of `breaks` given as offsets in the alleles with flanks,
/// of which each has `before` bases before it.
PairBreaks breaks_of(const vector<PhaseBreak>& breaks, const array<string, 2>& pair, const array<size_t, 2>& before);

}

#endif

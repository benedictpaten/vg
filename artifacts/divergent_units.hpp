#ifndef VG_DIVERGENT_UNITS_HPP_INCLUDED
#define VG_DIVERGENT_UNITS_HPP_INCLUDED

/** \file
 * The stretches of a chain to assemble as one site each, because many of the reads aligned there differ
 * from the graph by more than the reads' errors.
 *
 * A read whose own sequence is not in the graph is aligned to the nearest there is, often with a high
 * mapping quality and no secondary record: nothing else in the graph fits it as well. Its differences are
 * then called as variants of one strand, one site at a time, though the read is of another chromosome. Each
 * such site is small and spanned by its reads, so none is assembled for what its reads show. Assembled
 * together, the reads of the place and the others make contigs apart, and only those of the place go from
 * flank to flank.
 *
 * How much a read may differ is what its own base qualities say, so neither the read set's error rate nor
 * a poor read moves the threshold; and the reads that differ are counted as a share of those there, so it
 * does not depend on how many the sample has. This says where to assemble and nothing of any read: every
 * read there goes to the assembly.
 */

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// The settings of `divergent_units`.
struct DivergentUnitOptions {
    /// The least share of a block's judged read bases that are of divergent reads, for the block to be in
    /// a unit. 0, the default, looks for none: 0.15 is what it was tried with, and is not proved.
    double share = 0.0;
    /// A read is divergent on a block where its substitutions, for each of its bases aligned there, are
    /// more than the errors its base qualities expect by over this.
    double excess = 0.01;
    /// The fewest aligned bases on a block by which a read is judged there.
    size_t min_bases = 1'000;
    /// A unit goes on, either way, to the first block with less than this share, which it includes unless
    /// the block has `min_gap` bases or more.
    double end_share = 0.05;
    /// The bases that a unit goes on for at most to find that block: past them it ends where its last
    /// block of `share` is.
    double max_extension = 1'000'000;
    /// Units with fewer bases than this between them are one: about what a unit's paths need of flank.
    double min_gap = 100'000;
};

/// The reads on a block of a chain, as `divergent_units` counts them.
struct DivergentBlock {
    /// The bases of the called walks, the mean of the strands'.
    double length = 0.0;
    /// The bases that the judged reads have aligned there, and those of them of divergent reads.
    double judged = 0.0;
    double divergent = 0.0;

    double share() const { return judged > 0.0 ? divergent / judged : 0.0; }
};

/// Return the mean probability of an error at a base of a read with the Phred scores `quality`, or a
/// negative number where it has none.
double expected_error(const string& quality);

/// Count a read with `aligned` bases on `block`, `substituted` of them unlike the graph's, whose qualities
/// expect errors at the rate `expected`. One with no qualities, or with too few bases there, is not judged.
void judge_read(DivergentBlock& block, size_t aligned, size_t substituted, double expected,
                const DivergentUnitOptions& options);

/// Return the units of `blocks`, a chain's in order, each from its first block to its last, both included,
/// in order and apart (`DivergentUnitOptions`).
vector<pair<size_t, size_t>> divergent_units(const vector<DivergentBlock>& blocks,
                                             const DivergentUnitOptions& options);

/// Return those of `units` that share no block with one of `held`, the units that are there for the copies
/// of a repeat: those have the blocks' reads already, and keep their ends.
vector<pair<size_t, size_t>> apart_from(vector<pair<size_t, size_t>> units,
                                        const vector<pair<size_t, size_t>>& held);

}

#endif

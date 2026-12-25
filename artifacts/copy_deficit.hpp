#ifndef VG_COPY_DEFICIT_HPP_INCLUDED
#define VG_COPY_DEFICIT_HPP_INCLUDED

/** \file
 * Stretches of a chain called at more copies than its reads cover, whose missing reads are at a
 * homologous copy, and the runs of the chain to assemble as one site for them.
 *
 * Where a rearrangement of the sample has its breakpoints in repeats longer than a read, every
 * read aligns end to end to one copy or another: none shows a large indel, an unaligned end or a
 * departure from the called walks, at any site. If the panel does not hold the rearrangement, both
 * strands are then called across sequence that one of them does not have. What the reads still say
 * is how many of them there are. Over a stretch longer than a read, there are reads for about one
 * copy fewer than are called, and other reads have secondary records there, whose primaries are at
 * the copy they came from or were drawn to.
 *
 * Read depth alone says less: it varies by a quarter or so over a hundred kilobases of unique
 * sequence, and falls where a sequence is hard to read. So a stretch counts only where it is long,
 * where about a whole copy is missing, and where secondary records show that the sequence has
 * homologous copies for its reads to be at.
 */

#include <cstddef>
#include <map>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// The settings of `copy_stretches` and `copy_runs`.
struct CopyDeficitOptions {
    /// Whether the test is made.
    bool enabled = true;
    /// The fewest bases a stretch has: more than most reads.
    double min_length = 100'000;
    /// A stretch lacks a copy where its primary records cover it less than this share of what the
    /// called copies would have: nearer to one copy of two than depth varies by itself.
    double deficit = 2.0 / 3.0;
    /// A stretch has reads of other copies where they cover it more than this share.
    double excess = 1.25;
    /// The least depth of secondary records on a stretch, as a share of the sample's coverage of
    /// two copies.
    double min_secondary = 0.25;
    /// The least share of the reads of a stretch with an excess that have a secondary record on a
    /// stretch with a deficit, for the two to be made one run.
    double link_fraction = 0.05;
    /// The most bases between two such stretches.
    double max_distance = 5'000'000;
    /// The bases a run goes on for beyond its stretches on either side, since the depth changes
    /// anywhere in the repeat that holds a breakpoint.
    double margin = 100'000;
};

/// Some neighbouring sites of a chain, with the junctions after them.
struct ChainBlock {
    /// The bases of the called walks, the mean of the strands'.
    double length = 0.0;
    /// The copies called.
    double copies = 2.0;
    /// The bases that primary records, whatever their mapping quality, and secondary records have
    /// on the called walks' nodes.
    double primary = 0.0;
    double secondary = 0.0;
};

/// A stretch of a chain's blocks, from the first to the last, both included, whose reads cover
/// fewer copies than are called (`deficit`), or more.
struct CopyStretch {
    size_t first = 0;
    size_t last = 0;
    bool deficit = true;
};

/**
 * Return the stretches of `blocks`, a chain's in order, with a deficit or an excess of reads, in
 * order. `coverage` is how many times the sample's reads cover two copies; where it is not
 * positive there are none. A block is in a stretch where it is in a window of
 * `CopyDeficitOptions::min_length` bases that has the deficit or the excess, and a stretch counts
 * where the depth of its secondary records is enough. A chain shorter than a window has none.
 */
vector<CopyStretch> copy_stretches(const vector<ChainBlock>& blocks, double coverage,
                                   const CopyDeficitOptions& options);

/// The reads of a stretch with an excess, and how many of them have a secondary record on each
/// stretch with a deficit, by its index.
struct ExcessLinks {
    size_t reads = 0;
    map<size_t, size_t> on_deficit;
};

/**
 * Return the runs of `blocks` to assemble, each from its first block to its last, both included,
 * in order and apart. There is one for each stretch of `stretches` with a deficit, with the
 * stretches with an excess that `links`, by their indices in `stretches`, link to it: its missing
 * reads are among theirs. Runs that share a block are made one. An excess alone makes no run.
 */
vector<pair<size_t, size_t>> copy_runs(const vector<ChainBlock>& blocks,
                                       const vector<CopyStretch>& stretches,
                                       const map<size_t, ExcessLinks>& links,
                                       const CopyDeficitOptions& options);

}

#endif

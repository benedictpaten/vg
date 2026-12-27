#ifndef VG_REPEAT_UNITS_HPP_INCLUDED
#define VG_REPEAT_UNITS_HPP_INCLUDED

/** \file
 * The stretches of a chain to assemble as one site each, because they hold copies of a repeat that
 * the reads cannot tell apart.
 *
 * Where a rearrangement of the sample has its breakpoints in repeats longer than a read, every
 * read aligns end to end to one copy or another: none shows a large indel, an unaligned end or a
 * departure from the called walks, at any site. If the panel does not hold the rearrangement, both
 * strands are then called across sequence that one of them does not have. The reads of the copies
 * have to be assembled together, as no copy has its own reads alone.
 *
 * The reads name the copies. A read that fits two of them about as well has a primary record on
 * one with a low mapping quality, and a secondary record on the other. A stretch is linked to
 * another where such reads, that fit the other, are a large share of its own reads. That is a
 * share of the reads that are there, so it does not depend on how many the sample has.
 *
 * A unit is all there is from one end of its links to the other. It has to end where its reads can
 * be of nowhere else: where it ends in a repeat, some of the reads across its end are at another
 * copy, outside the unit, and the contig that should reach the end stops short of it.
 */

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// The settings of `repeat_units`.
struct RepeatUnitOptions {
    /// Whether the units are looked for.
    bool enabled = true;
    /// The bases of the two stretches of a link: more than most reads.
    double window = 100'000;
    /// The most bases between the two stretches of a link, and the most a unit goes on for beyond
    /// its links on either side.
    double max_distance = 5'000'000;
    /// The least share of the read bases of a stretch that a link's reads have there.
    double link_share = 0.3;
    /// A unit ends where the reads of uncertain placement have less than this share of the bases
    /// over a window.
    double end_share = 0.1;
    /// A primary record's read is of uncertain placement where its mapping quality is below this,
    /// the most giraffe gives.
    int certain_mapq = 60;
};

/// Some neighbouring sites of a chain, with the junctions after them.
struct ChainBlock {
    /// The bases of the called walks, the mean of the strands'.
    double length = 0.0;
    /// The bases that primary records, whatever their mapping quality, have on the called walks'
    /// nodes, and those of them that the records of uncertain placement have.
    double primary = 0.0;
    double uncertain = 0.0;
};

/// The part of a read that one record of it has on one block.
struct ReadOnBlock {
    /// The read, by a hash of its name.
    uint64_t read = 0;
    size_t block = 0;
    /// The bases of the read there, half-open.
    size_t from = 0;
    size_t to = 0;
    /// Whether the record is a secondary one, and not a primary one of uncertain placement.
    bool secondary = false;
};

/// For each block, in order, the blocks that its reads of uncertain placement also fit, with the
/// bases of the reads that are on the first by their primary records and on the other by a
/// secondary one.
using BlockLinks = vector<vector<pair<size_t, uint64_t>>>;

/// Return the links between `count` blocks that `parts` make. The parts may be in any order.
BlockLinks block_links(vector<ReadOnBlock> parts, size_t count);

/**
 * Return the units of `blocks`, a chain's in order, each from its first block to its last, both
 * included, in order and apart.
 *
 * A window is the fewest blocks from a block on that have `RepeatUnitOptions::window` bases. Two
 * windows that share no block and are within `RepeatUnitOptions::max_distance` are linked where
 * the reads that `links` puts on both have `RepeatUnitOptions::link_share` or more of the first's
 * primary bases. Linked windows and all between them are one unit, and units that share a block
 * are one. Each then goes on, either way, to the first block past it whose last window's bases,
 * all past it, have a share of reads of uncertain placement below `RepeatUnitOptions::end_share`,
 * or to the end of the chain. Where there is none within `RepeatUnitOptions::max_distance`, it
 * ends where its links do.
 */
vector<pair<size_t, size_t>> repeat_units(const vector<ChainBlock>& blocks, const BlockLinks& links,
                                          const RepeatUnitOptions& options);

}

#endif

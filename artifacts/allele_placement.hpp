#ifndef VG_ALLELE_PLACEMENT_HPP_INCLUDED
#define VG_ALLELE_PLACEMENT_HPP_INCLUDED

/** \file
 * Placing a new allele of a site on the walk a strand is called with: the walk, with changes to
 * the bases of its steps so that it spells the allele.
 */

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "../src/handle.hpp"
#include "materialized_site.hpp"
#include "string_aligner.hpp"

namespace vg::multipass {

using namespace std;

/// The k-mers that can anchor an alignment of two strings: those of `kmer` bases, at most 32,
/// that occur in each string at most `most` times.
struct AnchorPass {
    size_t kmer;
    size_t most;
};

/// An allele placed on a walk.
struct Placement {
    /// The changes to the steps of the walk that make it spell the allele (see
    /// `CandidateAlleles::edits`).
    vector<AlleleEdit> edits;
    /// The alignment of the bases the walk has between its bounds to the allele.
    vector<AlignmentRun> runs;
};

/// Return the offsets in `first` and `second` of the matches of the k-mers of `pass` that both
/// have, as the longest chain of them that goes forward in both, in order.
vector<pair<uint32_t, uint32_t>> chained_matches(const string& first, const string& second,
                                                 const AnchorPass& pass);

/**
 * Call `align` with each number under `count`, that of a stretch of an alignment that is aligned
 * apart from the others, on up to `most_threads` threads, and return once all are done. `cells`
 * gives how many cells a stretch's matrix has, by which the small ones are not handed out. In a
 * parallel region this one's team runs them, so that a stretch can have stretches of its own that go
 * to threads with nothing else to do.
 */
void align_apart(size_t count, int most_threads, const function<size_t(size_t)>& cells,
                 const function<void(size_t)>& align);

/**
 * Align all of `first` to all of `second` with `aligner`, for strings that may be too long for
 * one alignment within its limits: through the chained k-mers they share, each stretch between
 * two of them aligned with `aligner` or anchored again by the k-mers within it (see
 * `align_anchored` in the source). Bases that cannot be aligned at all are one deletion and one
 * insertion. Gaps are not moved.
 */
vector<AlignmentRun> align_through_anchors(const string& first, const string& second,
                                           const StringAlignerParams& aligner);

/// Return the alignment of all of `first` to all of `second` that an allele is placed by:
/// `align_through_anchors` with the placement aligner, its gaps moved left.
vector<AlignmentRun> align_anchored(const string& first, const string& second);

/**
 * Place `allele`, the bases a new allele has between a site's two bounds, on `walk`, the walk
 * a strand is called with across the site.
 *
 * The bases of the nodes of `walk` between its first and last steps are aligned to `allele` (see
 * `align_anchored` in the source), and each difference becomes changes to the steps holding its
 * bases, as in `add_walk_allele`. The bound nodes keep their bases unless `walk` has none between
 * them.
 *
 * @return Nothing if `walk` does not start on `start` and end on `end`, has fewer than two steps,
 * starts and ends on one node, or does not spell `allele` with the changes.
 */
optional<Placement> place_on_called_walk(const HandleGraph& graph, const Traversal& walk,
                                         const handle_t& start, const handle_t& end,
                                         const string& allele);

}

#endif

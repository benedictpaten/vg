#ifndef VG_STRAND_WINDOW_HPP_INCLUDED
#define VG_STRAND_WINDOW_HPP_INCLUDED

/** \file strand_window.hpp
 *
 * Where the two called strands run over the reference around a site, and the bases they and the
 * reference have there.
 */

#include <functional>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "proposal_parts.hpp"
#include "allele_splicer.hpp"
#include "staged_site.hpp"
#include "edit_snarl_decomposition_overlay.hpp"

namespace vg::multipass {

using namespace std;

/// Return the bases of `path` from its first step on any of `nodes` to its last, inclusive: the
/// stretch of reference those nodes span, nodes the path visits between them included. Return no
/// bases where the path visits none of `nodes`. Where the path visits a node more than once, one
/// of its visits is taken.
string reference_stretch(const PathPositionHandleGraph& graph, path_handle_t path,
                         const unordered_set<nid_t>& nodes);

/// A crossing of a top-level site with no call.
struct UncalledCrossing {
    /// The nodes from the bound of the site that is entered to the other, both included, that stand for
    /// what the strands have there, which nothing says.
    vector<handle_t> nodes;
    /// The nodes of the site, those of its other walks too: a read may be on any of them.
    vector<nid_t> inside;
    size_t record_key = 0;
    /// The site, or null where it is not known.
    const StagedSite* site = nullptr;
    /// Whether `nodes` are the reference path's, and not the shortest walk's.
    bool by_reference = false;
    /// The bases of `nodes` between the bounds.
    size_t bases = 0;
};

/// Return the crossing of the site with no call that a walk enters at a node, as the node is read on
/// entering, or nothing.
using CrossUncalled = function<optional<UncalledCrossing>(const handle_t&)>;

/// Return the walk of fewest bases from `start` to `end`, the bounds of a site as its chain reads them, and
/// every node of the site it takes at most `max_bases` bases to come to, or nothing where no walk has so
/// few. Of walks as short, the one through the nodes with the lower IDs is taken, whatever the order of the
/// graph's edges. No path of the graph is looked at.
optional<UncalledCrossing> cross_shortest(const HandleGraph& graph, const handle_t& start, const handle_t& end,
                                          size_t max_bases);

/// Return the crossing of a site with no call from `start` to `end`, its bounds: the way the path `reference`
/// goes, where it is given and goes from the one to the other, and else `cross_shortest`. Nothing where the way
/// taken has more than `max_bases` bases: what the reference has there is then too long to stand for a strand. The shortest walks of
/// many sites in a row, as in a tandem repeat, can spell what no haplotype has.
optional<UncalledCrossing> cross_uncalled(const PathPositionHandleGraph& graph,
                                          const optional<path_handle_t>& reference, const handle_t& start,
                                          const handle_t& end, size_t max_bases);

/// Return `cross_uncalled` for the sites of `uncalled`, with the reference path each is placed on, by the
/// bound a walk enters each at: its start bound, or its end bound read backwards, and then the same walk
/// backwards.
CrossUncalled crossing_of(const PathPositionHandleGraph& graph, const EditSnarlDecompositionOverlay& decomposition,
                          const unordered_map<handle_t, const StagedSite*>& uncalled);

/// Why `walk_on` ended: `visit` said so, the sequence ended, or no strand has a walk on.
enum class WalkEnd { visitor, sequence, no_walk };

/// Visit the steps that strand `strand` takes after `from`, reading on the way `from` faces: along its walk
/// across each top-level site of `entered` that it enters, other than `left`, and between sites by the one
/// edge there is, with the strand's allele of each edit site of `edits_on`. Visit each step's node, read the
/// way the walk reads it, and its bases, until `visit` returns false or there is no way on. Each node's bases
/// carry the strand's changes at the edit sites on it, however the node is reached and read. A site the
/// strand has no walk across is crossed by the other strand's; where `off_walk` is given, it is set before
/// the first such step, and set too where neither has one and `cross` gives a crossing of the site. A site
/// with no call is crossed as `cross` says, and `off_walk` is not set for it:
/// what stands there is unlike the strand by no more than the site, and all beyond it is the strand's.
/// Nothing else here is taken from the reference.
WalkEnd walk_on(const HandleGraph& graph, const AlleleSplicer& splicer,
                const unordered_map<handle_t, pair<const StagedSite*, bool>>& entered,
                const unordered_map<nid_t, vector<const StagedSite*>>& edits_on, handle_t from, int strand,
                const StagedSite* left, const function<bool(handle_t, const string&)>& visit,
                bool* off_walk = nullptr, const CrossUncalled& cross = nullptr);

}

#endif

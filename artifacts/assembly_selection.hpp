#ifndef VG_ASSEMBLY_SELECTION_HPP_INCLUDED
#define VG_ASSEMBLY_SELECTION_HPP_INCLUDED

/** \file assembly_selection.hpp
 *
 * Which sites are assembled, and as what span: the share of the local reads that disagree with
 * the call at a site, and the runs of sites that are taken as one span.
 */

#include <array>
#include <functional>
#include <optional>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "proposal_parts.hpp"
#include "allele_proposal.hpp"
#include "contig_scaffold.hpp"
#include "phase_table.hpp"
#include "staged_site.hpp"
#include "strand_window.hpp"

namespace vg::multipass {

using namespace std;

/// A run of a chain's top-level sites to assemble as one site (`repeat_units`, `divergent_units`).
struct RepeatRun {
    /// Some of its sites in the order of the chain: the first and the last that a strand crosses,
    /// and enough between them for the windows of neighbours to share nodes.
    vector<StagedSite*> members;
    /// All of its sites.
    unordered_set<const StagedSite*> sites;
    /// Whether it is there because its reads differ from the graph, and not for the copies of a repeat.
    /// It joins the units whose windows reach its own.
    bool divergent = false;
};

/// Why the selected sites of a unit are not made one site across their run.
enum class SpanRefusal {
    /// They are not on one chain, in order, within the unit's window.
    chain,
    /// A top-level site with no phase or call lies between two of them.
    uncalled,
    /// Two sites of the run differ in their phase set, ploidy or placement.
    phase,
    /// A strand has a walk across some of the sites but not all, or none crosses the run.
    walk,
    /// The run keeps no allele.
    none_kept,
    /// The run's site could not be made.
    not_made,
    /// A strand's called bases across the run are not the guide's bases between the bounds its
    /// allele was built for.
    spelled,
    /// A site of the run is already in a site made with an assembled allele.
    claimed
};

/// Return the unit of each selected site, named by the unit's first site. The sites of a run (`run_of`)
/// are one unit, and so are sites whose windows, the node ids of `ranges`, share a node. A site that
/// `keeps_ends`, one of a repeat run, is joined to its own run alone. One of a run made for its divergent
/// reads is joined as any other: what is called there is what an assembly is to replace, and says nothing
/// of where the unit ends.
vector<size_t> join_sites(const vector<optional<size_t>>& run_of, const vector<char>& keeps_ends,
                          const vector<vector<pair<nid_t, nid_t>>>& ranges);

/// What follows a site on its chain (`next_on_chain`).
struct ChainStep {
    /// The next site with a call, or nothing where the walk does not reach one.
    optional<size_t> next;
    /// The nodes from the site's end bound to the next site's start bound, or to where the walk
    /// stopped, both included.
    vector<handle_t> junction;
    /// The record keys of the sites with no call that the junction crosses, and the nodes of those sites.
    vector<size_t> crossed;
    vector<nid_t> crossed_nodes;
};

/**
 * Walk from `end`, the end bound of the site `self`, to the next site of its chain, one of `starts`,
 * through nodes that every walk of the chain takes (`walk_to_next_site`), over at most `max_bases`
 * bases. Where the walk comes to a start bound in `uncalled` and `cross` gives a crossing of that
 * site, it goes on along it.
 */
ChainStep next_on_chain(const HandleGraph& graph, const handle_t& end, size_t self,
                        const unordered_map<handle_t, size_t>& starts,
                        const unordered_set<handle_t>& uncalled, size_t max_bases,
                        const CrossUncalled& cross = nullptr);

/**
 * Return the run of top-level sites from the first of `selected` to the last, in the order of
 * their chain, with every site between them, or nothing, with `refusal` set, where there is
 * none. Sites are indices: each has an end bound in `ends` and is named by its start bound in
 * `starts`, as the chain reads them. From each selected site the walk goes from its end bound
 * to the next site's start bound through nodes that every walk of the chain takes
 * (`walk_to_next_site`, at most `max_bases` bases), and on across that site, until it comes to
 * a selected site. It stops at a start bound in `uncalled`, a site with no call, and where the
 * next start bound is not in `window`, the nodes of the unit's window. Where `cross` is given and
 * gives a crossing of a site with no call, the walk goes on along it instead, as part of the
 * junction, and the site's record key is in the run's `crossed`.
 */
optional<SiteRun> chain_run(const HandleGraph& graph, const vector<handle_t>& ends,
                            const unordered_map<handle_t, size_t>& starts,
                            const unordered_set<handle_t>& uncalled,
                            const vector<size_t>& selected, const unordered_set<nid_t>& window,
                            size_t max_bases, SpanRefusal& refusal,
                            const CrossUncalled& cross = nullptr);

/**
 * Return the run that `chain_run` finds for `selected`, of `top_level`, where it can be one site:
 * none of its members is in `claimed`, each is placed as the first is (`placed_alike`) and each
 * two neighbours share a phase in `phases` (`same_phase`). Otherwise return nothing, with
 * `refusal` set.
 */
optional<SiteRun> run_of(const HandleGraph& graph, const PhaseTable& phases,
                         const vector<StagedSite*>& top_level, const vector<handle_t>& ends,
                         const unordered_map<handle_t, size_t>& starts,
                         const unordered_set<handle_t>& uncalled, const vector<size_t>& selected,
                         const unordered_set<nid_t>& window, size_t max_bases,
                         const unordered_set<size_t>& claimed, SpanRefusal& refusal,
                         const CrossUncalled& cross = nullptr);

/// A place a bound of a run of top-level sites may move to: the site whose outer bound node it
/// is, and the position of that node's end (before the run) or start (after it) on each strand's
/// guide.
struct BoundCandidate {
    size_t site = 0;
    ScaffoldBoundPair pair{};
};

/**
 * Return the places the start bound (first) and the end bound (second) of the run of top-level
 * sites from `head` to `tail` may move to, nearest first. Sites are indices, with start bounds
 * `starts_of` and end bounds `ends_of` as their chain reads them, and are named by their start
 * bound in `starts` and by their end bound read backwards in `flipped_ends`. From the run's end
 * bound the chain is followed as `chain_run` follows it (`walk_to_next_site`, at most `max_bases`
 * bases) to the next site, whose end bound node is the next place, and on; from its start bound,
 * backwards, each site's start bound node. `position` gives a place's pair from its side (0
 * before the run, 1 after it) and node, or nothing where a strand's guide does not reach the
 * node, or spells it otherwise. A side's list stops there, unless `pass_over`: then such a node is
 * passed over, until the junctions gone along since the last place have more than `max_bases` bases.
 * It stops too where the chain cannot be followed, and at a node `stops` holds, which adds one to
 * `stopped`.
 */
array<vector<BoundCandidate>, 2> bound_candidates(
        const HandleGraph& graph, const vector<handle_t>& starts_of, const vector<handle_t>& ends_of,
        const unordered_map<handle_t, size_t>& starts,
        const unordered_map<handle_t, size_t>& flipped_ends, size_t head, size_t tail,
        size_t max_bases, const function<bool(const handle_t&)>& stops,
        const function<optional<ScaffoldBoundPair>(int, const handle_t&)>& position,
        size_t& stopped, bool pass_over = false);

/// The orientations in which a site's two called walks take each node of the site: bit 1 where a
/// walk reads it forwards, bit 2 where a walk reads it backwards.
using WalkOrientations = unordered_map<nid_t, uint8_t>;

/// The visits of one read to the steps of a walk, by step index, the steps at which it has a
/// large indel, and those at which it departs from both of the site's called walks
/// (`departure_mappings`).
struct ReadMarks {
    vector<size_t> visited;
    vector<size_t> events;
    vector<size_t> departures;
};

/**
 * Return the share of the reads over one stretch of `window` bases of a walk whose steps have
 * `step_lengths` bases that disagree with the call there: in the stretch where most of `reads`
 * have an event (a large indel, or, where `departures` is set, a departure from the called
 * walks), that number over the number of reads that visit a step of the stretch. A read counts
 * once in a stretch, whatever its events there. Return 0 where no read has one.
 */
double local_share(const vector<size_t>& step_lengths, const vector<ReadMarks>& reads,
                   size_t window, bool departures = true);

/// Return the steps of `aln`'s path, by mapping index, at which it has an insertion or a
/// deletion of `LARGE_INDEL_MIN_LENGTH` bases or more, an unaligned end among them.
vector<size_t> large_indel_mappings(const Alignment& aln);

/**
 * Return the mappings of `aln`'s path that mark where it departs from both of a site's called
 * walks, whose nodes inside the site `walks` gives, along `min_length` graph bases or more.
 * `bounds` gives the site's bound nodes, likewise.
 *
 * The read's orientation against the walks is the one that more of its bases on the walks' nodes
 * agree with. Every walk takes a bound one way, on its way into the site or out of it, so where
 * the read comes in or goes out across a bound, all its bases beyond the bound count with it. A
 * mapping departs where it is on a walk's node in the orientation neither walk takes the node in,
 * read the read's way (an inverted stretch), or where it is on a node neither walk takes, between
 * two mappings on the walks' nodes inside the site (another path through the site). So a read that
 * comes in across a bound and goes on against the walks departs, although all it has inside the
 * site reads one way, while a read wholly inside the site that reads one way does not: nothing in
 * it says which way round the site is.
 * For each run of consecutive departing mappings with `min_length` graph bases or more, return
 * those of its mappings on the walks' nodes and the mapping on a walk's node next to the run on
 * either side, in order. The test reads only the graph and the walks, not the reference.
 */
vector<size_t> departure_mappings(const Alignment& aln, const WalkOrientations& walks,
                                  size_t min_length, const WalkOrientations& bounds = {});

}

#endif

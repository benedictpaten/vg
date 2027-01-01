#include <cxxabi.h>
#include <algorithm>
#include <chrono>
#include <thread>
#include <typeinfo>
#include <tuple>
#include <queue>
#include <memory>
#include <deque>
#include <system_error>
#include <mutex>
#include <condition_variable>
#include <cmath>
#include <array>
#include <functional>
#include <numeric>
#include <omp.h>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <cctype>
#include <map>
#include <ranges>
#include <set>
#include <sstream>
#include <string_view>
#include <unordered_map>
#include <unordered_set>

#include <sys/stat.h>

#include "assembly_proposer.hpp"
#include "allele_placement.hpp"
#include "allele_realign.hpp"
#include "external_program.hpp"
#include "proposal_step.hpp"
#include "read_strand_table.hpp"
#include "repeat_content.hpp"
#include "stage_timer.hpp"
#include "unit_tails.hpp"
#include "../src/snarls.hpp"
#include "../src/statistics.hpp"
#include "../src/utility.hpp"

namespace vg::multipass {

using namespace std;

/// A site is assembled where, on either strand, at least this share of the strand's reads over
/// one stretch of `signal_window` bases of its called walk have a large indel there or depart
/// from both called walks there (see `local_share` and `departure_mappings`).
static constexpr double min_share = 0.1;
static constexpr size_t signal_window = 1000;
/// A strand's reads are those with a record that has `min_window_bases` bases or more on the
/// nodes the strand's walk takes within `flank_bases` bases of the site, on either strand. The
/// strand's guide for the scaffolder has as many bases on either side.
static constexpr size_t flank_bases = 300000;
static constexpr size_t min_window_bases = 1000;
/// The region's reads, those with a record on the nodes either strand's walk takes within this
/// many bases of the site, are aligned to each new allele with this many bases of its strand on
/// either side.
static constexpr size_t realign_flank = 100000;
static constexpr size_t flank_max = realign_flank;
/// The fewest threads the assembler runs on.
static constexpr int assembler_threads = 4;
/// The most units whose reads are written at once: each holds its reads in memory.
static constexpr int preparing_threads = 8;
/// The most threads a unit's finish starts with: what it runs on them, the placement of its
/// alleles and their indexes, gains little from more, and its realignment is handed out as runs
/// of giraffe, which take threads of their own.
static constexpr int finish_threads = 16;
/// The fewest reads in a run of giraffe where an allele's reads are split into several runs so
/// that more can go at once, and the most threads a run asks for: one thread for each 125 of its
/// reads, and no fewer than `assembler_threads`.
static constexpr size_t realign_batch = 300;
static constexpr int realign_threads = 8;
struct AssemblyProposer::StrandWalks {
    /// The top-level site a walk enters at each node, as the node is read on entering, and
    /// whether it enters at the site's end bound, reading the site backwards.
    unordered_map<handle_t, pair<const StagedSite*, bool>> entered;
    /// The top-level edit sites with a phase on each node.
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;
    /// How a walk crosses the top-level sites with no phase or call.
    CrossUncalled cross;
};

struct AssemblyProposer::Window {
    /// The walk the strand takes across the site, from its start bound node to its end bound
    /// node.
    Traversal walk;
    /// The nodes of the window, each once.
    vector<nid_t> nodes;
    /// The nodes of the window within `realign_flank` bases of the site.
    vector<nid_t> near;
    /// The strand's bases up to the end of the start bound node, and from the start of the end
    /// bound node, `flank_max` of each where the walk has them.
    string before;
    string after;
    /// The strand's bases up to the end of the start bound node, and from the start of the end
    /// bound node, `flank_bases` of each where its called walk has them: the scaffolder's guide.
    string guide_before;
    string guide_after;
    /// Whether the guide has all of the strand from the start of the reference path, and to its end.
    bool path_starts = false;
    bool path_ends = false;
    /// The start bound node of each top-level site before the site, read forwards, that the
    /// guide spells as the node's own bases, and where it ends on the guide.
    unordered_map<handle_t, size_t> start_ends;
    /// The end bound node of each top-level site after the site, likewise, and where it starts,
    /// counted from the start of `guide_after`.
    unordered_map<handle_t, size_t> end_starts;
    /// The bases of the start and end bound nodes on the strand.
    size_t start_bound = 0;
    size_t end_bound = 0;
    /// The bases of each step of `walk`.
    StepSequences steps;
    /// Where the guide crosses a site with no call: the bound nodes, read as the guide goes, and the offsets of
    /// what is between them from the start of what is called (`called_bases`), so negative before the site.
    struct Uncalled {
        const StagedSite* site = nullptr;
        handle_t start;
        handle_t end;
        int64_t from = 0;
        int64_t to = 0;
    };
    /// Those before the site, across it and after it, the last from the start of `guide_after`.
    vector<Uncalled> uncalled_before;
    vector<Uncalled> uncalled;
    vector<Uncalled> uncalled_after;
};

/// Notes where a walk crosses the sites with no call, as it is followed.
class AssemblyProposer::UncalledNotes {
public:
    /// `spelled` says how many bases of the guide the walk has made so far.
    UncalledNotes(const CrossUncalled& cross, function<int64_t()> spelled)
        : cross(cross), spelled(std::move(spelled)) {}

    /// Return the crossing of the site entered at `node`, and note where it starts.
    optional<UncalledCrossing> enter(const handle_t& node) {
        optional<UncalledCrossing> crossing = cross ? cross(node) : std::nullopt;
        open.reset();
        if (crossing && crossing->site != nullptr) {
            ++count;
            by_reference += crossing->by_reference ? 1 : 0;
            if (!crossing->by_reference) {
                shortest.emplace_back(crossing->site, crossing->bases);
            }
            open = Window::Uncalled{.site = crossing->site, .start = node, .end = crossing->nodes.back(),
                                    .from = spelled()};
        }
        return crossing;
    }

    /// Note that the walk is at `node`, whose bases are not made yet.
    void at(const handle_t& node) {
        if (open && node == open->end) {
            open->to = spelled();
            found.push_back(*open);
            open.reset();
        }
    }

    /// The crossings the walk went to the end of, and how many it entered.
    vector<Window::Uncalled> found;
    size_t count = 0;
    /// How many of those it entered it crosses as the reference path does, and the others, which it crosses by
    /// their shortest walks, with the bases of these between the bounds.
    size_t by_reference = 0;
    vector<pair<const StagedSite*, size_t>> shortest;

private:
    const CrossUncalled& cross;
    function<int64_t()> spelled;
    optional<Window::Uncalled> open;
};

struct AssemblyProposer::Assembly {
    /// The directory it runs in, and its contigs or why it failed. A copy of its run moved to the
    /// lane runs in `lane` under it.
    string directory;
    ReadAssembler::Contigs result;
    /// The strand whose reads it assembles, or none where it assembles all of a unit's.
    optional<int> strand;
    /// The bases of its reads.
    size_t bases = 0;
    /// The copies of the unit's region its reads cover: the fewest of its sites' ploidies for all of
    /// the unit's reads, and one for one strand's.
    int copies = 2;
};

/// What the units assembled together leave of their contigs, as each is finished.
struct AssemblyProposer::PoolAlleles {
    /// The pool's name, its first unit's.
    string name;
    /// How many of its units are not finished.
    size_t left = 0;
    /// Whether its contigs are counted.
    bool counted = false;
    /// The alleles its finished units offered.
    vector<ScaffoldedAllele> alleles;
};

struct AssemblyProposer::Unit {
    /// The sites, as indices of the sites the proposer was given, and their windows.
    vector<size_t> members;
    vector<array<optional<Window>, 2>> windows;
    /// The directory of the unit's reads, empty where it has no reads.
    string directory;
    /// Whether units assembled with it are made of what is there, and it is removed after them all.
    bool directory_shared = false;
    /// The unit's assemblies: one of all its reads, in `directory`, or, where each strand's reads
    /// are assembled apart, one for each strand with reads, in `strand0` or `strand1` under it.
    vector<Assembly> assemblies;
    /// Whether one read's record visits both bound nodes of every site of the unit.
    bool spanned = false;
    /// Whether each strand's reads were asked to be assembled apart but could not be told apart.
    bool unseparated = false;
    /// The records left out of the unit's reads for having fewer than `min_window_bases` bases
    /// on its window.
    LimitCount short_reads;
    /// The nodes its reads are taken on beyond its windows' (`unit_read_nodes`).
    size_t site_nodes = 0;
    /// The unit's name for its report and kept directory: its first site's id, made safe for a
    /// file name.
    string name;
    /// The index of each member in the top-level sites.
    vector<size_t> top_members;
    /// The run of a unit of several sites, where they can be one site.
    unique_ptr<Span> span;
    /// Whether its reads were assembled with other units' (`Selected::pools`), or, under
    /// `AssemblyOptions::pool_near`, whether it was made of several units, whose sites are then never
    /// made one site.
    bool pooled = false;
    /// Where its reads are assembled with other units', or under `AssemblyOptions::charge_own_reads`,
    /// the names of those that reach the unit itself, with `min_window_bases` bases or more on its
    /// nodes between its flanks.
    unordered_set<string> own_reads;
    /// Where they are, its paths, found with those of the units it is assembled with
    /// (`trace_pool`), between the flanks of `pool_windows`.
    optional<UnitPaths> pool_paths;
    const array<optional<Window>, 2>* pool_windows = nullptr;
    /// Where the bounds of its site or run moved for those paths (`grown_to_assembly`).
    array<optional<ScaffoldBoundPair>, 2> pool_moves;
    /// The same with each set of the joins that reads leave open (`TailGraphs::with_open`).
    vector<optional<FoundPaths>> pool_open;
    /// Whether it is a run of `repeat_runs`, and whether one made for its divergent reads.
    bool repeat = false;
    bool divergent = false;
    /// Its report line on its reads, under `AssemblyOptions::report`, written once all units'
    /// reads are.
    string report;
    /// The alleles its finish offered for proposal, scaffolded.
    vector<ScaffoldedAllele> alleles;
    /// The graph of its assembly without tails, one for all the units of a pool.
    shared_ptr<TrimmedGraph> trimmed;
    /// The top-level sites in a site its finish made again with an assembled allele. A unit's
    /// growths reach only sites on its own windows, which no other unit's share, so each unit
    /// keeps its own.
    unordered_set<size_t> claimed;
};

struct AssemblyProposer::Span {
    /// The run, its members as indices in the top-level sites, and those sites in its order.
    SiteRun run;
    vector<const StagedSite*> sites;
    /// The record keys of the edit sites inside the nodes of the junctions.
    vector<size_t> edits_between;
    /// How many of them have a change called and no phase, which no strand's called bases carry.
    size_t unphased_edits = 0;
    /// Each strand's window across the run, from the first site's start bound to the last
    /// site's end bound.
    array<optional<Window>, 2> windows;
    /// The name of the run in the report and the kept files.
    string label;
};

optional<UncalledCrossing> cross_shortest(const HandleGraph& graph, const handle_t& start, const handle_t& end,
                                          size_t max_bases) {
    // The nodes in the order of the bases before them, and of their IDs, each with the one it is come to
    // from first in that order.
    using Reached = tuple<size_t, nid_t, bool>;
    std::priority_queue<Reached, vector<Reached>, std::greater<>> next;
    unordered_map<handle_t, pair<size_t, handle_t>> from;
    unordered_set<handle_t> done;
    from.emplace(start, pair(size_t(0), start));
    next.emplace(0, graph.get_id(start), graph.get_is_reverse(start));
    UncalledCrossing crossing;
    unordered_set<nid_t> inside;
    while (!next.empty()) {
        const auto [bases, id, reverse] = next.top();
        next.pop();
        const handle_t node = graph.get_handle(id, reverse);
        if (!done.insert(node).second) {
            continue;
        }
        if (inside.insert(id).second) {
            crossing.inside.push_back(id);
        }
        if (node == end) {
            continue;
        }
        const size_t after = bases + graph.get_length(node);
        if (after > max_bases) {
            continue;
        }
        graph.follow_edges(node, false, [&](const handle_t& onwards) {
            const auto [known, added] = from.try_emplace(onwards, after, node);
            if (added || after < known->second.first) {
                known->second = {after, node};
                next.emplace(after, graph.get_id(onwards), graph.get_is_reverse(onwards));
            }
        });
    }
    if (start == end || !done.contains(end)) {
        return std::nullopt;
    }
    for (handle_t node = end; node != start; node = from.at(node).second) {
        crossing.nodes.push_back(node);
    }
    crossing.nodes.push_back(start);
    std::ranges::reverse(crossing.nodes);
    return crossing;
}

optional<UncalledCrossing> cross_uncalled(const PathPositionHandleGraph& graph,
                                          const optional<path_handle_t>& reference, const handle_t& start,
                                          const handle_t& end, size_t max_bases) {
    optional<UncalledCrossing> crossing = cross_shortest(graph, start, end, max_bases);
    optional<vector<handle_t>> on_path;
    if (reference && start != end) {
        bool too_long = false;
        on_path = path_between(graph, *reference, start, end, max_bases, &too_long);
        if (too_long) {
            return std::nullopt;
        }
    }
    if (on_path) {
        if (!crossing) {
            crossing.emplace();
        }
        crossing->nodes = std::move(*on_path);
        crossing->by_reference = true;
        // The search for the shortest walk need not have come to all of the path.
        unordered_set<nid_t> inside(crossing->inside.begin(), crossing->inside.end());
        for (const handle_t& node : crossing->nodes) {
            if (inside.insert(graph.get_id(node)).second) {
                crossing->inside.push_back(graph.get_id(node));
            }
        }
    }
    if (crossing) {
        crossing->bases = 0;
        for (size_t i = 1; i + 1 < crossing->nodes.size(); ++i) {
            crossing->bases += graph.get_length(crossing->nodes[i]);
        }
    }
    return crossing;
}

/// Return `cross_uncalled` for the sites of `uncalled`, with the reference path each is placed on, by the bound a walk enters each at: its start bound,
/// or its end bound read backwards, and then the same walk backwards.
static CrossUncalled crossing_of(const PathPositionHandleGraph& graph, const EditSnarlDecompositionOverlay& decomposition,
                                 const unordered_map<handle_t, const StagedSite*>& uncalled) {
    auto entered = std::make_shared<unordered_map<handle_t, pair<const StagedSite*, bool>>>();
    for (const auto& [start, site] : uncalled) {
        entered->try_emplace(start, site, false);
        entered->try_emplace(graph.flip(decomposition.get_site_end(site->net)), site, true);
    }
    return [&graph, &decomposition, entered](const handle_t& node) -> optional<UncalledCrossing> {
        const auto found = entered->find(node);
        if (found == entered->end()) {
            return std::nullopt;
        }
        const auto& [site, backwards] = found->second;
        optional<path_handle_t> reference;
        if (!site->reference.no_reference && graph.has_path(site->reference.path_name)) {
            reference = graph.get_path_handle(site->reference.path_name);
        }
        optional<UncalledCrossing> crossing =
            cross_uncalled(graph, reference, decomposition.get_site_start(site->net),
                           decomposition.get_site_end(site->net), flank_bases);
        if (crossing) {
            crossing->record_key = site->record_key;
            crossing->site = site;
            if (backwards) {
                std::ranges::reverse(crossing->nodes);
                for (handle_t& at : crossing->nodes) {
                    at = graph.flip(at);
                }
            }
        }
        return crossing;
    };
}

/// Return the bases strand `strand` calls on `node`, read as `node` reads it, where a walk gives
/// it `bases`: the node's own bases with the changes the strand carries at the top-level edit
/// sites on it, or `bases` where they are not the node's own (a site under the walk's site
/// changes them). Every bases a strand is given on a node come from here, whichever walk reaches
/// the node and whichever way it is read.
static string called_on(const HandleGraph& graph, const AlleleSplicer& splicer,
                        const unordered_map<nid_t, vector<const StagedSite*>>& edits_on,
                        handle_t node, string bases, int strand) {
    const auto on_node = edits_on.find(graph.get_id(node));
    if (on_node == edits_on.end() || bases != graph.get_sequence(node)) {
        return bases;
    }
    return splicer.node_sequence(node, on_node->second, strand);
}

WalkEnd walk_on(const HandleGraph& graph, const AlleleSplicer& splicer,
                const unordered_map<handle_t, pair<const StagedSite*, bool>>& entered,
                const unordered_map<nid_t, vector<const StagedSite*>>& edits_on, handle_t from, int strand,
                const StagedSite* left, const function<bool(handle_t, const string&)>& visit,
                bool* off_walk, const CrossUncalled& cross) {
    handle_t at = from;
    // Go on along the crossing of the site entered at `node`, or return false with why the walk ends in
    // `ended`: there is none, or `visit` said so.
    WalkEnd ended = WalkEnd::no_walk;
    auto cross_site = [&](const handle_t& node) {
        const optional<UncalledCrossing> crossing = cross ? cross(node) : std::nullopt;
        if (!crossing || crossing->nodes.size() < 2) {
            return false;
        }
        for (size_t i = 1; i < crossing->nodes.size(); ++i) {
            const handle_t& step = crossing->nodes[i];
            if (!visit(step, called_on(graph, splicer, edits_on, step, graph.get_sequence(step), strand))) {
                ended = WalkEnd::visitor;
                return false;
            }
        }
        at = crossing->nodes.back();
        return true;
    };
    while (true) {
        const auto entering = entered.find(at);
        if (entering != entered.end() && entering->second.first != left) {
            // Cross the site along the strand's walk, or else the other's, from its second step to its last.
            const auto& [site, backwards] = entering->second;
            Traversal walk;
            StepSequences steps;
            int walked = -1;
            for (const int one : {strand, 1 - strand}) {
                if (splicer.strand_walk(*site, one, walk, steps) && walk.size() >= 2) {
                    walked = one;
                    break;
                }
                walk.clear();
                steps.clear();
            }
            if (walked != strand && off_walk != nullptr) {
                *off_walk = true;
            }
            if (walked < 0) {
                if (!cross_site(at)) {
                    return ended;
                }
                left = site;
                continue;
            }
            const size_t count = walk.size();
            for (size_t k = 1; k < count; ++k) {
                const size_t i = backwards ? count - 1 - k : k;
                const handle_t node = backwards ? graph.flip(walk[i]) : walk[i];
                string bases =
                    called_on(graph, splicer, edits_on, walk[i],
                              steps.empty() ? graph.get_sequence(walk[i]) : steps[i], walked);
                if (backwards) {
                    bases = reverse_complement(bases);
                }
                if (!visit(node, bases)) {
                    return WalkEnd::visitor;
                }
                at = node;
            }
            left = site;
            continue;
        }
        if (entering == entered.end()) {
            if (cross_site(at)) {
                left = nullptr;
                continue;
            }
            if (ended == WalkEnd::visitor) {
                return ended;
            }
        }
        // Between sites there is one way on.
        optional<handle_t> next;
        bool one_way = true;
        graph.follow_edges(at, false, [&](const handle_t& node) {
            one_way = !next;
            next = node;
            return one_way;
        });
        if (!next) {
            return WalkEnd::sequence;
        }
        if (!one_way) {
            return WalkEnd::no_walk;
        }
        if (!visit(*next, called_on(graph, splicer, edits_on, *next, graph.get_sequence(*next), strand))) {
            return WalkEnd::visitor;
        }
        at = *next;
        left = nullptr;
    }
}

void AssemblyProposer::note_flank(const StagedSite& site, int strand, const char* side, WalkEnd ends,
                                  bool off_walk, const UncalledNotes& uncalled, size_t guide,
                                  size_t flank) const {
    if (!options.report || (ends != WalkEnd::no_walk && !off_walk && uncalled.count == 0)) {
        return;
    }
    std::ostringstream line;
    line << "[vg call] assembly: flank " << side << ' ' << site.id << " strand " << strand << ": "
         << (ends == WalkEnd::no_walk ? "stops where no strand's walk goes on"
             : off_walk               ? "crosses a site it has no walk across by the other strand's"
                                      : "goes on")
         << ", sites with no call crossed " << uncalled.count << ", " << uncalled.by_reference
         << " as the reference does and " << uncalled.shortest.size() << " by the shortest walk, guide " << guide
         << " flank " << flank;
    for (const auto& [crossed, bases] : uncalled.shortest) {
        line << "; " << crossed->id << " by " << bases << " bases";
    }
    line << '\n';
#pragma omp critical(cerr)
    cerr << line.str();
}

optional<AssemblyProposer::Window> AssemblyProposer::window_of(const Parts& parts,
                                                               const AlleleSplicer& splicer,
                                                               const StrandWalks& walks,
                                                               const StagedSite& site,
                                                               int strand) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    Window window;
    StepSequences steps;
    if (!splicer.strand_walk(site, strand, window.walk, steps) || window.walk.size() < 2) {
        return std::nullopt;
    }
    for (const handle_t& node : window.walk) {
        window.nodes.push_back(graph.get_id(node));
    }
    window.near = window.nodes;
    // The strand's bases on each step, as `walk_on` gives them on every node it reaches.
    for (size_t k = 0; k < window.walk.size(); ++k) {
        window.steps.push_back(called_on(
            graph, splicer, walks.edits_on, window.walk[k],
            steps.empty() ? graph.get_sequence(window.walk[k]) : steps[k], strand));
    }
    auto step_length = [&](size_t i) { return window.steps[i].size(); };
    auto step_bases = [&](size_t i) { return window.steps[i]; };
    window.before = step_bases(0);
    window.after = step_bases(window.walk.size() - 1);
    window.start_bound = window.before.size();
    window.end_bound = window.after.size();
    window.guide_before = window.before;
    window.guide_after = window.after;
    const int64_t flank = flank_bases;
    const int64_t near = realign_flank;
    // Whether `node`, as the walk reads it, is a bound node of a top-level site the walk enters
    // at `entering`, and the guide spells it as the node's own bases.
    auto bound_spelled = [&](const handle_t& entering, const handle_t& node, const string& bases) {
        return walks.entered.contains(entering) && bases == graph.get_sequence(node);
    };
    // After the end bound: the nodes that start fewer than `flank` bases after it starts. The
    // guide goes on as far as the strand's called walk does.
    bool off_walk = false;
    UncalledNotes after_notes(walks.cross, [&]() { return (int64_t)window.guide_after.size(); });
    int64_t at = (int64_t)step_length(window.walk.size() - 1);
    const WalkEnd after_ends = walk_on(graph, splicer, walks.entered, walks.edits_on, window.walk.back(), strand,
            &site, [&](handle_t node, const string& bases) {
                if (window.after.size() < flank_max) {
                    window.after += bases;
                }
                const bool guiding = !off_walk && window.guide_after.size() < flank_bases;
                if (guiding) {
                    after_notes.at(node);
                    if (bound_spelled(graph.flip(node), node, bases)) {
                        window.end_starts.emplace(node, window.guide_after.size());
                    }
                    window.guide_after += bases;
                }
                if (at >= flank) {
                    return window.after.size() < flank_max
                           || (!off_walk && window.guide_after.size() < flank_bases);
                }
                window.nodes.push_back(graph.get_id(node));
                if (at < near) {
                    window.near.push_back(graph.get_id(node));
                }
                at += (int64_t)bases.size();
                return true;
            }, &off_walk, [&](const handle_t& node) { return after_notes.enter(node); });
    window.path_ends = after_ends == WalkEnd::sequence && !off_walk;
    note_flank(site, strand, "after", after_ends, off_walk, after_notes, window.guide_after.size(), window.after.size());
    // Before the start bound: the nodes that start no more than `flank` bases before it ends.
    // The bases before it are gathered read leftwards, and turned at the end.
    off_walk = false;
    at = -(int64_t)step_length(0);
    string leftwards;
    string guide_leftwards;
    UncalledNotes before_notes(walks.cross, [&]() {
        return (int64_t)(guide_leftwards.size() + window.start_bound);
    });
    // The start bound nodes on the guide, read forwards, and the guide bases after their ends.
    vector<pair<handle_t, size_t>> start_ends;
    const WalkEnd before_ends = walk_on(
            graph, splicer, walks.entered, walks.edits_on, graph.flip(window.walk.front()),
            strand, &site, [&](handle_t node, const string& bases) {
                if (leftwards.size() + window.start_bound < flank_max) {
                    leftwards += bases;
                }
                const bool guiding =
                    !off_walk && guide_leftwards.size() + window.start_bound < flank_bases;
                if (guiding) {
                    before_notes.at(node);
                    if (bound_spelled(graph.flip(node), node, bases)) {
                        start_ends.emplace_back(graph.flip(node),
                                                guide_leftwards.size() + window.start_bound);
                    }
                    guide_leftwards += bases;
                }
                if (at - (int64_t)bases.size() < -flank) {
                    return leftwards.size() + window.start_bound < flank_max
                           || (!off_walk
                               && guide_leftwards.size() + window.start_bound < flank_bases);
                }
                window.nodes.push_back(graph.get_id(node));
                if (at - (int64_t)bases.size() >= -near) {
                    window.near.push_back(graph.get_id(node));
                }
                at -= (int64_t)bases.size();
                return true;
            }, &off_walk, [&](const handle_t& node) { return before_notes.enter(node); });
    window.path_starts = before_ends == WalkEnd::sequence && !off_walk;
    note_flank(site, strand, "before", before_ends, off_walk, before_notes, window.start_bound + guide_leftwards.size(),
               window.start_bound + leftwards.size());
    window.before = reverse_complement(leftwards) + window.before;
    if (window.before.size() > flank_max) {
        window.before.erase(0, window.before.size() - flank_max);
    }
    window.after.resize(std::min(window.after.size(), flank_max));
    window.guide_before = reverse_complement(guide_leftwards) + window.guide_before;
    if (window.guide_before.size() > flank_bases) {
        window.guide_before.erase(0, window.guide_before.size() - flank_bases);
    }
    window.guide_after.resize(std::min(window.guide_after.size(), flank_bases));
    // Of the crossings too, only those wholly on the guide are kept. Those before the site were noted leftwards.
    for (const Window::Uncalled& found : after_notes.found) {
        if (found.to <= (int64_t)window.guide_after.size()) {
            window.uncalled_after.push_back(found);
        }
    }
    for (const Window::Uncalled& found : before_notes.found | std::views::reverse) {
        if (found.to <= (int64_t)window.guide_before.size()) {
            window.uncalled_before.push_back({.site = found.site, .start = graph.flip(found.end),
                                              .end = graph.flip(found.start), .from = -found.to,
                                              .to = -found.from});
        }
    }
    // Only the bound nodes wholly on the guide are kept.
    for (const auto& [node, after_end] : start_ends) {
        if (after_end + graph.get_length(node) <= window.guide_before.size()) {
            window.start_ends.emplace(node, window.guide_before.size() - after_end);
        }
    }
    std::erase_if(window.end_starts, [&](const auto& found) {
        return found.second + graph.get_length(found.first) > window.guide_after.size();
    });
    return window;
}

/// The reads taken for one site, by name.
struct TakenRead {
    /// The read's bases and qualities.
    string sequence;
    string quality;
    /// Whether the read has more than one record, and so is not taken.
    bool several = false;
};

/// Write `names` of `reads` to `directory`, as `reads.fq` (or `reads.fa` where a read has no
/// qualities) and `reads.names`, in the order of their names. Return the bases of the reads written.
static size_t write_reads(const string& directory, const map<string, TakenRead>& reads,
                          const vector<string>& names) {
    const bool qualities = std::ranges::all_of(names, [&](const string& name) {
        return reads.at(name).quality.size() == reads.at(name).sequence.size();
    });
    ofstream out(directory + (qualities ? "/reads.fq" : "/reads.fa"));
    ofstream listed(directory + "/reads.names");
    size_t bases = 0;
    for (const string& name : names) {
        const TakenRead& read = reads.at(name);
        write_read(out, name, read.sequence, read.quality, qualities);
        listed << name << '\n';
        bases += read.sequence.size();
    }
    out.close();
    listed.close();
    if (!out || !listed) {
        throw std::runtime_error("cannot write " + std::to_string(names.size()) + " reads to " + directory);
    }
    return bases;
}

/// Return what `error` says, after its type where that is not one a failed step throws: the unit it is of
/// is given up, and not the call.
static string reason_of(const std::exception& error) {
    if (dynamic_cast<const std::runtime_error*>(&error) != nullptr) {
        return error.what();
    }
    int failed = 0;
    const unique_ptr<char, void (*)(void*)> name(
        abi::__cxa_demangle(typeid(error).name(), nullptr, nullptr, &failed), std::free);
    return string(failed == 0 && name ? name.get() : typeid(error).name()) + ": " + error.what();
}

/// Return a source of the reads that `write_reads` wrote to `directory`.
static ReadSource written_reads(const string& directory) {
    const string fastq = directory + "/reads.fq";
    return reads_of_file(std::filesystem::exists(fastq) ? fastq : directory + "/reads.fa");
}

UnitPathOptions path_options(const AssemblyOptions& options, const string& directory) {
    return {.telomere = options.telomere,
            .joining_reads = options.read_joins ? written_reads(directory) : ReadSource()};
}

/// Return the lines, each after `about`, that say what the reads say of the overlaps `unlinked`: first how
/// many there are, and then each that they can say something of.
static string overlap_lines(const vector<UnlinkedOverlap>& unlinked, const string& about) {
    if (unlinked.empty()) {
        return "";
    }
    std::ostringstream lines;
    size_t vouched = 0, tested = 0;
    for (const UnlinkedOverlap& overlap : unlinked) {
        vouched += overlap.reads.vouched();
        tested += overlap.reads.tested;
    }
    lines << about << ": overlaps of ends without links " << unlinked.size() << ", reads can tell of "
          << tested << ", taken " << vouched << endl;
    for (const UnlinkedOverlap& overlap : unlinked) {
        lines << about << ": overlap " << overlap.from << ' ' << overlap.to << ' ' << overlap.bases
              << " bases, differences at its ends " << overlap.differences << ", reads across "
              << overlap.reads.across << ", other ways " << overlap.reads.other_after << " after, "
              << overlap.reads.other_before << " before: "
              << (overlap.reads.vouched() ? "taken" : overlap.reads.tested ? "undecided" : "undecided, untested")
              << endl;
    }
    return lines.str();
}

/// Return how long it is since `start` by the clock, for a report.
static string since(const std::chrono::steady_clock::time_point& start) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(1)
         << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << " s";
    return text.str();
}

/// Return `graph` without the tails of its unitigs that keep two from being joined (`without_tails`), with
/// what was looked at, and the time it took by the clock, written to `report`, each line after `about`. Return
/// nothing where that fails.
static optional<TailGraphs> tails_left_off(const UnitigGraph& graph, const PathAligner& align,
                                           const string& directory, const UnitPathOptions& how, bool hifi,
                                           const string& about, ostream& report) {
    const auto start = std::chrono::steady_clock::now();
    optional<TailGraphs> without;
    try {
        WithoutTails found = without_tails(graph, align, minimap2_read_aligner(directory, omp_get_max_threads(), hifi),
                                           how);
        report << tail_lines(found, about);
        without = std::move(found);
    } catch (const std::exception& error) {
        report << about << ": its tails are not looked at: " << reason_of(error) << endl;
    }
    if (how.joining_reads) {
        std::ostringstream line;
        line << std::fixed << std::setprecision(1) << about << ": tails looked at in "
             << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << " s" << endl;
        report << line.str();
    }
    return without;
}

/// Mark on `paths`, those through `graph` with the joins `best` of `sets`, where the strands could go on the other
/// way round with those of a set `near` it, as good but for the score, and say so in `report`, after `about`. No set
/// has both ways, as two joins at one end are never made together.
static void mark_near_sets(UnitPaths& paths, const UnitigGraph& graph, const vector<TailJoins>& sets, size_t best,
                           const vector<size_t>& near, const string& about, ostream& report) {
    if (near.empty()) {
        return;
    }
    auto crossings = [&]() {
        size_t marked = 0;
        for (const ScaffoldInterval& stretch : paths.alleles[0]->provenance) {
            marked += stretch.crossing > 0;
        }
        return marked;
    };
    vector<UnitigLink> ways = graph.links;
    for (const size_t set : near) {
        for (const UnitigGraph::TailJoin& join : sets[set].joins) {
            ways.push_back(join.link);
        }
    }
    for (const UnitigGraph::TailJoin& join : sets[best].joins) {
        ways.push_back(join.link);
    }
    const size_t before = crossings();
    for (optional<ScaffoldedAllele>& allele : paths.alleles) {
        for (ScaffoldInterval& stretch : allele->provenance) {
            stretch.crossing = 0;
        }
        // Another set's allele could be this strand's.
        allele->one_piece = false;
    }
    mark_crossings(paths.alleles, ways);
    report << about << ": only the score tells the open joins that are taken from " << near.size()
           << " other sets, so the strands could change unitigs at " << crossings() << " places in place of " << before << endl;
}

/// Return the contigs of the contig GFA `file`, each its name there and its bases, in the order of
/// the file: none where it cannot be read.
static vector<pair<string, string>> gfa_contigs(const string& file) {
    vector<pair<string, string>> contigs;
    ifstream in(file);
    string line;
    while (getline(in, line)) {
        if (line.size() < 2 || line[0] != 'S' || line[1] != '\t') {
            continue;
        }
        const size_t name_end = line.find('\t', 2);
        if (name_end == string::npos) {
            continue;
        }
        const size_t bases_end = line.find('\t', name_end + 1);
        contigs.emplace_back(line.substr(2, name_end - 2),
                             line.substr(name_end + 1, bases_end == string::npos
                                                           ? string::npos
                                                           : bases_end - name_end - 1));
    }
    return contigs;
}

/// Return the unitig graph in the GFA `file`: its unitigs, the overlaps between them that are given as
/// a match alone, and what its reads (the A lines) and their depth (`rd:i:`) say. Where `read_names`
/// is given, it is set to the names of each unitig's reads.
static UnitigGraph gfa_unitigs(const string& file, vector<vector<string>>* read_names = nullptr) {
    UnitigGraph graph;
    unordered_map<string, size_t> place;
    vector<pair<double, size_t>> depths;
    size_t bases = 0, reads = 0, read_bases = 0;
    // Of each unitig, the two least starts of its reads and the two furthest ends.
    vector<array<size_t, 2>> starts, stops;
    ifstream in(file);
    for (string line; getline(in, line);) {
        std::istringstream fields(line);
        string kind, name;
        fields >> kind >> name;
        if (kind == "S") {
            string sequence, tag;
            double depth = 0.0;
            fields >> sequence;
            while (fields >> tag) {
                if (tag.starts_with("rd:i:")) {
                    depth = std::stod(tag.substr(5));
                }
            }
            depths.emplace_back(depth, sequence.size());
            bases += sequence.size();
            place.emplace(name, graph.unitigs.size());
            graph.unitigs.emplace_back(name, std::move(sequence));
            graph.reads.push_back(0);
            starts.push_back({numeric_limits<size_t>::max(), numeric_limits<size_t>::max()});
            stops.push_back({0, 0});
            if (read_names != nullptr) {
                read_names->emplace_back();
            }
        } else if (kind == "A") {
            string strand, read;
            size_t at = 0, from = 0, to = 0;
            const auto unitig = place.find(name);
            if (fields >> at >> strand >> read >> from >> to && unitig != place.end()) {
                ++graph.reads[unitig->second];
                array<size_t, 2>& start = starts[unitig->second];
                start = at < start[0] ? array{at, start[0]} : array{start[0], std::min(start[1], at)};
                array<size_t, 2>& stop = stops[unitig->second];
                const size_t last = at + to - from;
                stop = last > stop[0] ? array{last, stop[0]} : array{stop[0], std::max(stop[1], last)};
                if (read_names != nullptr) {
                    (*read_names)[unitig->second].push_back(read);
                }
                ++reads;
                read_bases += to - from;
            }
        } else if (kind == "L") {
            string from_strand, to_strand;
            UnitigLink link{.from = name};
            char match = 0;
            if (fields >> from_strand >> link.to >> to_strand >> link.overlap >> match && match == 'M') {
                link.from_reverse = from_strand == "-";
                link.to_reverse = to_strand == "-";
                graph.links.push_back(std::move(link));
            }
        }
    }
    for (size_t u = 0; u < graph.unitigs.size(); ++u) {
        const size_t length = graph.unitigs[u].second.size();
        graph.lone.push_back({std::min(starts[u][1], length), length - std::min(stops[u][1], length)});
    }
    // The depth of half of the bases or more is that of one haplotype's reads.
    std::ranges::sort(depths);
    size_t shallower = 0;
    for (const auto& [depth, length] : depths) {
        shallower += length;
        if (2 * shallower >= bases) {
            graph.read_starts = read_bases == 0 ? 0.0 : depth * (double)reads / (double)read_bases;
            break;
        }
    }
    return graph;
}

optional<string> HifiasmAssembler::missing() const {
    if (find_program(program)) {
        return std::nullopt;
    }
    return string(program) + " on PATH";
}

bool HifiasmAssembler::well_under_way(const string& directory) const {
    // hifiasm writes "==> corrected reads for round 1" to its log as its first round of read
    // correction ends.
    ifstream log(directory + "/hifiasm.log");
    string line;
    while (getline(log, line)) {
        if (line.find("corrected reads for round 1") != string::npos) {
            return true;
        }
    }
    return false;
}

AssemblerDatasheet HifiasmAssembler::datasheet() const {
    // Fitted to the runs of hifiasm 0.25.0-r726 on the 247 read sets of a whole-genome call of HG002
    // (ONT reads at 44x) on CHM13, given no genome size. On the 199 read sets whose stretch of CHM13
    // was known, a least-squares fit gives log CPU time = c + 1.24 log(read bases) + log(11) x (the
    // repeated share of the stretch), with leave-one-out R2 0.86. It ranks the costly read sets
    // apart from the rest, but cannot tell the costliest among them: chr19's centromere took two
    // thirds of hifiasm's CPU time and was eleventh by predicted cost. 27 read sets had 1 Mb or more
    // of high-copy bases in their stretch (the least of them 1.16 Mb; of the rest, the most had
    // 0.24 Mb), and the 23 costliest read sets were among them. chr19's and chr11's centromeres and
    // the long arm of chrY were the three costliest, and each of the other 24 took 8 CPU hours or
    // less. A read set of 50 Mb of reads (100 MB of FASTQ) or less took half a minute at the median
    // on four threads, and five minutes at the most.
    static_assert(RepeatContent::kmer_length == 31 && RepeatContent::minimizer_window == 50
                      && RepeatContent::repeated_places == 10
                      && RepeatContent::high_copy_places == 100,
                  "hifiasm's numbers were fitted to repeat content measured with these settings");
    return AssemblerDatasheet{.cost_size_power = 1.24,
                              .cost_repeat_factor = 11.0,
                              .far_more_high_copy_bases = 1e6,
                              .lane_after = std::chrono::minutes(10),
                              .short_run_bases = 50e6,
                              .short_run_wait = std::chrono::minutes(5)};
}

size_t assembly_genome_size(size_t bases, double coverage, int copies) {
    if (!(coverage > 0.0) || copies < 2) {
        return 0;
    }
    const double size = (double)bases / (coverage * copies / 2.0);
    return size >= 1.0 && size < 1e15 ? (size_t)std::llround(size) : 0;
}

ReadAssembler::Contigs HifiasmAssembler::assemble(const string& directory, const string& reads,
                                                  int threads, bool haplotypes, size_t genome_size,
                                                  const std::atomic<bool>* stop) const {
    Contigs contigs;
    vector<string> arguments = {program};
    if (!hifi) {
        arguments.emplace_back("--ont");
    }
    arguments.insert(arguments.end(), {"-t", std::to_string(threads), "-f0"});
    if (genome_size > 0) {
        // hifiasm reads a genome size only with a suffix such as k. Given one, it takes the k-mer
        // coverage peak nearest the reads' bases over the genome size.
        std::ostringstream size;
        size << std::fixed << std::setprecision(3) << (double)genome_size / 1000.0 << "k";
        arguments.emplace_back("--hg-size");
        arguments.push_back(size.str());
    }
    arguments.insert(arguments.end(), {"-o", "asm", reads});
    const ExternalProgramResult ran = run_program(ExternalProgram{
        .arguments = arguments,
        .directory = directory, .stdout_file = "hifiasm.out", .stderr_file = "hifiasm.log",
        .stop = stop});
    if (!ran.ok()) {
        contigs.error = ran.error;
        contigs.stopped = ran.stopped;
        return contigs;
    }
    if (haplotypes) {
        contigs.haplotypes[0] = gfa_contigs(directory + "/asm.bp.hap1.p_ctg.gfa");
        contigs.haplotypes[1] = gfa_contigs(directory + "/asm.bp.hap2.p_ctg.gfa");
        contigs.unitigs = gfa_unitigs(directory + "/asm.bp.p_utg.gfa", &contigs.unitig_reads);
    } else {
        contigs.primary = gfa_contigs(directory + "/asm.bp.p_ctg.gfa");
    }
    return contigs;
}

ReadDepth two_copy_read_depth(StagedSiteTable& staged, const EditSnarlDecompositionOverlay& sites) {
    // The number of sites with each read count.
    map<size_t, size_t> sites_with;
    staged.for_each([&sites_with, &sites](const StagedSite& site) {
        if (site.placement.level == 0 && !sites.is_edit(site.net) && site.ploidy == 2
            && !site.genotype.empty() && site.score != nullptr && site.score->n_reads > 0) {
            ++sites_with[site.score->n_reads];
        }
    });
    const SummaryStatistics statistics = summary_statistics(sites_with);
    return ReadDepth{.median = statistics.median, .sites = statistics.number_of_values};
}

AssemblyCoverage assembly_coverage(const optional<double>& given,
                                   const function<ReadDepth()>& measure, size_t min_sites) {
    if (given.has_value()) {
        return AssemblyCoverage{.coverage = *given, .measured = std::nullopt};
    }
    const ReadDepth depth = measure();
    return AssemblyCoverage{.coverage = depth.sites >= min_sites ? depth.median : 0.0,
                            .measured = depth};
}

unordered_set<nid_t> unit_read_nodes(const HandleGraph& graph,
                                     const vector<pair<handle_t, handle_t>>& site_bounds,
                                     unordered_set<nid_t> window) {
    for (const auto& [start, end] : site_bounds) {
        const unordered_set<nid_t> inside = site_contents(graph, start, end, true).first;
        window.insert(inside.begin(), inside.end());
    }
    return window;
}

string reference_stretch(const PathPositionHandleGraph& graph, path_handle_t path,
                         const unordered_set<nid_t>& nodes) {
    // The first and the last step of the path on the nodes, each with where it starts on the path.
    optional<pair<size_t, step_handle_t>> first;
    optional<pair<size_t, step_handle_t>> last;
    for (const nid_t id : nodes) {
        graph.for_each_step_on_handle(graph.get_handle(id), [&](const step_handle_t& step) {
            if (graph.get_path_handle_of_step(step) != path) {
                return true;
            }
            const size_t start = graph.get_position_of_step(step);
            if (!first || start < first->first) {
                first.emplace(start, step);
            }
            if (!last || start > last->first) {
                last.emplace(start, step);
            }
            return false;
        });
    }
    string bases;
    if (!first) {
        return bases;
    }
    for (step_handle_t step = first->second; step != graph.path_end(path);
         step = graph.get_next_step(step)) {
        bases += graph.get_sequence(graph.get_handle_of_step(step));
        if (step == last->second) {
            break;
        }
    }
    return bases;
}

/// Put `counts`' counts of strands (alleles, kept, dropped, refused, realign_failed) back to
/// `before`.
static void restore_strands(AssemblyCounts& counts, const array<size_t, 5>& before) {
    counts.alleles = before[0];
    counts.kept = before[1];
    counts.dropped = before[2];
    counts.refused = before[3];
    counts.realign_failed = before[4];
}

/// Add the counts of `more` to `into`.
static void add_counters(ScaffoldCounters& into, const ScaffoldCounters& more) {
    into.bridges += more.bridges;
    into.bound_moves += more.bound_moves;
    into.far_moves += more.far_moves;
    into.refused_moves += more.refused_moves;
    into.outvoted_bridges += more.outvoted_bridges;
    into.contained += more.contained;
    into.stray_landings += more.stray_landings;
    into.misplaced_flank_landings += more.misplaced_flank_landings;
    into.other_orientation_flank_landings += more.other_orientation_flank_landings;
    into.fold_backs += more.fold_backs;
    into.skipped_bridges += more.skipped_bridges;
    into.skipped_bridge_bases += more.skipped_bridge_bases;
    into.flankless_contigs += more.flankless_contigs;
    into.flankless_bases += more.flankless_bases;
    into.between_contigs += more.between_contigs;
    into.between_bases += more.between_bases;
    into.end_flank_stops += more.end_flank_stops;
    into.contradicted += more.contradicted;
    into.no_anchor += more.no_anchor;
    into.min_anchors += more.min_anchors;
    into.jump += more.jump;
    into.flank_edge += more.flank_edge;
    into.band += more.band;
}

AssemblyCounts& AssemblyCounts::operator+=(const AssemblyCounts& other) {
    sites += other.sites;
    selected += other.selected;
    units += other.units;
    assemblies += other.assemblies;
    contigs += other.contigs;
    units_assembled += other.units_assembled;
    given_up += other.given_up;
    abut_joins += other.abut_joins;
    fill_joins += other.fill_joins;
    fill_bases += other.fill_bases;
    contigs_left_out += other.contigs_left_out;
    partition_rescaffolds += other.partition_rescaffolds;
    left_out_bases += other.left_out_bases;
    unit_lines.insert(unit_lines.end(), other.unit_lines.begin(), other.unit_lines.end());
    alleles += other.alleles;
    kept += other.kept;
    dropped += other.dropped;
    refused += other.refused;
    realign_failed += other.realign_failed;
    several += other.several;
    merged += other.merged;
    run_sites += other.run_sites;
    between += other.between;
    traced += other.traced;
    one_path += other.one_path;
    for (const auto& [why, times] : other.untraced) {
        untraced[why] += times;
    }
    run_lengths += other.run_lengths;
    for (size_t i = 0; i < apart.size(); ++i) {
        apart[i] += other.apart[i];
    }
    grown += other.grown;
    grown_sites += other.grown_sites;
    for (size_t i = 0; i < growth_refused.size(); ++i) {
        growth_refused[i] += other.growth_refused[i];
    }
    candidates_stopped += other.candidates_stopped;
    unused.insert(unused.end(), other.unused.begin(), other.unused.end());
    add_counters(scaffolder, other.scaffolder);
    short_reads += other.short_reads;
    unphased_edits += other.unphased_edits;
    return *this;
}

double local_share(const vector<size_t>& step_lengths, const vector<ReadMarks>& reads,
                   size_t window, bool departures) {
    // The stretches each step lies in.
    vector<pair<size_t, size_t>> stretches(step_lengths.size());
    size_t at = 0;
    size_t last = 0;
    for (size_t i = 0; i < step_lengths.size(); ++i) {
        const size_t length = std::max<size_t>(step_lengths[i], 1);
        stretches[i] = {at / window, (at + length - 1) / window};
        last = std::max(last, stretches[i].second);
        at += step_lengths[i];
    }
    if (step_lengths.empty()) {
        return 0.0;
    }
    // For each stretch, the reads that visit it and those that have a large indel in it, each
    // counted once.
    vector<size_t> visiting(last + 1, 0);
    vector<size_t> marked(last + 1, 0);
    vector<size_t> seen(last + 1, SIZE_MAX);
    vector<size_t> seen_mark(last + 1, SIZE_MAX);
    for (size_t r = 0; r < reads.size(); ++r) {
        for (const size_t step : reads[r].visited) {
            for (size_t w = stretches[step].first; w <= stretches[step].second; ++w) {
                if (seen[w] != r) {
                    seen[w] = r;
                    ++visiting[w];
                }
            }
        }
        auto mark = [&](const vector<size_t>& steps) {
            for (const size_t step : steps) {
                for (size_t w = stretches[step].first; w <= stretches[step].second; ++w) {
                    if (seen_mark[w] != r) {
                        seen_mark[w] = r;
                        ++marked[w];
                    }
                }
            }
        };
        mark(reads[r].events);
        if (departures) {
            mark(reads[r].departures);
        }
    }
    size_t best = 0;
    for (size_t w = 1; w <= last; ++w) {
        if (marked[w] > marked[best]) {
            best = w;
        }
    }
    return marked[best] == 0 ? 0.0
                             : (double)marked[best] / (double)std::max(visiting[best], marked[best]);
}

vector<size_t> large_indel_mappings(const Alignment& aln) {
    vector<size_t> found;
    for (int m = 0; m < aln.path().mapping_size(); ++m) {
        for (const Edit& edit : aln.path().mapping(m).edit()) {
            const size_t read_bases = (size_t)edit.to_length();
            const size_t graph_bases = (size_t)edit.from_length();
            const size_t indel = read_bases > graph_bases ? read_bases - graph_bases
                                                          : graph_bases - read_bases;
            if (indel >= LARGE_INDEL_MIN_LENGTH) {
                found.push_back((size_t)m);
                break;
            }
        }
    }
    return found;
}

vector<size_t> departure_mappings(const Alignment& aln, const WalkOrientations& walks,
                                  size_t min_length, const WalkOrientations& bounds) {
    const Path& path = aln.path();
    const int count = path.mapping_size();
    // Each mapping's orientations on the walks, read the read's way (0 where its node is on
    // neither walk), and its graph bases; the first and last mappings inside the site; and the
    // first and last there or on a bound.
    vector<uint8_t> way(count, 0);
    vector<size_t> bases(count, 0);
    size_t along = 0;
    size_t against = 0;
    int first_on = -1;
    int last_on = -1;
    int first_at = -1;
    int last_at = -1;
    for (int m = 0; m < count; ++m) {
        const Mapping& mapping = path.mapping(m);
        bases[m] = (size_t)std::max(0, mapping_from_length(mapping));
        const nid_t node = mapping.position().node_id();
        const auto inside = walks.find(node);
        const auto bound = bounds.find(node);
        uint8_t taken = (uint8_t)((inside != walks.end() ? inside->second : 0)
                                  | (bound != bounds.end() ? bound->second : 0));
        if (taken == 0) {
            continue;
        }
        if (mapping.position().is_reverse()) {
            taken = (uint8_t)(((taken & 1) << 1) | ((taken & 2) >> 1));
        }
        way[m] = taken;
        first_at = first_at < 0 ? m : first_at;
        last_at = m;
        if (inside != walks.end()) {
            first_on = first_on < 0 ? m : first_on;
            last_on = m;
        }
    }
    if (first_on < 0) {
        return {};
    }
    // What the read has beyond a bound it enters or leaves the site by goes the bound's way.
    if (first_at < first_on) {
        bases[first_at] = std::accumulate(bases.begin(), bases.begin() + first_at + 1, (size_t)0);
    }
    if (last_at > last_on) {
        bases[last_at] = std::accumulate(bases.begin() + last_at, bases.end(), (size_t)0);
    }
    for (int m = first_at; m <= last_at; ++m) {
        along += way[m] == 1 ? bases[m] : 0;
        against += way[m] == 2 ? bases[m] : 0;
    }
    // The orientation, of the read's, that no walk takes where the read is read its own way.
    const uint8_t other = along >= against ? 2 : 1;
    auto departs = [&](int m) {
        return way[m] == other || (way[m] == 0 && m > first_on && m < last_on);
    };
    vector<size_t> found;
    for (int m = 0; m < count;) {
        if (!departs(m)) {
            ++m;
            continue;
        }
        int end = m;
        size_t run = 0;
        while (end < count && departs(end)) {
            run += bases[end];
            ++end;
        }
        if (run >= min_length) {
            if (m > 0 && way[m - 1] != 0) {
                found.push_back((size_t)(m - 1));
            }
            for (int k = m; k < end; ++k) {
                if (way[k] != 0) {
                    found.push_back((size_t)k);
                }
            }
            if (end < count && way[end] != 0) {
                found.push_back((size_t)end);
            }
        }
        m = end;
    }
    return found;
}

void count_joins(const ScaffoldedAllele& allele, AssemblyCounts& counts) {
    counts.abut_joins += std::ranges::count(allele.junctions, ScaffoldJunction::abut);
    counts.fill_joins += std::ranges::count(allele.junctions, ScaffoldJunction::fill);
    counts.fill_bases += allele.fill_bases;
}

void note_left_out(const string& unit, const vector<ScaffoldContig>& contigs,
                   const vector<ScaffoldedAllele>& alleles, AssemblyCounts& counts) {
    // A contig is used under its name with its orientation, `+` or `-`, after it.
    unordered_set<string> used;
    vector<string> bases;
    for (const ScaffoldedAllele& allele : alleles) {
        for (const string& placed : allele.contigs) {
            used.insert(placed.substr(0, placed.size() - 1));
        }
        bases.push_back(allele.bases);
    }
    for (const ScaffoldContig& contig : contigs) {
        if (used.contains(contig.name)) {
            continue;
        }
        const size_t missing = bases_not_in(contig.bases, bases);
        ++counts.contigs_left_out;
        counts.left_out_bases += missing;
        counts.unit_lines.push_back(unit + " contig " + contig.name + " left out: "
                                    + std::to_string(contig.bases.size()) + " bases, "
                                    + std::to_string(missing) + " bases not in either allele");
    }
}

string join_summary(const AssemblyCounts& counts) {
    return "[vg call] assembly: joins: " + std::to_string(counts.abut_joins) + " abut, "
           + std::to_string(counts.fill_joins) + " fill with " + std::to_string(counts.fill_bases)
           + " fill bases; " + std::to_string(counts.contigs_left_out)
           + " contigs left out, with " + std::to_string(counts.left_out_bases)
           + " bases not in either allele; " + std::to_string(counts.partition_rescaffolds)
           + " sites scaffolded again without contigs given to another site";
}

bool has_large_change(const Placement& placed) {
    return std::ranges::any_of(placed.runs, [](const AlignmentRun& run) {
        return (run.op == AlignmentOp::Insertion || run.op == AlignmentOp::Deletion)
               && run.length >= LARGE_INDEL_MIN_LENGTH;
    });
}

array<bool, 2> strands_to_propose(const array<optional<Placement>, 2>& placed,
                                  const array<bool, 2>& differs, bool any_change) {
    const bool large = any_change || std::ranges::any_of(placed, [](const optional<Placement>& strand) {
        return strand && has_large_change(*strand);
    });
    array<bool, 2> proposed{false, false};
    for (size_t strand = 0; strand < 2; ++strand) {
        proposed[strand] = large && placed[strand] && differs[strand];
    }
    return proposed;
}

vector<PhaseBreak> shared_stretches(const array<vector<ScaffoldInterval>, 2>& provenance) {
    // The name of a contig ends with the way round that it is taken.
    auto same = [](const ScaffoldInterval& a, const ScaffoldInterval& b) {
        return a.from_contig && b.from_contig
               && string_view(a.source).substr(0, a.source.size() - 1)
                      == string_view(b.source).substr(0, b.source.size() - 1)
               && (a.source != b.source || (a.source_from < b.source_to && b.source_from < a.source_to));
    };
    vector<PhaseBreak> shared;
    for (const ScaffoldInterval& a : provenance[0]) {
        for (const ScaffoldInterval& b : provenance[1]) {
            if (!same(a, b)) {
                continue;
            }
            // One after another on both is one stretch.
            if (!shared.empty() && shared.back().stretch[0].second == a.from && shared.back().stretch[1].second == b.from) {
                shared.back().stretch[0].second = a.to;
                shared.back().stretch[1].second = b.to;
            } else {
                shared.push_back(PhaseBreak{.stretch = {pair(a.from, a.to), pair(b.from, b.to)}, .cut = {0, 0}});
            }
        }
    }
    return shared;
}

vector<PhaseBreak> open_crossings(const array<vector<ScaffoldInterval>, 2>& provenance) {
    vector<PhaseBreak> crossings;
    // The overlap is before the unitig that is gone on to, whose bases from its end on are the allele's.
    auto overlap = [](const ScaffoldInterval& next) {
        return pair(next.from - std::min(next.from, (size_t)std::max<int64_t>(next.source_from, 0)), next.from);
    };
    for (const ScaffoldInterval& a : provenance[0]) {
        const auto b = std::ranges::find(provenance[1], a.crossing, &ScaffoldInterval::crossing);
        if (a.crossing > 0 && b != provenance[1].end()) {
            crossings.push_back(PhaseBreak{.stretch = {overlap(a), overlap(*b)}, .cut = {0, 0}});
        }
    }
    return crossings;
}

/// Return the words for the report on where the phase set of a site ends within it, and why. `shared` is
/// how many stretches of unitigs both its alleles take, where they are paths, and `fit` what the reads say
/// of them.
static string ended_text(const PairBreaks& breaks, const optional<size_t>& shared, const PairFit& fit) {
    std::ostringstream text;
    text << ": phase set ended at " << breaks.breaks.size() << " places: ";
    if (shared) {
        text << *shared << " stretches both strands take; " << fit.unlinked_crossings
             << " places where they could change unitigs not linked by reads; start "
             << (fit.unlinked_ends[0] ? "not linked by reads" : "linked") << "; end "
             << (fit.unlinked_ends[1] ? "not linked by reads" : "linked");
    } else {
        text << "no reads link across, alleles not paths";
    }
    text << "; at";
    for (const PhaseBreak& at : breaks.breaks) {
        text << ' ' << at.stretch[0].first << '-' << at.stretch[0].second << ','
             << at.stretch[1].first << '-' << at.stretch[1].second;
    }
    return text.str();
}

vector<size_t> join_sites(const vector<optional<size_t>>& run_of, const vector<char>& keeps_ends,
                          const vector<vector<pair<nid_t, nid_t>>>& ranges) {
    vector<size_t> unit_of(run_of.size());
    std::iota(unit_of.begin(), unit_of.end(), 0);
    std::function<size_t(size_t)> root = [&](size_t x) {
        return unit_of[x] == x ? x : unit_of[x] = root(unit_of[x]);
    };
    // Each unit's root is its first site, whatever order its sites are joined in.
    auto join = [&](size_t x, size_t y) {
        const size_t a = root(x);
        const size_t b = root(y);
        if (a != b) {
            unit_of[std::max(a, b)] = std::min(a, b);
        }
    };
    unordered_map<size_t, size_t> first_of_run;
    // Two windows share a node where two of their ranges overlap: the ranges of every window, sorted
    // by their first ids, are swept once, and one that starts at or before the end of the
    // furthest-reaching so far shares a node with it.
    vector<std::tuple<nid_t, nid_t, size_t>> swept;
    for (size_t k = 0; k < run_of.size(); ++k) {
        if (run_of[k]) {
            join(k, first_of_run.emplace(*run_of[k], k).first->second);
        }
        if (!keeps_ends[k]) {
            for (const auto& [first, last] : ranges[k]) {
                swept.emplace_back(first, last, k);
            }
        }
    }
    std::ranges::sort(swept);
    bool reached = false;
    nid_t reach = 0;
    size_t reacher = 0;
    for (const auto& [first, last, k] : swept) {
        if (reached && first <= reach) {
            join(k, reacher);
        }
        if (!reached || last > reach) {
            reached = true;
            reach = last;
            reacher = k;
        }
    }
    for (size_t k = 0; k < unit_of.size(); ++k) {
        root(k);
    }
    return unit_of;
}

AssemblyProposer::SiteShares AssemblyProposer::share_at(const Parts& parts,
                                                         const AlleleSplicer& splicer,
                                                         const StagedSite& site) const {
    const HandleGraph& graph = *parts.graph;
    SiteShares found;
    // Each strand's steps inside the site, and the step each of their nodes first is; and the
    // orientations either walk takes each node inside the site in, and each bound node.
    vector<size_t> lengths[2];
    unordered_map<nid_t, size_t> step_of[2];
    WalkOrientations orientations;
    WalkOrientations bounds;
    auto take = [&](WalkOrientations& nodes, handle_t node) {
        nodes[graph.get_id(node)] |= graph.get_is_reverse(node) ? 2 : 1;
    };
    for (int strand = 0; strand < 2; ++strand) {
        Traversal walk;
        StepSequences steps;
        if (!splicer.strand_walk(site, strand, walk, steps) || walk.size() < 3) {
            continue;
        }
        for (size_t k = 1; k + 1 < walk.size(); ++k) {
            const nid_t id = graph.get_id(walk[k]);
            step_of[strand].try_emplace(id, k - 1);
            lengths[strand].push_back(steps.empty() ? graph.get_length(walk[k]) : steps[k].size());
            take(orientations, walk[k]);
        }
        take(bounds, walk.front());
        take(bounds, walk.back());
    }
    if (orientations.empty()) {
        return found;
    }
    vector<nid_t> inside;
    inside.reserve(orientations.size());
    for (const auto& [id, taken] : orientations) {
        inside.push_back(id);
    }
    const vector<pair<nid_t, nid_t>> ranges =
        id_ranges(unordered_set<nid_t>(inside.begin(), inside.end()));
    // Each read's marks on the steps of the strands it goes to, as for the read sets.
    const array<bool, 2> has{!lengths[0].empty(), !lengths[1].empty()};
    const size_t phase_set = parts.read_strands->phase_set_of(site.record_key);
    vector<ReadMarks> marks[2];
    parts.read_source->for_each_read_uncounted(ranges, [&](const SiteRead& read) {
        const Alignment& aln = *read.aln;
        const array<bool, 2> sets =
            read_sets_of(parts.read_strands->read_strand_of(aln.name()), phase_set, has);
        const vector<size_t> events = large_indel_mappings(aln);
        const vector<size_t> departures =
            departure_mappings(aln, orientations, LARGE_INDEL_MIN_LENGTH, bounds);
        for (int strand = 0; strand < 2; ++strand) {
            if (!sets[strand]) {
                continue;
            }
            ReadMarks marked;
            // The step of each mapping on the strand's walk, by mapping.
            vector<optional<size_t>> on(aln.path().mapping_size());
            for (int m = 0; m < aln.path().mapping_size(); ++m) {
                const auto step = step_of[strand].find(aln.path().mapping(m).position().node_id());
                if (step != step_of[strand].end()) {
                    marked.visited.push_back(step->second);
                    on[m] = step->second;
                }
            }
            if (marked.visited.empty()) {
                continue;
            }
            for (const size_t m : events) {
                if (on[m]) {
                    marked.events.push_back(*on[m]);
                }
            }
            // A departure on a node of the other strand's walk alone is marked at the nearest
            // mapping on this strand's walk.
            for (const size_t m : departures) {
                for (size_t d = 0; d < on.size(); ++d) {
                    if (m >= d && on[m - d]) {
                        marked.departures.push_back(*on[m - d]);
                        break;
                    }
                    if (m + d < on.size() && on[m + d]) {
                        marked.departures.push_back(*on[m + d]);
                        break;
                    }
                }
            }
            marks[strand].push_back(std::move(marked));
        }
    });
    for (int strand = 0; strand < 2; ++strand) {
        found.reads[strand] = marks[strand].size();
        found.indels[strand] = local_share(lengths[strand], marks[strand], signal_window, false);
        found.shares[strand] = local_share(lengths[strand], marks[strand], signal_window, true);
    }
    return found;
}

struct AssemblyProposer::Selected {
    /// The splicer that gives the strands' walks, which outlives the selection.
    const AlleleSplicer* splicer = nullptr;
    StrandWalks walks;
    /// The units, by their first site.
    map<size_t, Unit> units;
    /// The units, by their first sites, whose reads are assembled together, each pool in order.
    /// A unit in none is assembled by itself.
    vector<vector<size_t>> pools;
    /// The top-level sites with a phase and a call, and their start and end bounds as their
    /// chain reads them.
    vector<StagedSite*> top_level;
    vector<handle_t> starts_of;
    vector<handle_t> ends_of;
    /// Each of them by its start bound, and by its end bound read backwards.
    unordered_map<handle_t, size_t> starts;
    unordered_map<handle_t, size_t> flipped_ends;
    /// The start bounds of the top-level sites with no phase or call.
    unordered_set<handle_t> uncalled;
    /// Those sites, by the same bounds.
    unordered_map<handle_t, const StagedSite*> uncalled_sites;
    /// The edit sites on each node, with or without a phase.
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;
    /// The selected sites, as indices in `top_level`, by the IDs of their bound nodes.
    unordered_map<nid_t, vector<size_t>> selected_bounds;
};

ChainStep next_on_chain(const HandleGraph& graph, const handle_t& end, size_t self,
                        const unordered_map<handle_t, size_t>& starts,
                        const unordered_set<handle_t>& uncalled, size_t max_bases,
                        const CrossUncalled& cross) {
    ChainStep step;
    auto starts_site = [&](const handle_t& node) {
        const auto starting = starts.find(node);
        if (starting == starts.end() || starting->second == self) {
            return false;
        }
        step.next = starting->second;
        return true;
    };
    size_t bases = 0;
    bool reached = walk_to_next_site(graph, end, max_bases, starts_site, step.junction, bases);
    while (!reached && cross && uncalled.contains(step.junction.back())) {
        // Go on along the crossing of the site with no call.
        const optional<UncalledCrossing> crossing = cross(step.junction.back());
        if (!crossing || crossing->nodes.size() < 2) {
            break;
        }
        for (size_t i = 1; i < crossing->nodes.size(); ++i) {
            step.junction.push_back(crossing->nodes[i]);
            bases += graph.get_length(step.junction.back());
        }
        step.crossed.push_back(crossing->record_key);
        step.crossed_nodes.insert(step.crossed_nodes.end(), crossing->inside.begin(), crossing->inside.end());
        if (bases > max_bases) {
            break;
        }
        vector<handle_t> onwards;
        size_t more = 0;
        reached = walk_to_next_site(graph, step.junction.back(), max_bases - bases, starts_site,
                                    onwards, more);
        step.junction.insert(step.junction.end(), onwards.begin() + 1, onwards.end());
        bases += more - graph.get_length(onwards.front());
    }
    return step;
}

optional<SiteRun> chain_run(const HandleGraph& graph, const vector<handle_t>& ends,
                            const unordered_map<handle_t, size_t>& starts,
                            const unordered_set<handle_t>& uncalled,
                            const vector<size_t>& selected, const unordered_set<nid_t>& window,
                            size_t max_bases, SpanRefusal& refusal, const CrossUncalled& cross) {
    const unordered_set<size_t> wanted(selected.begin(), selected.end());
    // From each selected site, the sites passed up to the next selected one, that one last, and
    // the junctions before each.
    unordered_map<size_t, SiteRun> onward;
    unordered_set<size_t> followed;
    bool stopped_uncalled = false;
    for (const size_t from : selected) {
        SiteRun hops;
        size_t at = from;
        while (hops.members.size() <= starts.size()) {
            ChainStep step = next_on_chain(graph, ends[at], at, starts, uncalled, max_bases, cross);
            vector<handle_t>& nodes = step.junction;
            if (!step.next) {
                stopped_uncalled = stopped_uncalled || uncalled.contains(nodes.back());
                break;
            }
            const size_t found = *step.next;
            if (!window.contains(graph.get_id(nodes.back()))) {
                break;
            }
            hops.junctions.push_back(std::move(nodes));
            hops.members.push_back(found);
            hops.crossed.insert(hops.crossed.end(), step.crossed.begin(), step.crossed.end());
            hops.crossed_nodes.insert(hops.crossed_nodes.end(), step.crossed_nodes.begin(),
                                      step.crossed_nodes.end());
            if (wanted.contains(found)) {
                followed.insert(found);
                onward[from] = std::move(hops);
                break;
            }
            at = found;
        }
    }
    // The run starts at the one selected site no other is followed by, and goes on until every
    // selected site is in it.
    vector<size_t> heads;
    for (const size_t site : selected) {
        if (!followed.contains(site)) {
            heads.push_back(site);
        }
    }
    SiteRun run;
    if (heads.size() == 1) {
        run.members.push_back(heads.front());
        size_t reached = 1;
        for (auto next = onward.find(heads.front()); next != onward.end();
             next = onward.find(run.members.back())) {
            run.members.insert(run.members.end(), next->second.members.begin(),
                               next->second.members.end());
            run.junctions.insert(run.junctions.end(), next->second.junctions.begin(),
                                 next->second.junctions.end());
            run.crossed.insert(run.crossed.end(), next->second.crossed.begin(),
                               next->second.crossed.end());
            run.crossed_nodes.insert(run.crossed_nodes.end(), next->second.crossed_nodes.begin(),
                                     next->second.crossed_nodes.end());
            if (++reached > selected.size()) {
                break;
            }
        }
        if (reached == selected.size()) {
            return run;
        }
    }
    refusal = stopped_uncalled ? SpanRefusal::uncalled : SpanRefusal::chain;
    return std::nullopt;
}

AssemblyProposer::Selection::Selection() = default;
AssemblyProposer::Selection::Selection(Selection&&) noexcept = default;
AssemblyProposer::Selection& AssemblyProposer::Selection::operator=(Selection&&) noexcept = default;
AssemblyProposer::Selection::~Selection() = default;

static string file_safe(const string& name);

/// Return the index in `selected` of the first site of the unit named `name` (its first site's id
/// made safe for a file name), where `root` gives each selected site's unit, or nothing where no
/// unit has that name. Where two units have the name, return the later one.
static optional<size_t> unit_named(std::string_view name, const vector<StagedSite*>& sites,
                                   const vector<size_t>& selected,
                                   const function<size_t(size_t)>& root) {
    optional<size_t> found;
    for (size_t k = 0; k < selected.size(); ++k) {
        if (root(k) == k && file_safe(sites[selected[k]]->id) == name) {
            found = k;
        }
    }
    return found;
}

AssemblyProposer::Selection AssemblyProposer::select(const Parts& parts,
                                                     const AlleleSplicer& splicer,
                                                     const vector<StagedSite*>& top_level,
                                                     const vector<StagedSite*>& sites,
                                                     const vector<RepeatRun>& repeats) {
    counted = AssemblyCounts();
    counted.sites = sites.size();
    Selection selection;
    if (sites.empty()) {
        return selection;
    }
    selection.held = std::make_unique<Selected>();
    selection.held->splicer = &splicer;
    const PathPositionHandleGraph& graph = *parts.graph;
    StrandWalks& walks = selection.held->walks;
    for (const StagedSite* site : top_level) {
        walks.entered[parts.sites->get_site_start(site->net)] = {site, false};
        walks.entered[graph.flip(parts.sites->get_site_end(site->net))] = {site, true};
    }
    unordered_map<handle_t, const StagedSite*> by_start;
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (site.placement.level == 0 && !parts.sites->is_edit(site.net)) {
            by_start.emplace(parts.sites->get_site_start(site.net), &site);
        }
        if (!site.dropped && site.placement.level == 0 && parts.sites->is_edit(site.net)
            && !site.alleles.walks.empty()
            && parts.phase_table->rendered(site.record_key) != nullptr) {
            for (const handle_t& node : site.alleles.walks.front()) {
                walks.edits_on[graph.get_id(node)].push_back(&site);
            }
        }
    });
    walks.cross = crossing_of(graph, *parts.sites, by_start);
    // Select the sites, and find their windows. A site's share and each strand's window do not
    // depend on another's, so they are found on threads: first each site's share, and then each
    // strand's window of each site selected, those of the sites whose shares took longest first,
    // since a site over many megabases takes a minute or more for each strand. The selected sites
    // are then taken in their order.
    vector<char> chosen(sites.size(), 0);
    unordered_map<const StagedSite*, size_t> run_of_site;
    unordered_set<const StagedSite*> run_members;
    for (size_t r = 0; r < repeats.size(); ++r) {
        for (const StagedSite* site : repeats[r].sites) {
            run_of_site.emplace(site, r);
        }
        run_members.insert(repeats[r].members.begin(), repeats[r].members.end());
    }
    vector<double> took(sites.size(), 0.0);
    vector<SiteShares> said(sites.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < sites.size(); ++i) {
        const auto started = std::chrono::steady_clock::now();
        said[i] = share_at(parts, splicer, *sites[i]);
        chosen[i] = said[i].share() >= min_share || run_members.contains(sites[i]);
        took[i] = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    }
    // Each site whose reads come near selecting it, with what they say.
    for (size_t i = 0; i < sites.size(); ++i) {
        const SiteShares& one = said[i];
        if (std::max({one.share(), one.indels[0], one.indels[1]}) < min_share / 2) {
            continue;
        }
        std::ostringstream line;
        line << std::fixed << std::setprecision(3) << "[vg call] assembly: site " << sites[i]->id
             << " reads " << one.reads[0] << "," << one.reads[1] << " large-indel share "
             << one.indels[0] << "," << one.indels[1] << " with departures " << one.shares[0]
             << "," << one.shares[1] << (chosen[i] ? ": selected" : ": not selected");
        cerr << line.str() << endl;
    }
    vector<pair<size_t, int>> strands;
    for (size_t i = 0; i < sites.size(); ++i) {
        if (chosen[i]) {
            strands.emplace_back(i, 0);
            strands.emplace_back(i, 1);
        }
    }
    std::ranges::stable_sort(strands, std::greater<>(),
                             [&](const pair<size_t, int>& one) { return took[one.first]; });
    vector<array<optional<Window>, 2>> site_windows(sites.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t k = 0; k < strands.size(); ++k) {
        const auto [i, strand] = strands[k];
        site_windows[i][strand] = window_of(parts, splicer, walks, *sites[i], strand);
    }
    vector<unordered_set<nid_t>> site_nodes(sites.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < sites.size(); ++i) {
        for (int strand = 0; strand < 2; ++strand) {
            if (site_windows[i][strand]) {
                site_nodes[i].insert(site_windows[i][strand]->nodes.begin(),
                                     site_windows[i][strand]->nodes.end());
            }
        }
    }
    vector<size_t> selected;
    vector<array<optional<Window>, 2>> windows;
    vector<unordered_set<nid_t>> window_nodes;
    for (size_t i = 0; i < sites.size(); ++i) {
        if (site_nodes[i].empty()) {
            continue;
        }
        selected.push_back(i);
        windows.push_back(std::move(site_windows[i]));
        window_nodes.push_back(std::move(site_nodes[i]));
    }
    counted.selected = selected.size();
    // The units, each named by its first site.
    vector<char> in_run(selected.size(), 0);
    vector<optional<size_t>> runs_of(selected.size());
    vector<char> keeps_ends(selected.size(), 0);
    vector<vector<pair<nid_t, nid_t>>> ranges_of(selected.size());
    for (size_t k = 0; k < selected.size(); ++k) {
        const auto run = run_of_site.find(sites[selected[k]]);
        if (run != run_of_site.end()) {
            in_run[k] = 1;
            runs_of[k] = run->second;
            keeps_ends[k] = !repeats[run->second].divergent;
        }
        ranges_of[k] = id_ranges(window_nodes[k]);
    }
    vector<size_t> unit_of = join_sites(runs_of, keeps_ends, ranges_of);
    std::function<size_t(size_t)> root = [&](size_t x) {
        return unit_of[x] == x ? x : unit_of[x] = root(unit_of[x]);
    };
    // Make the units of the selected sites `x` and `y` one, named by the lower of their roots.
    auto join = [&](size_t x, size_t y) {
        const size_t a = root(x);
        const size_t b = root(y);
        if (a != b) {
            unit_of[std::max(a, b)] = std::min(a, b);
        }
    };
    vector<size_t> pooled_sites;
    if (options.pool_near) {
        pooled_sites = pool_together(parts, sites, selected, windows, root, join, in_run);
    }
    vector<char> pooled(selected.size(), 0);
    for (const size_t k : pooled_sites) {
        pooled[root(k)] = 1;
    }
    map<size_t, Unit>& units = selection.held->units;
    unordered_map<const StagedSite*, size_t> top_index;
    for (size_t t = 0; t < top_level.size(); ++t) {
        top_index[top_level[t]] = t;
    }
    for (size_t k = 0; k < selected.size(); ++k) {
        Unit& unit = units[root(k)];
        unit.pooled = pooled[root(k)];
        unit.repeat = unit.repeat || in_run[k];
        unit.divergent = unit.divergent
                         || (in_run[k] && repeats[run_of_site.at(sites[selected[k]])].divergent);
        unit.members.push_back(selected[k]);
        unit.top_members.push_back(top_index.at(sites[selected[k]]));
        unit.windows.push_back(std::move(windows[k]));
    }
    counted.units = units.size();
    index_chains(parts, top_level, *selection.held);
    find_spans(parts, splicer, *selection.held);
    if (!options.pool_near) {
        find_pools(parts, sites, *selection.held);
    }
    return selection;
}

vector<RepeatRun> AssemblyProposer::repeat_runs(
        const Parts& parts, const AlleleSplicer& splicer,
        const vector<StagedSite*>& top_level) const {
    const RepeatUnitOptions& rule = options.repeat_units;
    const PathPositionHandleGraph& graph = *parts.graph;
    auto for_each_walk = [&](const StagedSite& site, const function<void(const Traversal&)>& visit) {
        for (int strand = 0; strand < 2; ++strand) {
            Traversal walk;
            StepSequences steps;
            if (splicer.strand_walk(site, strand, walk, steps) && walk.size() >= 2) {
                visit(walk);
            }
        }
    };
    // The next site of each site's chain, across the junction between them and any site with no
    // call that the strands are written across.
    unordered_map<handle_t, size_t> starts;
    for (size_t t = 0; t < top_level.size(); ++t) {
        starts[parts.sites->get_site_start(top_level[t]->net)] = t;
    }
    unordered_set<handle_t> uncalled;
    unordered_map<handle_t, const StagedSite*> uncalled_sites;
    parts.staged_sites->for_each([&](const StagedSite& site) {
        if (site.placement.level == 0 && !parts.sites->is_edit(site.net)) {
            const handle_t start = parts.sites->get_site_start(site.net);
            if (!starts.contains(start)) {
                uncalled.insert(start);
                uncalled_sites.emplace(start, &site);
            }
        }
    });
    const CrossUncalled cross = crossing_of(graph, *parts.sites, uncalled_sites);
    auto step_from = [&](size_t t) {
        return next_on_chain(graph, parts.sites->get_site_end(top_level[t]->net), t, starts,
                             uncalled, flank_bases, cross);
    };
    // The bases of each site's called walks, the mean of the strands', without its end bound, and
    // whether a strand has a walk across it; and with them those of the junction after it, without
    // the next site's start bound, so that each base of the strands is counted once.
    vector<double> lengths(top_level.size(), 0.0);
    vector<char> walked(top_level.size(), 0);
    vector<size_t> next(top_level.size(), SIZE_MAX);
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t t = 0; t < top_level.size(); ++t) {
        size_t walks = 0;
        for_each_walk(*top_level[t], [&](const Traversal& walk) {
            ++walks;
            for (size_t i = 0; i + 1 < walk.size(); ++i) {
                lengths[t] += (double)graph.get_length(walk[i]);
            }
        });
        lengths[t] /= (double)std::max<size_t>(walks, 1);
        walked[t] = walks > 0;
        const ChainStep step = step_from(t);
        if (step.next) {
            next[t] = *step.next;
            for (size_t i = 0; i + 1 < step.junction.size(); ++i) {
                lengths[t] += (double)graph.get_length(step.junction[i]);
            }
        }
    }
    vector<char> followed(top_level.size(), 0);
    for (const size_t t : next) {
        if (t != SIZE_MAX) {
            followed[t] = 1;
        }
    }
    // Each chain's sites in blocks of `block_bases` bases or a little more, or of one long site.
    constexpr double block_bases = 10'000;
    // The nodes whose reads are fetched at once have about this many bases.
    constexpr double fetch_bases = 1'000'000;
    struct Chain {
        vector<size_t> sites;
        /// The place in `sites` where each block starts, and the end.
        vector<size_t> starts;
        vector<ChainBlock> blocks;
        /// The same blocks, as the reads that differ from the graph are counted.
        vector<DivergentBlock> divergent;
    };
    vector<Chain> chains;
    for (size_t t = 0; t < top_level.size(); ++t) {
        if (followed[t]) {
            continue;
        }
        Chain chain;
        double bases = 0.0;
        for (size_t at = t; at != SIZE_MAX; at = next[at]) {
            bases += lengths[at];
            chain.sites.push_back(at);
        }
        if (bases < 2 * rule.window) {
            continue;
        }
        for (size_t s = 0; s < chain.sites.size(); ++s) {
            const double length = lengths[chain.sites[s]];
            if (chain.blocks.empty() || chain.blocks.back().length >= block_bases
                || (length >= block_bases && chain.blocks.back().length > 0.0)) {
                chain.starts.push_back(s);
                chain.blocks.emplace_back();
            }
            chain.blocks.back().length += length;
        }
        chain.starts.push_back(chain.sites.size());
        for (const ChainBlock& block : chain.blocks) {
            chain.divergent.push_back({.length = block.length});
        }
        chains.push_back(std::move(chain));
    }
    // The block of each node of the called walks and junctions of the blocks `from` to before `to`:
    // the first it is in.
    auto nodes_of = [&](const Chain& chain, size_t from, size_t to) {
        unordered_map<nid_t, size_t> block_of;
        for (size_t b = from; b < to; ++b) {
            for (size_t s = chain.starts[b]; s < chain.starts[b + 1]; ++s) {
                for_each_walk(*top_level[chain.sites[s]], [&](const Traversal& walk) {
                    for (size_t i = 0; i + 1 < walk.size(); ++i) {
                        block_of.emplace(graph.get_id(walk[i]), b);
                    }
                });
                if (next[chain.sites[s]] != SIZE_MAX) {
                    const ChainStep step = step_from(chain.sites[s]);
                    for (size_t i = 0; i + 1 < step.junction.size(); ++i) {
                        block_of.emplace(graph.get_id(step.junction[i]), b);
                    }
                }
            }
        }
        return block_of;
    };
    auto ranges_of = [](const unordered_map<nid_t, size_t>& block_of) {
        unordered_set<nid_t> ids;
        for (const auto& [id, block] : block_of) {
            ids.insert(id);
        }
        return id_ranges(ids);
    };
    // Every primary record's bases on each block, those below the mapping quality floor too, which a
    // repeat's reads often are; and which stretch of each read is on each block by a primary record
    // of uncertain placement, and by a secondary one.
    vector<vector<ReadOnBlock>> parts_of(chains.size());
    vector<std::tuple<size_t, size_t, size_t>> fetches;
    for (size_t c = 0; c < chains.size(); ++c) {
        const vector<ChainBlock>& blocks = chains[c].blocks;
        for (size_t from = 0; from < blocks.size();) {
            size_t to = from;
            for (double bases = 0.0; to < blocks.size() && bases < fetch_bases; ++to) {
                bases += blocks[to].length;
            }
            fetches.emplace_back(c, from, to);
            from = to;
        }
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t f = 0; f < fetches.size(); ++f) {
        const auto [c, from, to] = fetches[f];
        const unordered_map<nid_t, size_t> block_of = nodes_of(chains[c], from, to);
        const vector<pair<nid_t, nid_t>> ranges = ranges_of(block_of);
        vector<ChainBlock>& blocks = chains[c].blocks;
        vector<ReadOnBlock> found;
        auto count = [&](const Alignment& aln, bool secondary) {
            const bool uncertain = !secondary && aln.mapping_quality() < rule.certain_mapq;
            // The record's part on each block, the last one it was on first.
            const size_t first = found.size();
            // A primary record's aligned bases on each block, and how many are substitutions.
            struct Compared {
                size_t block;
                size_t aligned = 0;
                size_t substituted = 0;
            };
            vector<Compared> compared;
            size_t at = 0;
            for (const Mapping& mapping : aln.path().mapping()) {
                const size_t from = at;
                at += mapping_to_length(mapping);
                const auto on = block_of.find(mapping.position().node_id());
                if (on == block_of.end()) {
                    continue;
                }
                if (!secondary && options.divergent_units.share > 0.0) {
                    auto one = std::ranges::find(compared, on->second, &Compared::block);
                    if (one == compared.end()) {
                        one = compared.insert(compared.end(), Compared{on->second});
                    }
                    for (const Edit& edit : mapping.edit()) {
                        if (edit.from_length() == edit.to_length()) {
                            one->aligned += edit.from_length();
                            one->substituted += edit.sequence().empty() ? 0 : edit.from_length();
                        }
                    }
                }
                if (!secondary) {
                    const double bases = (double)mapping_from_length(mapping);
                    blocks[on->second].primary += bases;
                    blocks[on->second].uncertain += uncertain ? bases : 0.0;
                }
                if (!secondary && !uncertain) {
                    continue;
                }
                const auto part = std::find_if(found.begin() + first, found.end(), [&](const auto& one) {
                    return one.block == on->second;
                });
                if (part == found.end()) {
                    found.push_back(ReadOnBlock{std::hash<string>()(aln.name()), on->second, from, at,
                                                secondary});
                } else {
                    part->to = at;
                }
            }
            if (!compared.empty()) {
                const double expected = expected_error(aln.quality());
                for (const Compared& one : compared) {
                    judge_read(chains[c].divergent[one.block], one.aligned, one.substituted, expected,
                               options.divergent_units);
                }
            }
        };
        auto primary = [&](const SiteRead& read) { count(*read.aln, false); };
        parts.read_source->for_each_read_uncounted(ranges, primary);
        parts.read_source->for_each_read_below_floor(ranges, primary);
        parts.read_source->for_each_secondary(ranges, [&](const Alignment& aln) { count(aln, true); });
#pragma omp critical (repeat_runs)
        parts_of[c].insert(parts_of[c].end(), found.begin(), found.end());
    }
    vector<RepeatRun> found;
    for (size_t c = 0; c < chains.size(); ++c) {
        const Chain& chain = chains[c];
        const BlockLinks links = block_links(std::move(parts_of[c]), chain.blocks.size());
        vector<std::tuple<size_t, size_t, bool>> units;
        const vector<pair<size_t, size_t>> of_repeats = repeat_units(chain.blocks, links, rule);
        for (const auto& [first, last] : of_repeats) {
            units.emplace_back(first, last, false);
        }
        for (const auto& [first, last] :
             apart_from(divergent_units(chain.divergent, options.divergent_units), of_repeats)) {
            units.emplace_back(first, last, true);
        }
        for (const auto& [first, last, divergent] : units) {
            // The first and the last site that a strand crosses, and between them each site that
            // the next one is more than half a flank of bases after the one taken before it.
            RepeatRun run;
            run.divergent = divergent;
            vector<StagedSite*>& members = run.members;
            double bases = 0.0;
            size_t before = SIZE_MAX;
            double since = 0.0;
            for (size_t s = chain.starts[first]; s < chain.starts[last + 1]; ++s) {
                const size_t t = chain.sites[s];
                run.sites.insert(top_level[t]);
                bases += lengths[t];
                if (!walked[t]) {
                    since += lengths[t];
                    continue;
                }
                if (before == SIZE_MAX) {
                    members.push_back(top_level[t]);
                    since = lengths[t];
                } else {
                    if (since > (double)flank_bases / 2 && members.back() != top_level[before]) {
                        members.push_back(top_level[before]);
                        since = lengths[before];
                    }
                    since += lengths[t];
                }
                before = t;
            }
            if (before == SIZE_MAX) {
                continue;
            }
            if (members.back() != top_level[before]) {
                members.push_back(top_level[before]);
            }
            std::ostringstream line;
            line << "[vg call] assembly: " << (divergent ? "divergent" : "repeat") << " unit "
                 << members.front()->id << ".." << members.back()->id << " bases " << (size_t)bases;
            if (divergent) {
                line << std::fixed << std::setprecision(2) << "; share of divergent reads and bases by block";
                for (size_t b = first; b <= last; ++b) {
                    line << ' ' << chain.divergent[b].share() << '/' << (size_t)chain.divergent[b].length;
                }
            }
            cerr << line.str() << endl;
            found.push_back(std::move(run));
        }
    }
    return found;
}

void AssemblyProposer::index_chains(const Parts& parts, const vector<StagedSite*>& top_level,
                                    Selected& selected) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    selected.top_level = top_level;
    for (size_t t = 0; t < top_level.size(); ++t) {
        selected.starts_of.push_back(parts.sites->get_site_start(top_level[t]->net));
        selected.ends_of.push_back(parts.sites->get_site_end(top_level[t]->net));
        selected.starts[selected.starts_of.back()] = t;
        selected.flipped_ends[graph.flip(selected.ends_of.back())] = t;
    }
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (parts.sites->is_edit(site.net)) {
            if (!site.dropped && !site.alleles.walks.empty()) {
                for (const handle_t& node : site.alleles.walks.front()) {
                    selected.edits_on[graph.get_id(node)].push_back(&site);
                }
            }
        } else if (site.placement.level == 0) {
            const handle_t start = parts.sites->get_site_start(site.net);
            if (!selected.starts.contains(start)) {
                selected.uncalled.insert(start);
                selected.uncalled_sites.emplace(start, &site);
            }
        }
    });
    for (const auto& [first, unit] : selected.units) {
        for (const size_t t : unit.top_members) {
            for (const handle_t& bound : {selected.starts_of[t], selected.ends_of[t]}) {
                selected.selected_bounds[graph.get_id(bound)].push_back(t);
            }
        }
    }
}

optional<SiteRun> run_of(const HandleGraph& graph, const PhaseTable& phases,
                         const vector<StagedSite*>& top_level, const vector<handle_t>& ends,
                         const unordered_map<handle_t, size_t>& starts,
                         const unordered_set<handle_t>& uncalled, const vector<size_t>& selected,
                         const unordered_set<nid_t>& window, size_t max_bases,
                         const unordered_set<size_t>& claimed, SpanRefusal& refusal,
                         const CrossUncalled& cross) {
    optional<SiteRun> run = chain_run(graph, ends, starts, uncalled, selected, window, max_bases,
                                      refusal, cross);
    if (!run) {
        return std::nullopt;
    }
    if (std::ranges::any_of(run->members, [&](size_t t) { return claimed.contains(t); })) {
        refusal = SpanRefusal::claimed;
        return std::nullopt;
    }
    bool alike = placed_alike(top_level, *run);
    for (size_t m = 1; alike && m < run->members.size(); ++m) {
        alike = same_phase(phases, *top_level[run->members[m - 1]], *top_level[run->members[m]]);
    }
    if (!alike) {
        refusal = SpanRefusal::phase;
        return std::nullopt;
    }
    return run;
}

array<vector<BoundCandidate>, 2> bound_candidates(
        const HandleGraph& graph, const vector<handle_t>& starts_of, const vector<handle_t>& ends_of,
        const unordered_map<handle_t, size_t>& starts,
        const unordered_map<handle_t, size_t>& flipped_ends, size_t head, size_t tail,
        size_t max_bases, const function<bool(const handle_t&)>& stops,
        const function<optional<ScaffoldBoundPair>(int, const handle_t&)>& position,
        size_t& stopped, bool pass_over) {
    array<vector<BoundCandidate>, 2> found;
    for (int side = 0; side < 2; ++side) {
        // After the run the chain is read forwards, from end bound to start bound; before it,
        // backwards, from start bound to end bound.
        const unordered_map<handle_t, size_t>& next_of = side == 1 ? starts : flipped_ends;
        size_t at = side == 1 ? tail : head;
        // The bases of the junctions since the last place, which no strand's guide has fewer of.
        size_t passed = 0;
        for (size_t hops = 0; hops < starts_of.size() && passed <= max_bases; ++hops) {
            const handle_t from = side == 1 ? ends_of[at] : graph.flip(starts_of[at]);
            vector<handle_t> nodes;
            size_t bases = 0;
            size_t next = at;
            const bool reached = walk_to_next_site(
                graph, from, max_bases,
                [&](const handle_t& node) {
                    const auto found_site = next_of.find(node);
                    if (found_site == next_of.end() || found_site->second == at) {
                        return false;
                    }
                    next = found_site->second;
                    return true;
                },
                nodes, bases);
            if (!reached) {
                break;
            }
            const handle_t bound = side == 1 ? ends_of[next] : starts_of[next];
            if (stops(bound)) {
                ++stopped;
                break;
            }
            const optional<ScaffoldBoundPair> pair = position(side, bound);
            if (!pair && !pass_over) {
                break;
            }
            passed = pair ? 0 : passed + bases;
            if (pair) {
                found[side].push_back(BoundCandidate{next, *pair});
            }
            at = next;
        }
    }
    return found;
}

void AssemblyProposer::find_spans(const Parts& parts, const AlleleSplicer& splicer,
                                  Selected& selected) {
    if (std::ranges::none_of(selected.units, [](const auto& unit) {
            return unit.second.members.size() > 1 || unit.second.repeat;
        })) {
        return;
    }
    const PathPositionHandleGraph& graph = *parts.graph;
    // Each unit of several sites is walked on its own thread, as nothing it reads changes, the
    // biggest windows first, since a run over many megabases takes the longest; why each one is
    // refused is counted afterwards, in the order of the units.
    vector<Unit*> several;
    for (auto& [first, unit] : selected.units) {
        if ((unit.members.size() > 1 || unit.repeat) && !unit.pooled) {
            several.push_back(&unit);
        }
    }
    vector<size_t> window_size(several.size(), 0);
    for (size_t s = 0; s < several.size(); ++s) {
        for (const array<optional<Window>, 2>& both : several[s]->windows) {
            for (const optional<Window>& strand : both) {
                window_size[s] += strand ? strand->nodes.size() : 0;
            }
        }
    }
    vector<size_t> walk_order(several.size());
    std::iota(walk_order.begin(), walk_order.end(), 0);
    std::ranges::stable_sort(walk_order, std::greater<>(),
                             [&](size_t s) { return window_size[s]; });
    vector<optional<SpanRefusal>> refused(several.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t w = 0; w < walk_order.size(); ++w) {
        const size_t s = walk_order[w];
        Unit& unit = *several[s];
        auto refuse = [&](SpanRefusal why) { refused[s] = why; };
        unordered_set<nid_t> window;
        for (const array<optional<Window>, 2>& both : unit.windows) {
            for (const optional<Window>& strand : both) {
                if (strand) {
                    window.insert(strand->nodes.begin(), strand->nodes.end());
                }
            }
        }
        SpanRefusal why = SpanRefusal::chain;
        const optional<SiteRun> run =
            run_of(graph, *parts.phase_table, selected.top_level, selected.ends_of,
                   selected.starts, selected.uncalled, unit.top_members, window, flank_bases, {},
                   why, crossing_of(graph, *parts.sites, selected.uncalled_sites));
        if (!run) {
            refuse(why);
            continue;
        }
        auto position = [&](size_t t) {
            return (size_t)(std::ranges::find(unit.top_members, t) - unit.top_members.begin());
        };
        vector<const array<optional<Window>, 2>*> windows;
        for (const array<optional<Window>, 2>& both : unit.windows) {
            windows.push_back(&both);
        }
        unique_ptr<Span> span = make_span(parts, splicer, selected, *run,
                                          unit.windows[position(run->members.front())],
                                          unit.windows[position(run->members.back())], windows);
        if (!span) {
            refuse(SpanRefusal::walk);
            continue;
        }
        unit.span = std::move(span);
    }
    counted.several += several.size();
    for (const optional<SpanRefusal>& why : refused) {
        if (why) {
            ++counted.apart[(size_t)*why];
        }
    }
}

unique_ptr<AssemblyProposer::Span> AssemblyProposer::make_span(
        const Parts& parts, const AlleleSplicer& splicer, const Selected& selected,
        const SiteRun& run, const array<optional<Window>, 2>& head_windows,
        const array<optional<Window>, 2>& tail_windows,
        const vector<const array<optional<Window>, 2>*>& windows) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    auto span = std::make_unique<Span>();
    span->run = run;
    for (const size_t t : run.members) {
        span->sites.push_back(selected.top_level[t]);
    }
    const StagedSite& head = *span->sites.front();
    const StagedSite& tail = *span->sites.back();
    bool walked = graph.has_path(head.reference.path_name);
    for (int strand = 0; strand < 2 && walked; ++strand) {
        const size_t crossing = std::ranges::count_if(windows, [&](const auto* both) {
            return (*both)[strand].has_value();
        });
        if (crossing == 0) {
            continue;
        }
        walked = crossing == windows.size();
        // The strand's walk across the run: its walk across each site, with the junctions.
        Traversal expected;
        for (size_t m = 0; walked && m < run.members.size(); ++m) {
            Traversal walk;
            StepSequences steps;
            walked = splicer.strand_walk(*span->sites[m], strand, walk, steps)
                     && walk.size() >= 2;
            if (m > 0) {
                expected.insert(expected.end(), run.junctions[m - 1].begin() + 1,
                                run.junctions[m - 1].end());
            }
            expected.insert(expected.end(), walk.begin() + (m > 0 ? 1 : 0), walk.end());
        }
        if (!walked) {
            break;
        }
        // The window across the run: the first site's, its walk followed to the last site's
        // end bound with the strand's bases, and the last site's flank after it.
        Window across = *head_windows[strand];
        walked = across.walk.size() <= expected.size()
                 && std::equal(across.walk.begin(), across.walk.end(), expected.begin());
        size_t next = across.walk.size();
        // The bases of the steps between the run's bounds, so far: all but the first.
        int64_t spelled = 0;
        for (size_t i = 1; i < across.steps.size(); ++i) {
            spelled += (int64_t)across.steps[i].size();
        }
        UncalledNotes notes(selected.walks.cross, [&]() { return spelled; });
        walk_on(graph, splicer, selected.walks.entered, selected.walks.edits_on, across.walk.back(), strand,
                &head, [&](handle_t node, const string& bases) {
                    if (!walked || next >= expected.size() || node != expected[next]) {
                        walked = false;
                        return false;
                    }
                    notes.at(node);
                    across.walk.push_back(node);
                    across.steps.push_back(bases);
                    spelled += (int64_t)bases.size();
                    return ++next < expected.size();
                }, nullptr, [&](const handle_t& node) { return notes.enter(node); });
        walked = walked && next == expected.size();
        if (!walked) {
            break;
        }
        const Window& last = *tail_windows[strand];
        across.after = last.after;
        across.end_bound = last.end_bound;
        across.guide_after = last.guide_after;
        across.path_ends = last.path_ends;
        across.end_starts = last.end_starts;
        across.uncalled = std::move(notes.found);
        across.uncalled_after = last.uncalled_after;
        // Its nodes are those of every site's window and of the walk, each once.
        unordered_set<nid_t> seen;
        vector<nid_t> nodes;
        vector<nid_t> near;
        auto add = [&](vector<nid_t>& into, nid_t id) {
            if (seen.insert(id).second) {
                into.push_back(id);
            }
        };
        for (const array<optional<Window>, 2>* both : windows) {
            for (const nid_t id : (*both)[strand]->nodes) {
                add(nodes, id);
            }
        }
        for (const handle_t& node : across.walk) {
            add(nodes, graph.get_id(node));
        }
        // A read of a site with no call may be on any walk of it.
        for (const nid_t id : run.crossed_nodes) {
            add(nodes, id);
        }
        seen.clear();
        for (const array<optional<Window>, 2>* both : windows) {
            for (const nid_t id : (*both)[strand]->near) {
                add(near, id);
            }
        }
        for (const handle_t& node : across.walk) {
            add(near, graph.get_id(node));
        }
        for (const nid_t id : run.crossed_nodes) {
            add(near, id);
        }
        across.nodes = std::move(nodes);
        across.near = std::move(near);
        span->windows[strand] = std::move(across);
    }
    if (!walked || (!span->windows[0] && !span->windows[1])) {
        return nullptr;
    }
    // The reference allele of the run's site, by which its records are placed, has what the reference path
    // has between the members, which need not be how the strands are taken across a site with no call.
    if (!run.crossed.empty()) {
        const path_handle_t path = graph.get_path_handle(head.reference.path_name);
        size_t bases[2] = {0, 0};
        for (const vector<handle_t>& junction : run.junctions) {
            optional<vector<handle_t>> on_path = path_between(graph, path, junction.front(), junction.back(),
                                                               flank_bases);
            if (!on_path) {
                return nullptr;
            }
            for (const handle_t& node : junction) {
                bases[0] += graph.get_length(node);
            }
            for (const handle_t& node : *on_path) {
                bases[1] += graph.get_length(node);
            }
            span->run.reference_junctions.push_back(std::move(*on_path));
        }
        if (options.report) {
            std::ostringstream line;
            line << "[vg call] assembly: run " << head.id << ".." << tail.id << " crosses " << run.crossed.size()
                 << " sites with no call: " << bases[0] << " bases between its members on the strands, "
                 << bases[1] << " on the reference\n";
#pragma omp critical(cerr)
            cerr << line.str();
        }
    }
    // A change called at an edit site between two sites is in the strands' bases across the
    // run where the site has a phase, which says which strand carries it. One with no phase
    // does not keep the sites apart: it is counted, and removed with the run.
    edits_between(graph, *parts.phase_table, selected.edits_on, span->run, span->edits_between,
                  &span->unphased_edits);
    // The sites with no call that the junctions cross are removed with the run too.
    span->edits_between.insert(span->edits_between.end(), run.crossed.begin(), run.crossed.end());
    span->label = head.id + ".." + tail.id;
    return span;
}

/// Run `work` on `count` threads at once, and return once each has returned. The threads are
/// made once and kept until the process ends. A thread that runs OpenMP code is an OpenMP root,
/// and when it ends libomp frees the memory of the tasks it made, though threads of its teams
/// that ran those tasks still list that memory as theirs to give back, and give it back on a
/// later task: so a thread of the scheduler must not end.
static void run_on_kept_threads(size_t count, const function<void()>& work) {
    struct Kept {
        std::mutex guard;
        std::condition_variable changed;
        const function<void()>* work = nullptr;
        size_t to_start = 0;
        size_t running = 0;
        size_t made = 0;
    };
    // Never destroyed, since its threads wait on it until the process ends.
    static Kept* const kept = new Kept();
    static std::mutex one_call;
    std::scoped_lock one_at_a_time(one_call);
    std::unique_lock<std::mutex> lock(kept->guard);
    for (; kept->made < count; ++kept->made) {
        std::thread([]() {
            std::unique_lock<std::mutex> waiting(kept->guard);
            while (true) {
                kept->changed.wait(waiting, []() { return kept->to_start > 0; });
                --kept->to_start;
                const function<void()>& given = *kept->work;
                waiting.unlock();
                given();
                waiting.lock();
                --kept->running;
                kept->changed.notify_all();
            }
        }).detach();
    }
    kept->work = &work;
    kept->to_start = count;
    kept->running = count;
    kept->changed.notify_all();
    kept->changed.wait(lock, []() { return kept->running == 0; });
}

/// Return the report line on a run of an assembly that `job` starts, of the unit named
/// `unit_name` with `footprint`.
static string assembly_start_line(const string& unit_name, const AssemblyJobDispatcher::Job& job,
                                  const WindowFootprint& footprint) {
    const bool moved = job.kind == AssemblyJobDispatcher::Job::Kind::move_to_lane;
    std::ostringstream line;
    line << "[vg call] assembly unit " << unit_name
         << (moved ? ": moved to the lane, on " : ": assembled on ") << job.threads << " threads";
    if (moved) {
        line << ", its run off the lane stopped";
    } else if (job.lane) {
        line << ", in the lane";
    }
    if (job.short_run) {
        line << ", while a costlier assembly waits for threads";
    }
    line << " (reference span " << (size_t)footprint.span_bases << " bp, repeated "
         << footprint.repeats.repeated << " bp, high-copy " << footprint.repeats.high_copy << " bp)";
    return line.str();
}

WindowFootprint AssemblyProposer::footprint(const Parts& parts, const StagedSite& site,
                                            const Unit& unit) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    unordered_set<nid_t> nodes;
    auto add = [&nodes](const optional<Window>& strand) {
        if (strand) {
            nodes.insert(strand->nodes.begin(), strand->nodes.end());
        }
    };
    for (const array<optional<Window>, 2>& both : unit.windows) {
        std::ranges::for_each(both, add);
    }
    if (unit.span) {
        std::ranges::for_each(unit.span->windows, add);
    }
    WindowFootprint found;
    for (const nid_t id : nodes) {
        found.window_bases += (double)graph.get_length(graph.get_handle(id));
    }
    const string& path_name = site.reference.path_name;
    if (graph.has_path(path_name)) {
        const string bases = reference_stretch(graph, graph.get_path_handle(path_name), nodes);
        found.span_bases = (double)bases.size();
        found.repeats = RepeatContent::of(bases);
    }
    return found;
}

/**
 * The crew of worker threads that runs the jobs of one call of `propose()`, in the order and on the
 * threads that its dispatcher says.
 *
 * Each worker asks the dispatcher for a job, runs it with the lock let go, and then tells the
 * dispatcher that it ended. A finish hands its runs of giraffe to the crew's queue and helps run
 * them. It gives its threads back to the dispatcher as it first queues runs, and does not take them
 * back. A worker runs a queued run of giraffe, on threads the dispatcher lends, before it asks for a
 * job. Each unit's proposals and counts are kept apart and taken in the order of the units, whenever
 * each unit ended. The units' report lines on their reads are written in the order of the units once
 * all are written, and a finish writes its unit's other report lines as the unit ends.
 */
class AssemblyProposer::Crew {
public:
    /**
     * Make a crew for `proposer` that runs the jobs of `units`, the units of `selected` made from
     * `sites`, as `dispatcher` orders them. The units of one of `units` are assembled together: they
     * are one unit to the dispatcher, and the first of them holds their reads and their assembly. `build` makes each proposal's site. The genome size
     * given to each assembly is computed from `coverage`.
     */
    Crew(const AssemblyProposer& proposer, const Parts& parts, const vector<StagedSite*>& sites,
         const Selected& selected, const function<void(SiteProposals&)>& build,
         const vector<vector<Unit*>>& units, AssemblyJobDispatcher&& dispatcher, double coverage);

    /// Run every job on `workers` worker threads, and return once every unit is finished. The
    /// worker threads are made once and live until the process ends (`run_on_kept_threads`).
    void run(size_t workers);

    /// Add each unit's proposals to `proposed`, and what its jobs did to `counts`, in the order of
    /// the units.
    void take_results(vector<SiteProposals>& proposed, AssemblyCounts& counts);

private:
    using Job = AssemblyJobDispatcher::Job;
    using Order = AssemblyJobDispatcher::Order;

    /// What a job made: the bases of each assembly's reads, where it wrote a unit's reads, and the
    /// contigs, where it ran an assembly.
    struct JobResult {
        vector<double> read_bases;
        ReadAssembler::Contigs contigs;
    };

    /// What a unit's jobs made: its proposals, what its finish did, and its report lines on its
    /// reads.
    struct UnitResult {
        vector<SiteProposals> proposed;
        AssemblyCounts counts;
        string reads_report;
    };

    /// The stop flags of a running assembly: its first run's, and its copy's, where it moved to the
    /// lane.
    struct StopFlags {
        shared_ptr<std::atomic<bool>> first = make_shared<std::atomic<bool>>(false);
        shared_ptr<std::atomic<bool>> copy;
    };

    /// A run of giraffe that a finish handed out: the run, the threads it asks for, and the count of
    /// the finish's runs not yet ended.
    struct QueuedRun {
        RealignTask* task = nullptr;
        int threads = 0;
        size_t* left = nullptr;
    };

    /// Run queued runs of giraffe, and the jobs the dispatcher orders, until it says all are done.
    void work();

    /// Return the stop flag of the assembler run that `job` starts, or nothing for a job that runs
    /// no assembler. A move to the lane sets the stop flag of the assembly's first run. The lock is
    /// held.
    shared_ptr<std::atomic<bool>> stop_flag_for(const Job& job);

    /**
     * Run `job` with the lock let go, holding `held` of the threads besides the lane's. Its
     * assembler run, where it has one, stops once `stop` is true. A finish sets `held` to 0 as it
     * gives its threads back.
     *
     * @return The bases of the reads of the unit's assemblies, where the job wrote them, and the
     * run's contigs, where it ran an assembly.
     */
    JobResult run_job(const Job& job, int& held, const std::atomic<bool>* stop);

    /// Tell the dispatcher that `job` ended, and keep what it made, `made`: the bases of a unit's
    /// reads, or a run's contigs. The caller has given back the job's threads and holds the lock.
    /// Return the report lines to write once the lock is let go, if any.
    string job_ended(const Job& job, JobResult& made);

    /// Queue `tasks`, the runs of giraffe of a finish that holds `held` threads, give the finish's
    /// threads back to the dispatcher, and help run the queue until all of `tasks` have ended.
    /// TODO: the rest of the finish runs on its job's threads, which the dispatcher counts as free
    /// from then on. Should the finish take them back once its runs of giraffe end?
    void run_giraffe(vector<RealignTask>& tasks, int& held);

    /// Return whether the first queued run of giraffe can start: on the threads it asks for, or on
    /// fewer that are free, since giraffe aligns a read the same way on any number. The lock is
    /// held.
    bool giraffe_can_start() const;

    /// Run the first queued run of giraffe on this thread. The lock is held on entry and on return.
    void run_first_giraffe(std::unique_lock<std::mutex>& lock);

    const AssemblyProposer& proposer;
    const Parts& parts;
    const vector<StagedSite*>& sites;
    const Selected& selected;
    const function<void(SiteProposals&)>& build;
    /// The units, those assembled together as one, by their index among the dispatcher's.
    vector<vector<Unit*>> units;
    /// The dispatcher that says which job starts next, and on how many threads.
    AssemblyJobDispatcher dispatcher;
    /// The coverage that the genome size given to each assembly is computed from.
    const double coverage;
    /// What each unit's jobs made, by unit.
    vector<UnitResult> results;
    /// How many units' reads are written.
    size_t units_written = 0;
    /// How many assemblies the written units' reads make.
    size_t assemblies = 0;
    /// The stop flags of each running assembly, by unit and assembly.
    std::map<pair<size_t, int>, StopFlags> stop_flags;
    /// The runs of giraffe handed out, in the order they were handed out.
    std::deque<QueuedRun> queued;
    /// Held while the dispatcher, the queue, the stop flags, the counts of units written and of
    /// assemblies, or the units' report lines on their reads are used, and while the assemblies'
    /// contigs are set.
    std::mutex guard;
    /// Signalled when a job or a run of giraffe ends, runs of giraffe are queued, or the lane
    /// closes.
    std::condition_variable changed;
    /// Held while report lines are written, so that each unit's lines stay together.
    std::mutex reporting;
};

AssemblyProposer::Crew::Crew(const AssemblyProposer& proposer, const Parts& parts,
                             const vector<StagedSite*>& sites, const Selected& selected,
                             const function<void(SiteProposals&)>& build,
                             const vector<vector<Unit*>>& units, AssemblyJobDispatcher&& dispatcher,
                             double coverage)
    : proposer(proposer), parts(parts), sites(sites), selected(selected), build(build),
      units(units), dispatcher(std::move(dispatcher)), coverage(coverage),
      results(units.size()) {}

void AssemblyProposer::Crew::run(size_t workers) {
    run_on_kept_threads(workers, [this]() { work(); });
}

void AssemblyProposer::Crew::take_results(vector<SiteProposals>& proposed, AssemblyCounts& counts) {
    counts.assemblies += assemblies;
    for (UnitResult& result : results) {
        counts += result.counts;
        std::ranges::move(result.proposed, std::back_inserter(proposed));
    }
}

void AssemblyProposer::Crew::work() {
    std::unique_lock<std::mutex> lock(guard);
    while (true) {
        if (giraffe_can_start()) {
            run_first_giraffe(lock);
            continue;
        }
        const Order order = dispatcher.next(AssemblyJobDispatcher::Clock::now(), !queued.empty());
        if (order.kind == Order::Kind::done) {
            return;
        }
        if (order.kind == Order::Kind::lane_closed) {
            changed.notify_all();
            if (proposer.options.report) {
                // The line is written with the lock let go, so that no other worker waits on it.
                const int lane_threads = dispatcher.lane_threads();
                lock.unlock();
                {
                    std::scoped_lock writing_lines(reporting);
                    cerr << "[vg call] assembly: no unit left to assemble can use the lane, so its "
                         << lane_threads << " threads go to the other jobs" << endl;
                }
                lock.lock();
            }
            continue;
        }
        if (order.kind == Order::Kind::wait) {
            // A wait ends at least every half minute, to see an assembly that has run off the lane
            // long enough to move to it.
            changed.wait_for(lock, std::chrono::seconds(30));
            continue;
        }
        const Job job = order.job;
        const shared_ptr<std::atomic<bool>> stop = stop_flag_for(job);
        // The report line on a run is made with the lock held, and written after it is let go.
        string start_line;
        if (stop && proposer.options.report) {
            start_line = assembly_start_line(units[job.unit].front()->name, job, dispatcher.footprint(job.unit));
        }
        int held = job.held;
        lock.unlock();
        if (!start_line.empty()) {
            std::scoped_lock writing_lines(reporting);
            cerr << start_line << endl;
        }
        JobResult made = run_job(job, held, stop.get());
        lock.lock();
        dispatcher.release(job, held);
        const string lines = job_ended(job, made);
        changed.notify_all();
        if (!lines.empty()) {
            lock.unlock();
            {
                std::scoped_lock writing_lines(reporting);
                cerr << lines;
            }
            lock.lock();
        }
    }
}

shared_ptr<std::atomic<bool>> AssemblyProposer::Crew::stop_flag_for(const Job& job) {
    if (job.kind == Job::Kind::assemble) {
        return stop_flags[{job.unit, job.assembly}].first;
    }
    if (job.kind == Job::Kind::move_to_lane) {
        // The first run stops, and the copy's contigs are kept, unless the first run ends before it
        // sees its flag.
        StopFlags& flags = stop_flags.at({job.unit, job.assembly});
        flags.copy = make_shared<std::atomic<bool>>(false);
        flags.first->store(true);
        return flags.copy;
    }
    return nullptr;
}

AssemblyProposer::Crew::JobResult AssemblyProposer::Crew::run_job(const Job& job, int& held,
                                                                  const std::atomic<bool>* stop) {
    // What the job runs on OpenMP, the placement of an allele and the indexes of an allele, takes
    // the job's threads.
    omp_set_num_threads(job.threads);
    const vector<Unit*>& pool = units[job.unit];
    Unit& unit = *pool.front();
    JobResult made;
    if (job.kind == Job::Kind::write_reads) {
        StageTimer timed("unit " + file_safe(sites[unit.members.front()]->id) + ": reads written", 5.0);
        try {
            proposer.prepare(parts, sites, pool);
        } catch (const std::exception& error) {
            // The unit goes on without an assembly, as one with no reads does.
            unit.report += "[vg call] assembly unit " + file_safe(sites[unit.members.front()]->id)
                           + ": not assembled, as its reads were not written: " + reason_of(error) + "\n";
            unit.assemblies.clear();
            if (!unit.directory.empty()) {
                temp_file::remove(unit.directory);
                unit.directory.clear();
            }
        }
        for (const Assembly& assembly : unit.assemblies) {
            made.read_bases.push_back((double)assembly.bases);
        }
    } else if (job.kind == Job::Kind::finish) {
        UnitResult& result = results[job.unit];
        std::ostringstream report;
        StageTimer timed("unit " + unit.name + ": finished on " + std::to_string(job.threads) + " threads", 5.0);
        // As many runs of giraffe can go at once as there are threads for runs that ask for the
        // most.
        const RealignRunner realigner{[this, &held](vector<RealignTask>& tasks) {
                                          run_giraffe(tasks, held);
                                      },
                                      (size_t)std::max(1, (dispatcher.threads() + realign_threads
                                                           - 1) / realign_threads)};
        proposer.finish_pool(parts, sites, pool, selected, result.proposed, build, result.counts,
                             report, realigner);
        // Each unit's report lines are written together, as the unit ends.
        const string lines = report.str();
        if (!lines.empty()) {
            std::scoped_lock writing_lines(reporting);
            cerr << lines;
        }
    } else {
        // A copy moved to the lane runs in a directory of its own under the assembly's, on its
        // reads.
        const Assembly& assembly = unit.assemblies[job.assembly];
        const bool copy = job.kind == Job::Kind::move_to_lane;
        const string directory = copy ? assembly.directory + "/lane" : assembly.directory;
        if (copy) {
            std::error_code failed;
            std::filesystem::create_directories(directory, failed);
            if (failed) {
                made.contigs.error = "could not make " + directory + ": " + failed.message();
                return made;
            }
        }
        StageTimer timed("unit " + unit.name + ": assembled", 5.0);
        try {
            made.contigs = proposer.assemble(assembly, directory, job.threads, coverage, stop);
        } catch (const std::exception& error) {
            made.contigs = ReadAssembler::Contigs();
            made.contigs.error = reason_of(error);
        }
    }
    return made;
}

string AssemblyProposer::Crew::job_ended(const Job& job, JobResult& made) {
    Unit& unit = *units[job.unit].front();
    string lines;
    if (job.kind == Job::Kind::write_reads) {
        dispatcher.reads_written(job.unit, made.read_bases);
        assemblies += made.read_bases.size();
        results[job.unit].reads_report = std::move(unit.report);
        results[job.unit].counts.short_reads += unit.short_reads;
        // The units' report lines on their reads are written once all are, in the order of the
        // units.
        if (++units_written == units.size()) {
            for (const UnitResult& result : results) {
                lines += result.reads_report;
            }
        }
    } else if (job.kind == Job::Kind::finish) {
        dispatcher.finish_ended(job.unit);
    } else {
        // The first run of the assembly to end without being stopped gives the contigs, and stops
        // the other run where one still runs. The first run of an assembly moved to the lane can
        // end before it sees its stop flag.
        const AssemblyJobDispatcher::RunEnd end = dispatcher.run_ended(job, made.contigs.stopped);
        const StopFlags& flags = stop_flags.at({job.unit, job.assembly});
        if (end.contigs) {
            unit.assemblies[job.assembly].result = std::move(made.contigs);
        }
        if (end.stop_other) {
            (job.kind == Job::Kind::move_to_lane ? flags.first : flags.copy)->store(true);
        }
        if (end.last) {
            stop_flags.erase({job.unit, job.assembly});
        }
    }
    return lines;
}

void AssemblyProposer::Crew::run_giraffe(vector<RealignTask>& tasks, int& held) {
    std::unique_lock<std::mutex> waiting(guard);
    dispatcher.give_back(held);
    held = 0;
    size_t left = tasks.size();
    for (RealignTask& task : tasks) {
        queued.push_back(QueuedRun{&task,
                                   std::min(dispatcher.threads(),
                                            std::clamp((int)(task.reads / 125), assembler_threads,
                                                       realign_threads)),
                                   &left});
    }
    changed.notify_all();
    while (left > 0) {
        if (giraffe_can_start()) {
            run_first_giraffe(waiting);
        } else {
            changed.wait(waiting);
        }
    }
}

bool AssemblyProposer::Crew::giraffe_can_start() const {
    return !queued.empty() && dispatcher.can_lend(queued.front().threads);
}

void AssemblyProposer::Crew::run_first_giraffe(std::unique_lock<std::mutex>& lock) {
    const QueuedRun one = queued.front();
    queued.pop_front();
    const int given = dispatcher.lend(one.threads);
    lock.unlock();
    one.task->run((size_t)given);
    lock.lock();
    dispatcher.give_back(given);
    --*one.left;
    changed.notify_all();
}

vector<SiteProposals> AssemblyProposer::propose(const Parts& parts,
                                                const vector<StagedSite*>& sites,
                                                Selection&& selection,
                                                const function<void(SiteProposals&)>& build) {
    vector<SiteProposals> proposed;
    if (!selection.held) {
        return proposed;
    }
    // Each unit's reads are written, assembled, and then its alleles are cut, placed and aligned,
    // as many units at once as the threads allow, each job when and on the threads the dispatcher
    // says.
    vector<vector<Unit*>> units;
    // The units of a pool take the place of its first.
    unordered_map<size_t, const vector<size_t>*> pool_of;
    for (const vector<size_t>& pool : selection.held->pools) {
        for (const size_t first : pool) {
            pool_of.emplace(first, &pool);
        }
    }
    for (auto& [first, unit] : selection.held->units) {
        const auto pool = pool_of.find(first);
        if (pool == pool_of.end()) {
            units.push_back({&unit});
        } else if (pool->second->front() == first) {
            units.emplace_back();
            for (const size_t one : *pool->second) {
                units.back().push_back(&selection.held->units.at(one));
            }
        }
    }
    // With no unit, no assembly takes a genome size, so the staged sites are not walked and no
    // depth is reported.
    const AssemblyCoverage chosen = units.empty() ? AssemblyCoverage{} : chosen_coverage(parts);
    vector<WindowFootprint> footprints(units.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < units.size(); ++u) {
        for (const Unit* unit : units[u]) {
            const WindowFootprint one = footprint(parts, *sites[unit->members.front()], *unit);
            footprints[u].window_bases += one.window_bases;
            footprints[u].span_bases += one.span_bases;
            footprints[u].repeats.repeated += one.repeats.repeated;
            footprints[u].repeats.high_copy += one.repeats.high_copy;
        }
    }
    const int threads = std::max(omp_get_max_threads(), assembler_threads);
    AssemblyJobDispatcher dispatcher(
        footprints, options.assembler->datasheet(),
        AssemblyJobDispatcher::Limits{.threads = threads, .least = assembler_threads,
                                      .finish_most = finish_threads, .writers = preparing_threads},
        [this, &units](size_t unit, int assembly) {
            return options.assembler->well_under_way(units[unit].front()->assemblies[assembly].directory);
        });
    Crew crew(*this, parts, sites, *selection.held, build, units, std::move(dispatcher),
              chosen.coverage);
    // A worker runs one job at a time: as many as there are of the largest number of assemblies
    // and finishes the threads can hold at once, and of the units' reads written at once.
    crew.run(std::max<size_t>(1, std::min<size_t>(3 * units.size(),
                                                  (size_t)(threads / assembler_threads
                                                           + preparing_threads))));
    crew.take_results(proposed, counted);
    std::ranges::sort(proposed, {}, [](const SiteProposals& run) { return run.run.members.front(); });
    return proposed;
}

array<bool, 2> read_sets_of(const optional<pair<int, size_t>>& strand, size_t phase_set,
                            const array<bool, 2>& has) {
    array<bool, 2> sets = has;
    if (strand && phase_set != NO_PHASE_SET && strand->second == phase_set && has[0] && has[1]) {
        sets[1 - strand->first] = false;
    }
    return sets;
}

bool assembled_apart(bool per_strand, size_t phase_set, const array<bool, 2>& has) {
    return per_strand && !(phase_set == NO_PHASE_SET && has[0] && has[1]);
}

/// Return `name` with each character other than a letter, digit, `.` or `-` made `_`.
static string file_safe(const string& name) {
    string safe = name;
    for (char& c : safe) {
        if (!std::isalnum((unsigned char)c) && c != '.' && c != '-') {
            c = '_';
        }
    }
    return safe;
}

/// Return the N50 of `lengths`.
static size_t n50_of(vector<size_t> lengths) {
    std::ranges::sort(lengths, std::greater<>());
    const size_t total = std::accumulate(lengths.begin(), lengths.end(), size_t(0));
    size_t sum = 0;
    for (const size_t length : lengths) {
        sum += length;
        if (2 * sum >= total) {
            return length;
        }
    }
    return 0;
}

/// Return the bases of the nodes in `nodes` that `aln` visits, each node counted once. This is the
/// measure by which a read is taken into a unit.
static size_t bases_on_nodes(const HandleGraph& graph, const Alignment& aln,
                             const unordered_set<nid_t>& nodes) {
    unordered_set<nid_t> visited;
    size_t bases = 0;
    for (const Mapping& mapping : aln.path().mapping()) {
        const nid_t id = mapping.position().node_id();
        if (nodes.contains(id) && visited.insert(id).second) {
            bases += graph.get_length(graph.get_handle(id));
        }
    }
    return bases;
}

/// Widen the stretch of reference path that `unit` covers to the bound nodes of `site`, where
/// they are on the site's reference path. The unit takes the path of the first site placed on
/// one. A site on another path leaves the unit's stretch as it is.
static void widen_to_site(const PathPositionHandleGraph& graph,
                          const EditSnarlDecompositionOverlay& decomposition,
                          const StagedSite& site, PoolUnit& unit) {
    if (site.reference.no_reference || !graph.has_path(site.reference.path_name)) {
        return;
    }
    const path_handle_t path = graph.get_path_handle(site.reference.path_name);
    for (const handle_t& bound : {decomposition.get_site_start(site.net),
                                  decomposition.get_site_end(site.net)}) {
        graph.for_each_step_on_handle(bound, [&](const step_handle_t& step) {
            if (graph.get_path_handle_of_step(step) != path) {
                return;
            }
            const int64_t at = graph.get_position_of_step(step);
            const int64_t after = at + (int64_t)graph.get_length(bound);
            if (unit.path.empty()) {
                unit.path = site.reference.path_name;
                unit.start = at;
                unit.end = after;
            } else if (unit.path == site.reference.path_name) {
                unit.start = std::min(unit.start, at);
                unit.end = std::max(unit.end, after);
            }
        });
    }
}

/// Count the reads that link each pair of units, keyed (a, b): the reads named in `primaries[b]`,
/// the reads of unit b, that have a secondary record on unit a's nodes, named in
/// `secondaries[a]`. A read that is also one of unit a's own reads links nothing.
static map<pair<size_t, size_t>, size_t> count_links(const vector<unordered_set<string>>& secondaries,
                                                     const vector<unordered_set<string>>& primaries) {
    unordered_map<string, vector<size_t>> holders;
    for (size_t u = 0; u < primaries.size(); ++u) {
        for (const string& name : primaries[u]) {
            holders[name].push_back(u);
        }
    }
    map<pair<size_t, size_t>, size_t> links;
    for (size_t a = 0; a < secondaries.size(); ++a) {
        for (const string& name : secondaries[a]) {
            const auto found = holders.find(name);
            if (found == holders.end() || primaries[a].contains(name)) {
                continue;
            }
            for (const size_t b : found->second) {
                ++links[{a, b}];
            }
        }
    }
    return links;
}

vector<size_t> links_outside(const vector<unordered_set<string>>& secondaries,
                             const vector<unordered_set<string>>& primaries) {
    unordered_set<string> held;
    for (const unordered_set<string>& names : primaries) {
        held.insert(names.begin(), names.end());
    }
    vector<size_t> outside;
    for (const unordered_set<string>& names : secondaries) {
        outside.push_back(std::ranges::count_if(names, [&](const string& name) {
            return !held.contains(name);
        }));
    }
    return outside;
}

string outside_link_line(const PoolUnit& unit, size_t reads) {
    std::ostringstream line;
    line << std::fixed << std::setprecision(3) << "[vg call] assembly: pool links " << unit.name
         << " (" << unit.reads << " reads): partner outside this call: " << reads
         << " reads that no unit of this call has have a secondary on it ("
         << (double)reads / (double)std::max<size_t>(unit.reads, 1) << " of its reads)";
    return line.str();
}

/// Return the names of the units of `pool`, indices in `units`, separated by commas.
static string unit_names(const vector<size_t>& pool, const vector<PoolUnit>& units) {
    string names;
    for (const size_t u : pool) {
        names += (names.empty() ? "" : ", ") + units[u].name;
    }
    return names;
}

/// Return the bases of the reads of the units of `pool`, a read of several units counted in each.
static size_t pool_bases(const vector<size_t>& pool, const vector<PoolUnit>& units) {
    size_t bases = 0;
    for (const size_t u : pool) {
        bases += units[u].bases;
    }
    return bases;
}

vector<vector<size_t>> take_oversized(vector<vector<size_t>>& pools, const vector<PoolUnit>& units,
                                      size_t most) {
    vector<vector<size_t>> oversized, kept;
    for (vector<size_t>& pool : pools) {
        (pool_bases(pool, units) > most ? oversized : kept).push_back(std::move(pool));
    }
    pools = std::move(kept);
    return oversized;
}

vector<size_t> AssemblyProposer::pool_together(const Parts& parts, const vector<StagedSite*>& sites,
                                               const vector<size_t>& selected,
                                               const vector<array<optional<Window>, 2>>& windows,
                                               const function<size_t(size_t)>& root,
                                               const function<void(size_t, size_t)>& join,
                                               const vector<char>& in_run) const {
    vector<size_t> pooled_sites;
    if (options.auto_pool) {
        // The units as they stand, each as its first site's index in `selected` and its sites',
        // without the repeat runs.
        map<size_t, vector<size_t>> by_root;
        for (size_t k = 0; k < selected.size(); ++k) {
            by_root[root(k)].push_back(k);
        }
        vector<size_t> firsts;
        vector<LinkedUnit> units;
        for (const auto& [first, ks] : by_root) {
            if (std::ranges::any_of(ks, [&](size_t k) { return in_run[k] != 0; })) {
                continue;
            }
            firsts.push_back(first);
            LinkedUnit& unit = units.emplace_back();
            for (const size_t k : ks) {
                unit.members.push_back(selected[k]);
                unit.windows.push_back(&windows[k]);
            }
        }
        for (const vector<size_t>& pool : link_units(parts, sites, units, options.pool_distance)) {
            for (const size_t u : pool) {
                join(firsts[pool.front()], firsts[u]);
                pooled_sites.push_back(firsts[u]);
            }
        }
    }
    // The units `AssemblyOptions::pools` names are made one, as named by their first sites.
    for (const vector<string>& pool : options.pools) {
        optional<size_t> joined;
        for (const string& name : pool) {
            const optional<size_t> found = unit_named(name, sites, selected, root);
            if (!found.has_value()) {
                cerr << "[vg call] assembly: no unit " << name << " to pool" << endl;
                continue;
            }
            if (joined.has_value()) {
                join(*joined, *found);
            }
            joined = root(*found);
            pooled_sites.push_back(*found);
        }
    }
    return pooled_sites;
}

void AssemblyProposer::find_pools(const Parts& parts, const vector<StagedSite*>& sites,
                                  Selected& selected) const {
    vector<size_t> firsts;
    vector<LinkedUnit> units;
    unordered_map<string, size_t> named;
    for (const auto& [first, unit] : selected.units) {
        named[file_safe(sites[unit.members.front()]->id)] = firsts.size();
        firsts.push_back(first);
        LinkedUnit& linked = units.emplace_back(
            LinkedUnit{.members = unit.members, .windows = {}, .span = unit.span.get()});
        for (const array<optional<Window>, 2>& both : unit.windows) {
            linked.windows.push_back(&both);
        }
    }
    vector<vector<size_t>> pools;
    if (options.auto_pool) {
        pools = link_units(parts, sites, units, nullopt);
    }
    for (const vector<string>& pool : options.pools) {
        vector<size_t>& one = pools.emplace_back();
        for (const string& name : pool) {
            const auto found = named.find(name);
            if (found == named.end()) {
                cerr << "[vg call] assembly: no unit " << name << " to pool" << endl;
            } else {
                one.push_back(found->second);
            }
        }
    }
    for (vector<size_t>& pool : united(pools, units.size())) {
        for (size_t& u : pool) {
            u = firsts[u];
            selected.units.at(u).pooled = true;
        }
        selected.pools.push_back(std::move(pool));
    }
}

vector<vector<size_t>> AssemblyProposer::link_units(const Parts& parts,
                                                    const vector<StagedSite*>& sites,
                                                    const vector<LinkedUnit>& units,
                                                    const optional<int64_t>& distance) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    const size_t count = units.size();
    // One unit has no other to be pooled with, but can have a partner outside the call.
    if (count == 0 || (distance && count < 2)) {
        return {};
    }
    vector<unordered_set<nid_t>> nodes(count);
    vector<unordered_set<string>> secondaries(count);
    vector<PoolUnit> described(count);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < count; ++u) {
        const LinkedUnit& given = units[u];
        unordered_set<nid_t> bounds;
        size_t window_nodes = 0;
        nodes[u] = read_nodes(parts, sites, given.members, given.windows, given.span, bounds,
                              window_nodes);
        parts.read_source->for_each_secondary(id_ranges(nodes[u]), [&](const Alignment& aln) {
            if (bases_on_nodes(graph, aln, nodes[u]) >= min_window_bases) {
                secondaries[u].insert(aln.name());
            }
        });
        PoolUnit& unit = described[u];
        unit.name = file_safe(sites[given.members.front()]->id);
        for (const size_t member : given.members) {
            widen_to_site(graph, *parts.sites, *sites[member], unit);
        }
    }
    // A GAF with no secondary records links nothing, and its reads are not fetched again.
    if (std::ranges::all_of(secondaries, [](const unordered_set<string>& names) { return names.empty(); })) {
        return {};
    }
    // Each unit's reads, as `prepare` takes them, but by their names only.
    vector<unordered_set<string>> primaries(count);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < count; ++u) {
        const vector<pair<nid_t, nid_t>> ranges = id_ranges(nodes[u]);
        auto take = [&](const SiteRead& read) {
            if (bases_on_nodes(graph, *read.aln, nodes[u]) >= min_window_bases) {
                if (primaries[u].insert(read.aln->name()).second) {
                    described[u].bases += read.aln->sequence().size();
                }
            }
        };
        parts.read_source->for_each_read_uncounted(ranges, take);
        parts.read_source->for_each_read_below_floor(ranges, take);
        described[u].reads = primaries[u].size();
    }
    const map<pair<size_t, size_t>, size_t> links = count_links(secondaries, primaries);
    vector<PoolLink> found;
    vector<vector<size_t>> pools =
        pool_units(described, links, options.pool_link_fraction, distance, found);
    const vector<vector<size_t>> oversized = take_oversized(pools, described, options.most_pool_bases);
    if (options.report) {
        for (const PoolLink& link : found) {
            cerr << pool_link_line(described, link) << endl;
        }
        for (const vector<size_t>& pool : pools) {
            cerr << "[vg call] assembly: pooled by their reads' secondary records: "
                 << unit_names(pool, described) << " (" << pool_bases(pool, described)
                 << " bases of reads)" << endl;
        }
        for (const vector<size_t>& pool : oversized) {
            cerr << "[vg call] assembly: not pooled, though their reads' secondary records link them, as"
                 << " their reads have " << pool_bases(pool, described) << " bases and a pool at most "
                 << options.most_pool_bases << ": " << unit_names(pool, described) << endl;
        }
        if (!distance) {
            const vector<size_t> outside = links_outside(secondaries, primaries);
            for (size_t u = 0; u < count; ++u) {
                if (outside[u] > 0
                    && (double)outside[u] >= options.pool_link_fraction * (double)described[u].reads) {
                    cerr << outside_link_line(described[u], outside[u]) << endl;
                }
            }
        }
    }
    return pools;
}

unordered_set<nid_t> AssemblyProposer::read_nodes(const Parts& parts, const vector<StagedSite*>& sites,
                                                const vector<size_t>& members,
                                                const vector<const array<optional<Window>, 2>*>& windows,
                                                const Span* span, unordered_set<nid_t>& bounds,
                                                size_t& window_nodes) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    unordered_set<nid_t> in_window;
    for (const array<optional<Window>, 2>* pointed : windows) {
        const array<optional<Window>, 2>& both = *pointed;
        for (int strand = 0; strand < 2; ++strand) {
            if (both[strand]) {
                in_window.insert(both[strand]->nodes.begin(), both[strand]->nodes.end());
                bounds.insert(graph.get_id(both[strand]->walk.front()));
                bounds.insert(graph.get_id(both[strand]->walk.back()));
            }
        }
    }
    // A unit made one site also takes the reads on the strands' walks across its run.
    if (span) {
        for (const optional<Window>& across : span->windows) {
            if (across) {
                in_window.insert(across->nodes.begin(), across->nodes.end());
            }
        }
    }
    // Every node of the unit's sites, and of the sites its run crosses, whatever walk is called
    // there: a read placed on any of them is the unit's.
    window_nodes = in_window.size();
    if (!options.walk_reads) {
        vector<pair<handle_t, handle_t>> site_bounds;
        auto add = [&](const StagedSite& site) {
            if (!parts.sites->is_edit(site.net)) {
                site_bounds.emplace_back(parts.sites->get_site_start(site.net),
                                         parts.sites->get_site_end(site.net));
            }
        };
        for (const size_t member : members) {
            add(*sites[member]);
        }
        if (span) {
            for (const StagedSite* site : span->sites) {
                add(*site);
            }
        }
        in_window = unit_read_nodes(graph, site_bounds, std::move(in_window));
    }
    return in_window;
}

unordered_set<nid_t> AssemblyProposer::nodes_between_flanks(const Parts& parts,
                                                          const vector<StagedSite*>& sites,
                                                          const Unit& unit) const {
    unordered_set<nid_t> nodes;
    vector<pair<handle_t, handle_t>> site_bounds;
    auto add_walks = [&](const array<optional<Window>, 2>& windows) {
        for (const optional<Window>& window : windows) {
            if (window) {
                for (const handle_t& node : window->walk) {
                    nodes.insert(parts.graph->get_id(node));
                }
            }
        }
    };
    auto add_site = [&](const StagedSite& site) {
        if (!parts.sites->is_edit(site.net)) {
            site_bounds.emplace_back(parts.sites->get_site_start(site.net),
                                     parts.sites->get_site_end(site.net));
        }
    };
    for (size_t k = 0; k < unit.members.size(); ++k) {
        add_walks(unit.windows[k]);
        add_site(*sites[unit.members[k]]);
    }
    if (unit.span) {
        add_walks(unit.span->windows);
        for (const StagedSite* site : unit.span->sites) {
            add_site(*site);
        }
    }
    return unit_read_nodes(*parts.graph, site_bounds, std::move(nodes));
}

void AssemblyProposer::prepare(const Parts& parts, const vector<StagedSite*>& sites,
                               const vector<Unit*>& pool) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    Unit& unit = *pool.front();
    // The bound nodes of each unit's sites, which a read spanning the unit visits, and the nodes
    // the reads are taken on, those of every unit.
    vector<unordered_set<nid_t>> bounds(pool.size());
    // Where each unit is charged by its own reads, the nodes of each itself, without its flanks.
    const bool charge_own = pool.size() > 1 || options.charge_own_reads;
    vector<unordered_set<nid_t>> itself(pool.size());
    unordered_set<nid_t> in_window;
    // Each site of the units, with its windows.
    vector<pair<const StagedSite*, const array<optional<Window>, 2>*>> members;
    for (size_t p = 0; p < pool.size(); ++p) {
        Unit& one = *pool[p];
        one.name = file_safe(sites[one.members.front()]->id);
        vector<const array<optional<Window>, 2>*> windows;
        for (size_t k = 0; k < one.members.size(); ++k) {
            windows.push_back(&one.windows[k]);
            members.emplace_back(sites[one.members[k]], &one.windows[k]);
        }
        size_t window_nodes = 0;
        unordered_set<nid_t> nodes = read_nodes(parts, sites, one.members, windows,
                                                one.span.get(), bounds[p], window_nodes);
        unit.site_nodes += nodes.size() - window_nodes;
        if (pool.size() == 1) {
            in_window = std::move(nodes);
        } else {
            in_window.insert(nodes.begin(), nodes.end());
        }
        if (charge_own) {
            itself[p] = nodes_between_flanks(parts, sites, one);
        }
    }
    const vector<pair<nid_t, nid_t>> ranges = id_ranges(in_window);
    map<string, TakenRead> taken;
    // The reads the mapping quality floor drops, which are assembled and scored nowhere.
    map<string, TakenRead> below_floor;
    auto take = [&](const SiteRead& read, map<string, TakenRead>& into, bool scored) {
        const Alignment& aln = *read.aln;
        unordered_set<nid_t> nodes;
        for (const Mapping& mapping : aln.path().mapping()) {
            nodes.insert(mapping.position().node_id());
        }
        size_t on_window = 0;
        for (const nid_t id : nodes) {
            on_window += in_window.contains(id) ? graph.get_length(graph.get_handle(id)) : 0;
        }
        for (size_t p = 0; p < pool.size(); ++p) {
            pool[p]->spanned = pool[p]->spanned
                               || (scored && std::ranges::all_of(bounds[p], [&](nid_t id) {
                                      return nodes.contains(id);
                                  }));
        }
        if (on_window < min_window_bases) {
            unit.short_reads.note(0, on_window, min_window_bases);
            return;
        }
        for (size_t p = 0; p < pool.size() && charge_own; ++p) {
            size_t on_unit = 0;
            for (const nid_t id : nodes) {
                on_unit += itself[p].contains(id) ? graph.get_length(graph.get_handle(id)) : 0;
            }
            if (on_unit >= min_window_bases) {
                pool[p]->own_reads.insert(aln.name());
            }
        }
        const auto [kept, first] = into.try_emplace(aln.name());
        kept->second.several = !first;
        kept->second.sequence = aln.sequence();
        kept->second.quality = aln.quality();
    };
    for_each_unit_read(*parts.read_source, ranges, [&](const SiteRead& read, bool passes) {
        take(read, passes ? taken : below_floor, passes);
    });
    // A read below the floor is taken where no record of it passes.
    size_t added = 0;
    for (auto& [read_name, read] : below_floor) {
        const bool several = read.several;
        if (taken.try_emplace(read_name, std::move(read)).second && !several) {
            ++added;
        }
    }
    // For the report and the kept directory: each read's strand, phase set and the strands it
    // counts on at each site of the unit, and whether it was taken.
    const bool keep = !options.keep_directory.empty();
    size_t several = 0;
    for (const auto& read : taken) {
        several += read.second.several ? 1 : 0;
    }
    vector<string> read_lines;
    if (options.report || keep) {
        vector<size_t> lengths;
        size_t bases = 0, labelled[2] = {0, 0}, unlabelled = 0;
        for (const auto& [read_name, read] : taken) {
            const auto strand = parts.read_strands->read_strand_of(read_name);
            string line = read_name + '\t' + (strand ? std::to_string(strand->first) : "-") + '\t'
                          + (strand ? std::to_string(strand->second) : "-") + '\t';
            for (size_t k = 0; k < members.size(); ++k) {
                const StagedSite& site = *members[k].first;
                const array<optional<Window>, 2>& both = *members[k].second;
                const array<bool, 2> sets = read_sets_of(
                    strand, parts.read_strands->phase_set_of(site.record_key),
                    {both[0].has_value(), both[1].has_value()});
                line += (k == 0 ? "" : ";") + site.id + ":" + (sets[0] ? "0" : "")
                        + (sets[1] ? "1" : "");
            }
            line += read.several ? "\tdiscarded-several-records" : "\tassembled";
            read_lines.push_back(std::move(line));
            if (read.several) {
                continue;
            }
            lengths.push_back(read.sequence.size());
            bases += read.sequence.size();
            ++(strand ? labelled[strand->first] : unlabelled);
        }
        if (options.report) {
            std::ostringstream line;
            line << "[vg call] assembly unit " << unit.name << ": " << members.size()
                 << " sites, reads " << lengths.size() << " bases " << bases << " N50 "
                 << n50_of(lengths) << " strand0 " << labelled[0] << " strand1 " << labelled[1]
                 << " unlabelled " << unlabelled << " discarded-several " << several
                 << " below-floor " << added << " site-nodes " << unit.site_nodes;
            for (size_t p = 1; p < pool.size(); ++p) {
                line << (p == 1 ? " assembled together with " : ",") << pool[p]->name;
            }
            line << '\n';
            unit.report = line.str();
        }
    }
    std::erase_if(taken, [](const auto& read) { return read.second.several; });
    if (taken.empty()) {
        return;
    }
    vector<string> names;
    for (const auto& [read_name, read] : taken) {
        names.push_back(read_name);
    }
    unit.directory = temp_file::create_directory();
    // The units' phase set, where all their sites share one, and the strands their sites have.
    size_t phase_set = parts.read_strands->phase_set_of(members.front().first->record_key);
    array<bool, 2> has{false, false};
    for (const auto& [site, both] : members) {
        if (parts.read_strands->phase_set_of(site->record_key) != phase_set) {
            phase_set = NO_PHASE_SET;
        }
        for (int strand = 0; strand < 2; ++strand) {
            has[strand] = has[strand] || (*both)[strand].has_value();
        }
    }
    // A strand of one unit is no strand of another's, so units assembled together are not taken apart.
    const bool apart = pool.size() == 1 && !unit.repeat
                       && assembled_apart(options.per_strand, phase_set, has);
    for (Unit* one : pool) {
        one->unseparated = options.per_strand && !apart;
    }
    if (!apart) {
        // Reads of units whose sites differ in ploidy cover the fewest copies of any of them.
        int copies = members.front().first->ploidy;
        for (const auto& [site, both] : members) {
            copies = std::min(copies, site->ploidy);
        }
        const size_t bases = write_reads(unit.directory, taken, names);
        unit.assemblies.push_back(
            Assembly{.directory = unit.directory, .bases = bases, .copies = copies});
    } else {
        // Each strand's reads: those `read_sets_of` puts on it.
        vector<string> strand_names[2];
        for (const string& read_name : names) {
            const array<bool, 2> sets =
                read_sets_of(parts.read_strands->read_strand_of(read_name), phase_set, has);
            for (int strand = 0; strand < 2; ++strand) {
                if (sets[strand]) {
                    strand_names[strand].push_back(read_name);
                }
            }
        }
        for (int strand = 0; strand < 2; ++strand) {
            if (strand_names[strand].empty()) {
                continue;
            }
            const string directory = unit.directory + "/strand" + std::to_string(strand);
            std::filesystem::create_directory(directory);
            const size_t bases = write_reads(directory, taken, strand_names[strand]);
            unit.assemblies.push_back(
                Assembly{.directory = directory, .strand = strand, .bases = bases, .copies = 1});
        }
    }
    if (keep) {
        ofstream out(unit.directory + "/reads.tsv");
        out << "name\tstrand\tphase_set\tsite_read_sets\ttaken\n";
        for (const string& line : read_lines) {
            out << line << '\n';
        }
    }
}

void AssemblyProposer::finish_pool(const Parts& parts, const vector<StagedSite*>& sites,
                                   const vector<Unit*>& pool, const Selected& selected,
                                   vector<SiteProposals>& proposed,
                                   const function<void(SiteProposals&)>& build,
                                   AssemblyCounts& counts, ostream& report,
                                   const RealignRunner& run_tasks) const {
    Unit& first = *pool.front();
    const auto trimmed = make_shared<TrimmedGraph>();
    for (Unit* unit : pool) {
        unit->trimmed = trimmed;
    }
    auto charge = [](Unit& unit) {
        for (Assembly& assembly : unit.assemblies) {
            assembly.result.unitigs.share = own_shares(assembly.result.unitig_reads, unit.own_reads);
        }
    };
    // Do `work`, which finishes `unit` into `own`. Where it throws, the unit is given up: what it proposed
    // and counted is taken back, with the sites it made, and its sites are left as called.
    auto or_give_up = [&](Unit& unit, vector<SiteProposals>& own, const function<void()>& work) {
        const AssemblyCounts before = counts;
        try {
            work();
        } catch (const std::exception& error) {
            report << "[vg call] assembly unit " << unit.name << ": given up, and its sites left as called: "
                   << reason_of(error) << endl;
            for (const SiteProposals& one : own) {
                if (one.site) {
                    parts.tree_genotyper->remove_merged_site(*one.site);
                }
            }
            own.clear();
            counts = before;
            ++counts.given_up;
            if (!unit.directory.empty() && !unit.directory_shared) {
                temp_file::remove(unit.directory);
            }
        }
    };
    if (pool.size() == 1) {
        vector<SiteProposals> own;
        or_give_up(first, own, [&]() {
            if (options.charge_own_reads) {
                charge(first);
            }
            finish(parts, sites, first, selected, own, build, counts, report, run_tasks);
        });
        std::ranges::move(own, std::back_inserter(proposed));
        first = Unit();
        return;
    }
    // Each unit's alleles are made of the one assembly, between the unit's own flanks.
    vector<Assembly> assemblies = std::move(first.assemblies);
    try {
        trace_pool(parts, sites, selected, pool, assemblies, report, run_tasks);
    } catch (const std::exception& error) {
        report << "[vg call] assembly: pool of " << first.name << ": its units are traced one by one: "
               << reason_of(error) << endl;
        for (Unit* unit : pool) {
            unit->pool_paths.reset();
        }
    }
    PoolAlleles together{.name = first.name, .left = pool.size()};
    // Its reads are in the first unit's directory, and any unit may be traced with them.
    const string shared = first.directory;
    const bool has_reads = !shared.empty();
    first.directory_shared = has_reads;
    for (size_t p = 0; p < pool.size(); ++p) {
        Unit& unit = *pool[p];
        if (p + 1 < pool.size()) {
            unit.assemblies = assemblies;
        } else {
            unit.assemblies = std::move(assemblies);
        }
        vector<SiteProposals> own;
        or_give_up(unit, own, [&]() {
            charge(unit);
            if (p > 0 && has_reads) {
                unit.directory = temp_file::create_directory();
            }
            finish(parts, sites, unit, selected, own, build, counts, report, run_tasks, &together);
        });
        std::ranges::move(own, std::back_inserter(proposed));
        // The unit's windows and contigs are let go once its alleles are made.
        unit = Unit();
    }
    if (has_reads) {
        temp_file::remove(shared);
    }
}

AssemblyCoverage AssemblyProposer::chosen_coverage(const Parts& parts) const {
    const AssemblyCoverage chosen = assembly_coverage(
        options.coverage,
        [&parts]() { return two_copy_read_depth(*parts.staged_sites, *parts.sites); },
        options.min_depth_sites);
    if (!options.report || !chosen.measured.has_value()) {
        return chosen;
    }
    const ReadDepth& depth = *chosen.measured;
    // Format the line in its own stream, so that `std::fixed` and the precision stay off `cerr`.
    std::ostringstream line;
    line << "[vg call] assembly: ";
    if (depth.sites == 0) {
        line << "no top-level site called at two copies has reads";
    } else {
        line << "the median read depth (DP) of " << depth.sites << " top-level site"
             << (depth.sites == 1 ? "" : "s") << " called at two copies is " << std::fixed
             << std::setprecision(1) << depth.median << "x";
    }
    if (chosen.coverage > 0.0) {
        line << ", taken as the base coverage";
    } else {
        if (depth.sites > 0 && depth.sites < options.min_depth_sites) {
            line << "; it is taken as the base coverage only from " << options.min_depth_sites
                 << " sites or more";
        }
        line << ", so the assembler finds each assembly's coverage itself";
    }
    cerr << line.str() << endl;
    return chosen;
}

ReadAssembler::Contigs AssemblyProposer::assemble(const Assembly& assembly, const string& directory,
                                                  int threads, double coverage,
                                                  const std::atomic<bool>* stop) const {
    const bool qualities = std::filesystem::exists(assembly.directory + "/reads.fq");
    const string reads = qualities ? "reads.fq" : "reads.fa";
    // A copy runs in a directory of its own, so it is given the path of the assembly's reads.
    const string path = directory == assembly.directory
                            ? reads
                            : std::filesystem::absolute(assembly.directory + "/" + reads).string();
    return options.assembler->assemble(
        directory, path, threads, !assembly.strand.has_value(),
        assembly_genome_size(assembly.bases, coverage, assembly.copies), stop);
}

void for_each_unit_read(const SiteReadSource& source, const vector<pair<nid_t, nid_t>>& ranges,
                        const function<void(const SiteRead&, bool)>& visit) {
    source.for_each_read_uncounted(ranges, [&](const SiteRead& read) { visit(read, true); });
    source.for_each_read_below_floor(ranges, [&](const SiteRead& read) { visit(read, false); });
}

vector<ReadRecord> records_near(const SiteReadSource& source, const unordered_set<nid_t>& on_site,
                               unordered_set<nid_t> near) {
    // A read can lie on nodes of the site that no strand's walk takes: it is scored there too.
    near.insert(on_site.begin(), on_site.end());
    const vector<pair<nid_t, nid_t>> ranges = id_ranges(near);
    auto of_site = [&](const function<void(const function<void(const SiteRead&)>&)>& fetch) {
        vector<ReadRecord> records;
        unordered_set<string> on_site_reads;
        fetch([&](const SiteRead& read) {
            const Alignment& aln = *read.aln;
            for (const Mapping& mapping : aln.path().mapping()) {
                if (on_site.contains(mapping.position().node_id())) {
                    on_site_reads.insert(aln.name());
                    break;
                }
            }
            records.emplace_back(aln);
        });
        std::erase_if(records, [&](const ReadRecord& read) {
            return !on_site_reads.contains(read.name);
        });
        return records;
    };
    vector<ReadRecord> records = of_site([&](const function<void(const SiteRead&)>& visit) {
        source.for_each_read_uncounted(ranges, visit);
    });
    unordered_set<string> passing;
    for (const ReadRecord& read : records) {
        passing.insert(read.name);
    }
    for (ReadRecord& read : of_site([&](const function<void(const SiteRead&)>& visit) {
             source.for_each_read_below_floor(ranges, visit);
         })) {
        if (!passing.contains(read.name)) {
            records.push_back(std::move(read));
        }
    }
    return records;
}

vector<ReadRecord> AssemblyProposer::region_of(const Parts& parts,
                                              const vector<const StagedSite*>& scored,
                                              const array<optional<Window>, 2>& windows) const {
    const HandleGraph& graph = *parts.graph;
    // The site's nodes, which the reads scored at it visit, and the nodes near it.
    unordered_set<nid_t> on_site;
    unordered_set<nid_t> near;
    for (const StagedSite* site : scored) {
        for (const Traversal& walk : site->alleles.walks) {
            for (const handle_t& node : walk) {
                on_site.insert(graph.get_id(node));
            }
        }
    }
    for (const optional<Window>& window : windows) {
        if (window) {
            for (const handle_t& node : window->walk) {
                on_site.insert(graph.get_id(node));
            }
            near.insert(window->near.begin(), window->near.end());
        }
    }
    return records_near(*parts.read_source, on_site, std::move(near));
}

/// Return the bases a strand's walk across a site with step bases `steps` is called as between
/// the site's bounds: those of its steps other than the bound nodes.
static string called_bases(const StepSequences& steps) {
    string called;
    for (size_t step = 1; step + 1 < steps.size(); ++step) {
        called += steps[step];
    }
    return called;
}

vector<UncalledStretch> AssemblyProposer::uncalled_of(const Parts& parts, const Window& window) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    const int64_t called = (int64_t)called_bases(window.steps).size();
    vector<UncalledStretch> stretches;
    auto add = [&](const vector<Window::Uncalled>& from, int64_t shift) {
        for (const Window::Uncalled& crossing : from) {
            UncalledStretch stretch{.from = crossing.from + shift, .to = crossing.to + shift,
                                    .site = crossing.site->id};
            const ReferencePlacement& reference = crossing.site->reference;
            if (!reference.no_reference && graph.has_path(reference.path_name)) {
                if (const optional<vector<handle_t>> nodes = path_between(
                        graph, graph.get_path_handle(reference.path_name), crossing.start, crossing.end,
                        flank_bases)) {
                    stretch.reference.emplace();
                    for (size_t i = 1; i + 1 < nodes->size(); ++i) {
                        *stretch.reference += graph.get_sequence((*nodes)[i]);
                    }
                }
            }
            stretches.push_back(std::move(stretch));
        }
    };
    add(window.uncalled_before, 0);
    add(window.uncalled, 0);
    add(window.uncalled_after, called);
    return stretches;
}

void AssemblyProposer::restate_fills(const Parts& parts, const array<optional<Window>, 2>& windows,
                                     array<optional<ScaffoldedAllele>, 2>& alleles,
                                     const array<optional<ScaffoldBoundPair>, 2>& moves) const {
    for (int strand = 0; strand < 2; ++strand) {
        if (!windows[strand] || !alleles[strand] || alleles[strand]->fill_bases == 0) {
            continue;
        }
        // A path's guide starts at a moved bound, and its offsets are from there.
        const int64_t shift = moves[0] ? (int64_t)(*moves[0])[strand]
                                             - (int64_t)windows[strand]->guide_before.size()
                                       : 0;
        restate_uncalled(*alleles[strand], uncalled_of(parts, *windows[strand]), shift);
    }
}

ScaffoldedAllele AssemblyProposer::as_called(const Parts& parts, const Window& window) const {
    ScaffoldedAllele called{.bases = called_bases(window.steps)};
    if (!called.bases.empty()) {
        called.fill_bases = called.bases.size();
        called.provenance.push_back({.from = 0, .to = called.bases.size(), .from_contig = false, .source = "called",
                                     .source_from = 0, .source_to = (int64_t)called.bases.size()});
        restate_uncalled(called, uncalled_of(parts, window));
    }
    return called;
}

struct AssemblyProposer::Scaffolding {
    /// The site or run scaffolded: its name in the report and the kept files, its top-level
    /// sites, and its strands' windows, whose guides the scaffolder is given.
    string label;
    vector<size_t> members;
    const array<optional<Window>, 2>* windows = nullptr;
    /// The places its bounds may move to, before it and after it, and their pairs, sorted.
    array<vector<BoundCandidate>, 2> candidates;
    vector<ScaffoldBoundPair> pairs;
    /// What the scaffolder made of it, with its bounds where they are where a move could not
    /// be made; or, where `traced`, the alleles of its paths through the contig graph.
    ScaffoldResult result;
    bool traced = false;
    /// Where traced, what was counted of it and which of the marks is its own, to take back where
    /// its alleles are not used.
    bool one_path = false;
    /// Whether there are paths only with joins that reads leave open (`PathCheck::unopposed`).
    bool unopposed = false;
    double unused = 0;
    RunLengthCounts run_lengths;
    optional<size_t> mark;
    /// Its sides whose candidate list stops at the bound of another site or run the proposer
    /// assembles.
    size_t candidates_stopped = 0;
};

array<vector<BoundCandidate>, 2> AssemblyProposer::candidates_of(
        const Parts& parts, const Selected& selected, const vector<size_t>& members,
        const array<optional<Window>, 2>& windows, size_t& stopped, bool pass_over) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    // A bound may move to the outer bound node of a top-level site of the chain beyond it, where
    // each strand's guide has the node, up to the bound of another site or run the proposer
    // assembles.
    auto stops = [&](const handle_t& node) {
        const auto found = selected.selected_bounds.find(graph.get_id(node));
        return found != selected.selected_bounds.end()
               && std::ranges::any_of(found->second, [&](size_t t) {
                      return std::ranges::find(members, t) == members.end();
                  });
    };
    auto position = [&](int side, const handle_t& node) -> optional<ScaffoldBoundPair> {
        ScaffoldBoundPair pair{0, 0};
        bool any = false;
        for (int strand = 0; strand < 2; ++strand) {
            if (const optional<Window>& window = windows[strand]) {
                const unordered_map<handle_t, size_t>& on = side == 0 ? window->start_ends
                                                                      : window->end_starts;
                const auto found = on.find(node);
                if (found == on.end()) {
                    return std::nullopt;
                }
                pair[strand] = side == 0 ? found->second
                                         : window->guide_before.size()
                                               + called_bases(window->steps).size() + found->second;
                any = true;
            }
        }
        return any ? optional<ScaffoldBoundPair>(pair) : std::nullopt;
    };
    return bound_candidates(graph, selected.starts_of, selected.ends_of,
                                       selected.starts, selected.flipped_ends, members.front(),
                                       members.back(), flank_bases, stops, position,
                                       stopped, pass_over);
}

AssemblyProposer::Scaffolding AssemblyProposer::scaffold(const Parts& parts,
                                                         const Selected& selected,
                                                         const vector<ScaffoldContig>& contigs,
                                                         const string& label,
                                                         const vector<size_t>& members,
                                                         const array<optional<Window>, 2>& windows) const {
    Scaffolding done{.label = label, .members = members, .windows = &windows};
    array<optional<ScaffoldGuide>, 2> guides;
    for (int strand = 0; strand < 2; ++strand) {
        if (const optional<Window>& window = windows[strand]) {
            guides[strand] = ScaffoldGuide{window->guide_before, called_bases(window->steps),
                                           window->guide_after};
        }
    }
    if (contigs.empty()) {
        return done;
    }
    done.candidates = candidates_of(parts, selected, members, windows, done.candidates_stopped);
    for (const vector<BoundCandidate>& side : done.candidates) {
        for (const BoundCandidate& candidate : side) {
            done.pairs.push_back(candidate.pair);
        }
    }
    std::ranges::sort(done.pairs);
    done.result = scaffold_alleles(guides, contigs, done.pairs,
                                   ScaffoldOptions{.flank_partition = options.partition});
    restate_fills(parts, windows, done.result.alleles);
    return done;
}

/// What `AssemblyProposer::propose_strands` counts of the strands' alleles.
static constexpr array<size_t AssemblyCounts::*, 8> STRAND_COUNTS{
    &AssemblyCounts::alleles, &AssemblyCounts::kept, &AssemblyCounts::dropped,
    &AssemblyCounts::refused, &AssemblyCounts::realign_failed, &AssemblyCounts::abut_joins,
    &AssemblyCounts::fill_joins, &AssemblyCounts::fill_bases};

/// Return those of `counts`.
static array<size_t, 8> strand_counts(const AssemblyCounts& counts) {
    array<size_t, 8> values;
    for (size_t i = 0; i < values.size(); ++i) {
        values[i] = counts.*STRAND_COUNTS[i];
    }
    return values;
}

/// Set those of `counts` to `values`.
static void set_strand_counts(AssemblyCounts& counts, const array<size_t, 8>& values) {
    for (size_t i = 0; i < values.size(); ++i) {
        counts.*STRAND_COUNTS[i] = values[i];
    }
}

optional<SpanRefusal> AssemblyProposer::file_run(
        const Parts& parts, Unit& unit, const Span& span, const ScaffoldResult& built,
        vector<SiteProposals>& proposed, const function<void(SiteProposals&)>& build,
        AssemblyCounts& counts, ostream& report,
        const RealignRunner& run_tasks, bool* refused, PathCheck* check) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    const StagedSite& first = *span.sites.front();
    SiteProposals run{.run = span.run, .edits_between = span.edits_between};
    // A run is counted by what it files: its strands, their joins and their alleles only where
    // its site is filed.
    const array<size_t, 8> strands_before = strand_counts(counts);
    const size_t alleles_before = unit.alleles.size();
    run.proposals = propose_strands(
        parts, unit.name, span.label, first.record_key, span.sites,
        parts.sites->get_site_start(first.net),
        parts.sites->get_site_end(span.sites.back()->net), span.windows, built.alleles, counts,
        unit.alleles, report, run_tasks, nullptr, &run.refused, check, unit.divergent);
    if (refused != nullptr) {
        *refused = run.refused[0] || run.refused[1];
    }
    SpanRefusal why = SpanRefusal::none_kept;
    if (!run.proposals.empty()) {
        // What each strand is called as across the run: its bases across the window, with
        // the changes called at the edit sites between the sites.
        for (int strand = 0; strand < 2; ++strand) {
            if (const optional<Window>& window = span.windows[strand]) {
                const ScaffoldedAllele filed = as_called(parts, *window);
                AlleleProposal called{.record_key = first.record_key, .strand = strand,
                                      .allele = filed.bases, .walk = window->walk};
                const bool proposes = std::ranges::find(run.proposals, strand, &AlleleProposal::strand)
                                      != run.proposals.end();
                if (options.report && !proposes && filed.uncalled_reference + filed.uncalled_shortest > 0) {
                    report << "[vg call] assembly unit " << unit.name << " site " << span.label << " strand "
                           << strand << ": left as called, crossing sites with no call, "
                           << filed.uncalled_reference << " as the reference does and " << filed.uncalled_shortest
                           << " that it does not cross by the shortest walk" << (filed.uncalled_notes.empty() ? "" : ":")
                           << filed.uncalled_notes << endl;
                }
                if (filed.uncalled_reference > 0) {
                    // Its walk is the stand-in's, with the changes to it that make it these bases.
                    optional<Placement> placed = place_on_called_walk(
                        graph, window->walk, parts.sites->get_site_start(first.net),
                        parts.sites->get_site_end(span.sites.back()->net), filed.bases);
                    if (placed) {
                        called.edits = std::move(placed->edits);
                    } else {
                        called.walk.reset();
                    }
                }
                for (size_t i = 0; i < window->walk.size() && filed.uncalled_reference == 0; ++i) {
                    const string node = graph.get_sequence(window->walk[i]);
                    if (window->steps[i] != node) {
                        called.edits.push_back(AlleleEdit{.step = i, .at = 0,
                                                          .removed = node.size(),
                                                          .added = window->steps[i]});
                    }
                }
                run.called.push_back(std::move(called));
            }
        }
        StageTimer timed("unit " + unit.name + ": site made", 2.0);
        build(run);
        why = SpanRefusal::not_made;
    }
    if (run.site) {
        counts.unphased_edits += span.unphased_edits;
        if (options.report && span.unphased_edits > 0) {
            report << "[vg call] assembly unit " << unit.name << " site " << span.label << ": "
                   << span.unphased_edits << " edit sites with an unphased change called between"
                   << " its snarls, removed with them and written only where an assembled"
                   << " allele carries the change" << endl;
        }
        proposed.push_back(std::move(run));
        return std::nullopt;
    }
    set_strand_counts(counts, strands_before);
    unit.alleles.resize(alleles_before);
    return why;
}

unique_ptr<AssemblyProposer::Span> AssemblyProposer::grow(
        const Parts& parts, Unit& unit, const Selected& selected,
        const vector<ScaffoldContig>& contigs, Scaffolding& done,
        const array<optional<Window>, 2>& head_windows,
        const array<optional<Window>, 2>& tail_windows,
        const vector<const array<optional<Window>, 2>*>& windows,
        vector<SiteProposals>& proposed, const function<void(SiteProposals&)>& build,
        AssemblyCounts& counts, ostream& report,
        const RealignRunner& run_tasks) const {
    const ScaffoldResult& result = done.result;
    if (!result.moves[0] && !result.moves[1]) {
        return nullptr;
    }
    const PathPositionHandleGraph& graph = *parts.graph;
    const array<optional<Window>, 2>& given = *done.windows;
    // The sites whose outer bounds the moved bounds are at.
    array<size_t, 2> ends{done.members.front(), done.members.back()};
    SpanRefusal why = SpanRefusal::chain;
    bool found = true;
    for (int side = 0; side < 2; ++side) {
        if (const optional<ScaffoldBoundMove>& move = result.moves[side]) {
            const auto at = std::ranges::find_if(done.candidates[side], [&](const auto& candidate) {
                for (int strand = 0; strand < 2; ++strand) {
                    if (given[strand] && candidate.pair[strand] != move->pair[strand]) {
                        return false;
                    }
                }
                return true;
            });
            found = found && at != done.candidates[side].end();
            if (at != done.candidates[side].end()) {
                ends[side] = at->site;
            }
        }
    }
    // The windows of the sites the run now starts and ends at, and every window its nodes hold.
    array<array<optional<Window>, 2>, 2> moved_windows;
    vector<const array<optional<Window>, 2>*> all = windows;
    for (int side = 0; side < 2 && found; ++side) {
        if (result.moves[side]) {
            for (int strand = 0; strand < 2; ++strand) {
                moved_windows[side][strand] = window_of(parts, *selected.splicer, selected.walks,
                                                        *selected.top_level[ends[side]], strand);
            }
            all.insert(side == 0 ? all.begin() : all.end(), &moved_windows[side]);
        }
    }
    unique_ptr<Span> grown;
    if (found) {
        unordered_set<nid_t> window;
        for (const array<optional<Window>, 2>* both : all) {
            for (const optional<Window>& strand : *both) {
                if (strand) {
                    window.insert(strand->nodes.begin(), strand->nodes.end());
                }
            }
        }
        vector<size_t> chosen = done.members;
        if (result.moves[0]) {
            chosen.insert(chosen.begin(), ends[0]);
        }
        if (result.moves[1]) {
            chosen.push_back(ends[1]);
        }
        const optional<SiteRun> run =
            run_of(graph, *parts.phase_table, selected.top_level, selected.ends_of,
                   selected.starts, selected.uncalled, chosen, window, flank_bases,
                   unit.claimed, why,
                   crossing_of(graph, *parts.sites, selected.uncalled_sites));
        if (run) {
            grown = make_span(parts, *selected.splicer, selected, *run,
                              result.moves[0] ? moved_windows[0] : head_windows,
                              result.moves[1] ? moved_windows[1] : tail_windows, all);
            why = SpanRefusal::walk;
        }
    }
    // Where a strand's called bases are not the guide's: which strand, and where they differ.
    string unspelled;
    if (grown) {
        // Each strand's called bases across the grown run are the guide's between the bounds
        // its allele was built for.
        for (int strand = 0; strand < 2 && grown; ++strand) {
            const optional<ScaffoldedAllele>& allele = result.alleles[strand];
            if (!allele || !given[strand]) {
                continue;
            }
            const Window& guide = *given[strand];
            const string joined = guide.guide_before + called_bases(guide.steps) + guide.guide_after;
            if (!grown->windows[strand] || allele->end < allele->start
                || allele->end > joined.size()) {
                grown.reset();
                why = SpanRefusal::spelled;
                unspelled = "strand " + std::to_string(strand)
                            + " has no window or bounds on the guide";
                continue;
            }
            const string called = called_bases(grown->windows[strand]->steps);
            const std::string_view between =
                std::string_view(joined).substr(allele->start, allele->end - allele->start);
            if (called != between) {
                const size_t differ =
                    std::mismatch(called.begin(), called.end(), between.begin(), between.end()).first
                    - called.begin();
                grown.reset();
                why = SpanRefusal::spelled;
                unspelled = "strand " + std::to_string(strand) + " called "
                            + std::to_string(called.size()) + " bases, guide " + std::to_string(between.size()) + " from "
                            + std::to_string(allele->start) + ", first difference at "
                            + std::to_string(differ);
            }
        }
    }
    if (grown) {
        PathCheck check{.scaffolded = [&]() {
            return scaffold(parts, selected, contigs, grown->label, grown->run.members, grown->windows)
                .result.alleles;
        }, .unopposed = done.unopposed};
        if (const optional<SpanRefusal> refused = file_run(parts, unit, *grown, result, proposed,
                                                           build, counts, report, run_tasks, nullptr,
                                                           done.traced ? &check : nullptr)) {
            grown.reset();
            why = *refused;
        }
    }
    if (options.report) {
        report << "[vg call] assembly unit " << unit.name << " site " << done.label
               << ": bounds moved";
        for (int side = 0; side < 2; ++side) {
            if (result.moves[side]) {
                report << (side == 0 ? " start to " : " end to ")
                       << (found ? selected.top_level[ends[side]]->id : string("?"));
            }
        }
        if (grown) {
            report << ", made one site as " << grown->label << endl;
        } else {
            report << ", not made" << (unspelled.empty() ? "" : " (" + unspelled + ")")
                   << ", so scaffolded again with its bounds where they were" << endl;
        }
    }
    if (grown) {
        ++counts.grown;
        counts.grown_sites += grown->run.members.size();
        unit.claimed.insert(grown->run.members.begin(), grown->run.members.end());
        return grown;
    }
    ++counts.growth_refused[(size_t)why];
    // The site or run is scaffolded again with its bounds where they are.
    array<optional<ScaffoldGuide>, 2> guides;
    for (int strand = 0; strand < 2; ++strand) {
        if (given[strand]) {
            guides[strand] = ScaffoldGuide{given[strand]->guide_before,
                                           called_bases(given[strand]->steps),
                                           given[strand]->guide_after};
        }
    }
    done.result = scaffold_alleles(guides, contigs, {});
    restate_fills(parts, given, done.result.alleles);
    return nullptr;
}

optional<int64_t> pool_distance_of(const PoolUnit& a, const PoolUnit& b) {
    if (a.path.empty() || a.path != b.path) {
        return nullopt;
    }
    return std::max<int64_t>({0, b.start - a.end, a.start - b.end});
}

vector<vector<size_t>> united(const vector<vector<size_t>>& groups, size_t count) {
    vector<size_t> root(count);
    std::iota(root.begin(), root.end(), 0);
    std::function<size_t(size_t)> find = [&](size_t x) { return root[x] == x ? x : root[x] = find(root[x]); };
    for (const vector<size_t>& group : groups) {
        for (const size_t one : group) {
            const size_t a = find(group.front());
            const size_t b = find(one);
            root[std::max(a, b)] = std::min(a, b);
        }
    }
    map<size_t, vector<size_t>> components;
    for (size_t u = 0; u < count; ++u) {
        components[find(u)].push_back(u);
    }
    vector<vector<size_t>> pools;
    for (auto& [first, members] : components) {
        if (members.size() > 1) {
            pools.push_back(std::move(members));
        }
    }
    return pools;
}

/// Return what the links between units `a` and `b` show (see `pool_units`): their counts each
/// way, their shares of the smaller unit's reads, the units' distance, and whether they pool.
static PoolLink judge_link(const vector<PoolUnit>& units,
                           const map<pair<size_t, size_t>, size_t>& links, size_t a, size_t b,
                           double fraction, const optional<int64_t>& distance) {
    PoolLink link{.a = a, .b = b};
    const auto count = [&links](size_t x, size_t y) {
        const auto at = links.find({x, y});
        return at == links.end() ? size_t(0) : at->second;
    };
    link.a_from_b = count(a, b);
    link.b_from_a = count(b, a);
    const size_t smaller = std::min(units[a].reads, units[b].reads);
    link.a_share = smaller == 0 ? 0.0 : (double)link.a_from_b / (double)smaller;
    link.b_share = smaller == 0 ? 0.0 : (double)link.b_from_a / (double)smaller;
    link.distance = pool_distance_of(units[a], units[b]);
    if (link.a_share < fraction && link.b_share < fraction) {
        link.why_not = "links below the share both ways";
    } else if (link.a_share < fraction || link.b_share < fraction) {
        link.why_not = "links below the share one way";
    } else if (distance && !link.distance) {
        link.why_not = "not on one reference path";
    } else if (distance && *link.distance > *distance) {
        link.why_not = "too far apart";
    } else {
        link.linked = true;
    }
    return link;
}

vector<vector<size_t>> pool_units(const vector<PoolUnit>& units,
                                  const map<pair<size_t, size_t>, size_t>& links,
                                  double fraction, const optional<int64_t>& distance,
                                  vector<PoolLink>& found) {
    found.clear();
    // Each pair with links either way, once.
    std::set<pair<size_t, size_t>> pairs;
    for (const auto& [ends, count] : links) {
        if (count > 0 && ends.first != ends.second) {
            pairs.emplace(std::min(ends.first, ends.second), std::max(ends.first, ends.second));
        }
    }
    vector<vector<size_t>> linked;
    for (const auto& [a, b] : pairs) {
        PoolLink link = judge_link(units, links, a, b, fraction, distance);
        if (link.linked) {
            linked.push_back({a, b});
        }
        found.push_back(std::move(link));
    }
    return united(linked, units.size());
}

string pool_link_line(const vector<PoolUnit>& units, const PoolLink& link) {
    std::ostringstream line;
    line << std::fixed << std::setprecision(3);
    const PoolUnit& a = units[link.a];
    const PoolUnit& b = units[link.b];
    line << "[vg call] assembly: pool links " << a.name << " (" << a.reads << " reads) and " << b.name << " ("
         << b.reads << " reads): " << link.a_from_b << " reads of " << b.name << " with a secondary on "
         << a.name << " (" << link.a_share << " of the smaller unit's reads), " << link.b_from_a
         << " the other way (" << link.b_share << "); distance ";
    if (link.distance.has_value()) {
        line << *link.distance << " bp on " << a.path;
    } else {
        line << "none, on " << (a.path.empty() ? "no path" : a.path) << " and " << (b.path.empty() ? "no path" : b.path);
    }
    line << ": " << (link.linked ? "pooled" : "not pooled, " + link.why_not);
    return line.str();
}

vector<double> own_shares(const vector<vector<string>>& unitig_reads,
                          const unordered_set<string>& own) {
    vector<double> shares;
    for (const vector<string>& reads : unitig_reads) {
        const auto count = std::ranges::count_if(reads, [&](const string& name) {
            return own.contains(name);
        });
        shares.push_back(reads.empty() ? 0.0 : (double)count / (double)reads.size());
    }
    return shares;
}

map<string, ContigUse> contig_uses(const ScaffoldResult& result,
                                   const unordered_map<string, size_t>& lengths) {
    map<string, ContigUse> uses;
    for (const optional<ScaffoldedAllele>& allele : result.alleles) {
        if (!allele) {
            continue;
        }
        for (const ScaffoldInterval& piece : allele->provenance) {
            // The source is the contig's name with its orientation, `+` or `-`, and its
            // coordinates are in that orientation.
            if (!piece.from_contig || piece.to <= piece.from || piece.source.size() < 2) {
                continue;
            }
            const string name = piece.source.substr(0, piece.source.size() - 1);
            ContigUse& use = uses[name];
            use.bases += piece.to - piece.from;
            int64_t from = piece.source_from + piece.source_cut;
            int64_t to = piece.source_to + piece.source_cut;
            if (const auto length = lengths.find(name);
                piece.source.back() == '-' && length != lengths.end()) {
                from = int64_t(length->second) - piece.source_to - piece.source_cut;
                to = int64_t(length->second) - piece.source_from - piece.source_cut;
            }
            use.pieces.emplace_back(from, to);
        }
    }
    return uses;
}

/// Return whether two sites' uses of one contig take stretches of it that overlap by
/// `SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1` bases or more, enough for a flank landing.
static bool stretches_overlap(const ContigUse& a, const ContigUse& b) {
    const int64_t least = SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1;
    for (const auto& [a_from, a_to] : a.pieces) {
        for (const auto& [b_from, b_to] : b.pieces) {
            if (std::min(a_to, b_to) - std::max(a_from, b_from) >= least) {
                return true;
            }
        }
    }
    return false;
}

vector<vector<string>> contigs_given_elsewhere(const vector<map<string, ContigUse>>& uses) {
    vector<std::set<string>> barred(uses.size());
    for (size_t i = 0; i < uses.size(); ++i) {
        for (size_t j = i + 1; j < uses.size(); ++j) {
            for (const auto& [name, at_i] : uses[i]) {
                const auto at_j = uses[j].find(name);
                if (at_j != uses[j].end() && stretches_overlap(at_i, at_j->second)) {
                    // The site with fewer of its bases gives it up, the later one on a tie.
                    barred[at_j->second.bases > at_i.bases ? i : j].insert(name);
                }
            }
        }
    }
    vector<vector<string>> elsewhere;
    for (const std::set<string>& names : barred) {
        elsewhere.emplace_back(names.begin(), names.end());
    }
    return elsewhere;
}

vector<vector<ScaffoldContig>> AssemblyProposer::rescaffold_apart(
    const Parts& parts, const Selected& selected, const vector<StagedSite*>& sites,
    const Unit& unit, const vector<ScaffoldContig>& contigs, vector<Scaffolding>& done,
    AssemblyCounts& counts) const {
    const size_t members = unit.members.size();
    vector<vector<ScaffoldContig>> site_contigs(members, contigs);
    unordered_map<string, size_t> lengths;
    for (const ScaffoldContig& contig : contigs) {
        lengths[contig.name] = contig.bases.size();
    }
    // The contigs each site has given up so far.
    vector<unordered_set<string>> barred(members);
    for (size_t round = 0; round < members; ++round) {
        vector<map<string, ContigUse>> given;
        for (size_t k = 0; k < members; ++k) {
            // The paths of a site take pieces, which are no contigs of the others'.
            given.push_back(done[k].traced ? map<string, ContigUse>()
                                           : contig_uses(done[k].result, lengths));
        }
        const vector<vector<string>> elsewhere = contigs_given_elsewhere(given);
        if (std::ranges::all_of(elsewhere, [](const vector<string>& names) { return names.empty(); })) {
            break;
        }
        for (size_t k = 0; k < members; ++k) {
            if (elsewhere[k].empty()) {
                continue;
            }
            barred[k].insert(elsewhere[k].begin(), elsewhere[k].end());
            ++counts.partition_rescaffolds;
            site_contigs[k].clear();
            std::ranges::copy_if(contigs, std::back_inserter(site_contigs[k]),
                                 [&](const ScaffoldContig& contig) {
                                     return !barred[k].contains(contig.name);
                                 });
            done[k] = scaffold(parts, selected, site_contigs[k], sites[unit.members[k]]->id,
                               {unit.top_members[k]}, unit.windows[k]);
        }
    }
    return site_contigs;
}

string AssemblyProposer::surely_called(const Parts& parts, const Selected& selected,
                                       const unordered_set<size_t>& crossed,
                                       const Window& window) const {
    string called;
    // The end bound of the site with no call that the walk is in.
    optional<handle_t> until;
    for (size_t i = 0; i < window.walk.size(); ++i) {
        const handle_t& node = window.walk[i];
        const auto entering = selected.uncalled_sites.find(node);
        if (!until && entering != selected.uncalled_sites.end()
            && crossed.contains(entering->second->record_key)) {
            until = parts.sites->get_site_end(entering->second->net);
        }
        const auto edits = selected.edits_on.find(parts.graph->get_id(node));
        const bool unsure = until
                            || (edits != selected.edits_on.end()
                                && std::ranges::any_of(edits->second, [&](const StagedSite* edit) {
                                       return parts.phase_table->rendered(edit->record_key) == nullptr
                                              && (edit->genotype.empty()
                                                  || std::ranges::any_of(edit->genotype, [&](int allele) {
                                                         return allele != edit->alleles.ref_allele;
                                                     }));
                                   }));
        if (until == node) {
            until.reset();
        }
        if (i > 0 && i + 1 < window.walk.size()) {
            called += unsure ? string(window.steps[i].size(), 'N') : window.steps[i];
        }
    }
    return called;
}

RunLengthCounts AssemblyProposer::keep_run_lengths(
        const Parts& parts, const Selected& selected, const unordered_set<size_t>& crossed,
        const array<optional<Window>, 2>& windows, array<optional<ScaffoldedAllele>, 2>& alleles,
        const array<optional<ScaffoldBoundPair>, 2>& moves) const {
    RunLengthCounts lengths;
    if (options.homopolymer_min_run == 0 || !windows[0] || !windows[1]) {
        return lengths;
    }
    // The assembler's reads miscount long runs, and nothing after this corrects them.
    StageTimer timed("alleles' run lengths", 2.0);
    array<string, 2> called;
    for (int strand = 0; strand < 2; ++strand) {
        called[strand] = surely_called(parts, selected, crossed, *windows[strand]);
        // The assembly does not have what is called of a flank up to a moved bound.
        const size_t start = windows[strand]->guide_before.size();
        const size_t end = start + called_bases(windows[strand]->steps).size();
        if (moves[0]) {
            called[strand].insert(0, start - (*moves[0])[strand], 'N');
        }
        if (moves[1]) {
            called[strand].append((*moves[1])[strand] - end, 'N');
        }
    }
    for (optional<ScaffoldedAllele>& allele : alleles) {
        if (!allele || allele->contig_bases == 0) {
            continue;
        }
        // Where each stretch ends, before and after.
        vector<size_t> ends;
        for (const ScaffoldInterval& stretch : allele->provenance) {
            ends.push_back(stretch.to);
        }
        allele->bases = keep_called_run_lengths(
            allele->bases, called,
            {align_anchored(called[0], allele->bases), align_anchored(called[1], allele->bases)},
            options.homopolymer_min_run, lengths, &ends);
        for (size_t k = 0; k < ends.size(); ++k) {
            allele->provenance[k].from = k == 0 ? 0 : ends[k - 1];
            allele->provenance[k].to = ends[k];
        }
    }
    return lengths;
}

array<ScaffoldGuide, 2> AssemblyProposer::guides_of(const array<optional<Window>, 2>& windows) {
    array<ScaffoldGuide, 2> guides;
    for (int strand = 0; strand < 2; ++strand) {
        const Window& window = *windows[strand];
        guides[strand] = ScaffoldGuide{window.guide_before, called_bases(window.steps),
                                       window.guide_after, window.path_starts, window.path_ends};
    }
    return guides;
}

optional<size_t> AssemblyProposer::flank_to_unit(const Parts& parts, const Selected& selected,
                                                 const Window& window, const StagedSite& outer,
                                                 int strand, bool after,
                                                 const vector<unordered_set<nid_t>>& units,
                                                 size_t own) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    size_t clear = after ? window.end_bound : window.start_bound;
    bool reached = false;
    walk_on(graph, *selected.splicer, selected.walks.entered, selected.walks.edits_on,
            after ? window.walk.back() : graph.flip(window.walk.front()), strand, &outer,
            [&](handle_t node, const string& bases) {
                for (size_t u = 0; u < units.size() && !reached; ++u) {
                    reached = u != own && units[u].contains(graph.get_id(node));
                }
                clear += reached ? 0 : bases.size();
                return !reached && clear < flank_bases;
            }, nullptr, selected.walks.cross);
    return reached ? std::optional<size_t>(clear) : std::nullopt;
}

bool better_paths(const PoolPaths& moved, const PoolPaths& paths) {
    auto rank = [](const PoolPaths& of) {
        const auto lacking = std::ranges::count_if(of.units, [](const UnitPaths& unit) {
            return !unit.declined.empty();
        });
        return tuple(!of.declined.empty(), lacking, of.cost);
    };
    const auto [none, lacking, cost] = rank(moved);
    const auto [was_none, was_lacking, was_cost] = rank(paths);
    return !none && lacking < (long)moved.units.size()
           && (was_none || lacking < was_lacking || (lacking == was_lacking && cost + 1e-6 < was_cost));
}

/// Return how many bases of each strand's flank, before the unit (first) and after it, come before the
/// stretch of it that is most like a unitig or contig (`PathHit::alike`), or nothing for a flank that is
/// like none: 0 where that is near enough to the unit for a path to end there (`trace_unit`), or where the
/// chromosome ends. Another copy's unitig can align nearer to the unit, but is not as much like the flank.
static array<array<optional<size_t>, 2>, 2> flanks_unlike(const vector<NamedBases>& assembled,
                                                          const array<ScaffoldGuide, 2>& guides,
                                                          const PathAligner& align,
                                                          const UnitPathOptions& options) {
    array<array<optional<size_t>, 2>, 2> unlike;
    vector<NamedBases> flanks;
    for (int side = 0; side < 2; ++side) {
        const bool at_end = std::ranges::all_of(guides, [&](const ScaffoldGuide& guide) {
            return (side == 0 ? guide.path_starts : guide.path_ends)
                   && (side == 0 ? guide.before : guide.after).size() < options.min_overlap;
        });
        for (int strand = 0; strand < 2; ++strand) {
            if (at_end) {
                unlike[side][strand] = 0;
                continue;
            }
            const string& flank = side == 0 ? guides[strand].before : guides[strand].after;
            const size_t near = std::min(options.near_flank, flank.size());
            flanks.emplace_back(std::to_string(side) + std::to_string(strand),
                                side == 0 ? flank.substr(flank.size() - near) : flank.substr(0, near));
        }
    }
    if (flanks.empty()) {
        return unlike;
    }
    array<array<size_t, 2>, 2> most{};
    for (const PathHit& hit : align(flanks, assembled)) {
        const auto [from, to] = hit.alike();
        if (to - from < options.min_overlap) {
            continue;
        }
        const int side = hit.query[0] - '0', strand = hit.query[1] - '0';
        const size_t alike = hit.like(from, to);
        const size_t beyond = side == 0 ? hit.query_length - to : from;
        const size_t out = beyond <= options.end_slack ? 0 : beyond;
        if (alike > most[side][strand] || (alike == most[side][strand] && out < unlike[side][strand].value_or(out))) {
            most[side][strand] = alike;
            unlike[side][strand] = out;
        }
    }
    return unlike;
}

optional<GrownGuides> grown_to_assembly(const UnitigGraph& graph, const vector<NamedBases>& contigs,
                                        const array<ScaffoldGuide, 2>& guides,
                                        const array<vector<BoundCandidate>, 2>& candidates,
                                        const PathAligner& align, const UnitPathOptions& options) {
    vector<NamedBases> assembled;
    for (const auto& [name, bases] : graph.unitigs) {
        assembled.emplace_back(name + "+", bases);
        assembled.emplace_back(name + "-", reverse_complement(bases));
    }
    assembled.insert(assembled.end(), contigs.begin(), contigs.end());
    GrownGuides grown{.guides = guides};
    while (!assembled.empty()) {
        const auto unlike = flanks_unlike(assembled, grown.guides, align, options);
        bool moved = false;
        for (int side = 0; side < 2; ++side) {
            if (!unlike[side][0] || !unlike[side][1]) {
                return nullopt;
            }
            if (*unlike[side][0] == 0 && *unlike[side][1] == 0) {
                continue;
            }
            // The first place at which both strands are past what is unlike the assembly.
            const auto place = std::ranges::find_if(candidates[side], [&](const BoundCandidate& at) {
                for (int strand = 0; strand < 2; ++strand) {
                    const ScaffoldGuide& guide = grown.guides[strand];
                    const size_t start = guide.before.size(), end = start + guide.called.size();
                    const size_t all = end + guide.after.size();
                    if (side == 0 ? at.pair[strand] + *unlike[side][strand] > start
                                  : at.pair[strand] < end + *unlike[side][strand] || at.pair[strand] > all) {
                        return false;
                    }
                }
                return true;
            });
            if (place == candidates[side].end()) {
                return nullopt;
            }
            for (int strand = 0; strand < 2; ++strand) {
                ScaffoldGuide& guide = grown.guides[strand];
                if (side == 0) {
                    guide.called.insert(0, guide.before, place->pair[strand]);
                    guide.before.resize(place->pair[strand]);
                } else {
                    const size_t more = place->pair[strand] - guide.before.size() - guide.called.size();
                    guide.called.append(guide.after, 0, more);
                    guide.after.erase(0, more);
                }
            }
            grown.moves[side] = place->pair;
            moved = true;
        }
        if (!moved) {
            break;
        }
    }
    return grown.moves[0] || grown.moves[1] ? optional<GrownGuides>(std::move(grown)) : nullopt;
}

/// Return where `moves` are, as the report says it: how far on each strand from the bounds of
/// `guides`.
static string moves_text(const array<optional<ScaffoldBoundPair>, 2>& moves,
                         const array<ScaffoldGuide, 2>& guides) {
    std::ostringstream text;
    for (int side = 0; side < 2; ++side) {
        if (moves[side]) {
            const auto by = [&](int strand) {
                const size_t start = guides[strand].before.size(), at = (*moves[side])[strand];
                return side == 0 ? start - at : at - start - guides[strand].called.size();
            };
            text << (side == 0 ? " its start by " : " its end by ") << by(0) << ',' << by(1);
        }
    }
    return text.str();
}

/// Return what a report says of a unit that was looked at grown to `moves`, and whether it stays so.
static string growth_text(const array<optional<ScaffoldBoundPair>, 2>& moves, const array<ScaffoldGuide, 2>& guides,
                          bool better, double cost, double was) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(1) << ": its assembly does not have what is called next to it, so it "
         << (better ? "grows," : "was looked at grown but does not grow,") << moves_text(moves, guides)
         << "; cost " << cost << " against " << was;
    return text.str();
}

void AssemblyProposer::trace_pool(const Parts& parts, const vector<StagedSite*>& sites,
                                  const Selected& selected, const vector<Unit*>& pool, const vector<Assembly>& assemblies,
                                  ostream& report, const RealignRunner& run_tasks) const {
    if (options.builder != AlleleBuilder::graph || assemblies.size() != 1
        || assemblies.front().strand || !assemblies.front().result.error.empty()) {
        return;
    }
    const ReadAssembler::Contigs& assembled = assemblies.front().result;
    // The units that are one site or run, called on both strands, with what is known of each.
    struct Traced {
        Unit* unit;
        array<ScaffoldGuide, 2> guides;
        // The bases taken off the start of each strand's flank before it.
        array<size_t, 2> cut{0, 0};
        // Where its bounds moved, on its strands' whole flanks.
        array<optional<ScaffoldBoundPair>, 2> moves;
    };
    vector<Traced> together;
    vector<unordered_set<nid_t>> itself;
    for (const Unit* unit : pool) {
        itself.push_back(nodes_between_flanks(parts, sites, *unit));
    }
    for (size_t p = 0; p < pool.size(); ++p) {
        Unit& unit = *pool[p];
        const array<optional<Window>, 2>* windows =
            unit.span ? &unit.span->windows : unit.members.size() == 1 ? &unit.windows.front() : nullptr;
        string why = windows == nullptr ? "it is not one site or run"
                     : !(*windows)[0] || !(*windows)[1] ? "it is not called on both strands" : "";
        Traced one{.unit = &unit};
        if (why.empty()) {
            // Nothing like a flank is charged for, so a flank stops where another unit starts.
            one.guides = guides_of(*windows);
            const array<const StagedSite*, 2> outer{
                unit.span ? unit.span->sites.front() : sites[unit.members.front()],
                unit.span ? unit.span->sites.back() : sites[unit.members.front()]};
            for (int strand = 0; strand < 2; ++strand) {
                const Window& window = *(*windows)[strand];
                for (const bool after : {false, true}) {
                    const optional<size_t> clear = flank_to_unit(parts, selected, window, *outer[after],
                                                                 strand, after, itself, p);
                    string& guide = after ? one.guides[strand].after : one.guides[strand].before;
                    if (!clear || *clear >= guide.size()) {
                        continue;
                    }
                    report << "[vg call] assembly unit " << unit.name << " strand " << strand
                           << ": its flank " << (after ? "after" : "before") << " it stops after "
                           << *clear << " of " << guide.size()
                           << " bases, where another unit assembled with it is" << endl;
                    one.cut[strand] += after ? 0 : guide.size() - *clear;
                    guide = after ? guide.substr(0, *clear) : guide.substr(guide.size() - *clear);
                    (after ? one.guides[strand].path_ends : one.guides[strand].path_starts) = false;
                    if (*clear < UnitPathOptions().min_overlap) {
                        // The end of the graph's paths would be taken for that of a chromosome.
                        why = "another unit is next to it";
                    }
                }
            }
        }
        if (!why.empty()) {
            report << "[vg call] assembly unit " << unit.name << ": its paths are found without those"
                   << " of the units assembled with it, as " << why << endl;
            continue;
        }
        unit.pool_windows = windows;
        together.push_back(std::move(one));
    }
    vector<NamedBases> named;
    for (int haplotype = 0; haplotype < 2; ++haplotype) {
        for (const auto& [name, bases] : assembled.haplotypes[haplotype]) {
            named.emplace_back("hap" + std::to_string(haplotype + 1) + ":" + name, bases);
        }
    }
    const PathAligner align = minimap2_aligner(pool.front()->directory, omp_get_max_threads());
    const UnitPathOptions how = path_options(options, assemblies.front().directory);
    TailGraphs graphs{.graph = assembled.unitigs};
    if (together.size() > 1) {
        graphs = pool.front()->trimmed->of(assembled.unitigs, [&]() {
            return tails_left_off(assembled.unitigs, align, pool.front()->directory, how, options.hifi,
                                  "[vg call] assembly: pool of " + together.front().unit->name, report);
        });
    }
    UnitigGraph graph = std::move(graphs.graph);
    // Grow a unit to where the assembly has what is called next to it, and return whether it did.
    auto grow = [&](Traced& one) {
        // The candidates' places are on the whole flanks.
        const vector<size_t> members = one.unit->span ? one.unit->span->run.members
                                                      : vector<size_t>{one.unit->top_members.front()};
        size_t stopped = 0;
        array<vector<BoundCandidate>, 2> candidates =
            candidates_of(parts, selected, members, *one.unit->pool_windows, stopped, true);
        for (vector<BoundCandidate>& side : candidates) {
            std::erase_if(side, [&](const BoundCandidate& at) {
                return at.pair[0] < one.cut[0] || at.pair[1] < one.cut[1];
            });
            for (BoundCandidate& at : side) {
                at.pair = {at.pair[0] - one.cut[0], at.pair[1] - one.cut[1]};
            }
        }
        try {
            if (optional<GrownGuides> grown = grown_to_assembly(graph, named, one.guides, candidates, align)) {
                report << "[vg call] assembly unit " << one.unit->name << ": its assembly does not have what is"
                       << " called next to it, so it is also looked at grown," << moves_text(grown->moves, one.guides)
                       << endl;
                one.guides = std::move(grown->guides);
                one.moves = grown->moves;
                for (optional<ScaffoldBoundPair>& move : one.moves) {
                    if (move) {
                        *move = {(*move)[0] + one.cut[0], (*move)[1] + one.cut[1]};
                    }
                }
                return true;
            }
        } catch (const std::exception& error) {
            report << "[vg call] assembly unit " << one.unit->name << ": " << reason_of(error) << endl;
        }
        return false;
    };
    auto search = [&](const vector<Traced>& units) {
        unordered_set<string> own;
        vector<array<ScaffoldGuide, 2>> guides;
        for (const Traced& one : units) {
            own.insert(one.unit->own_reads.begin(), one.unit->own_reads.end());
            guides.push_back(one.guides);
        }
        graph.share = own_shares(assembled.unitig_reads, own);
        const auto start = std::chrono::steady_clock::now();
        PoolPaths found;
        try {
            found = trace_units(graph, named, guides, align, how);
            report << overlap_lines(found.unlinked, "[vg call] assembly: pool of "
                                                        + units.front().unit->name);
        } catch (const std::exception& error) {
            found.declined = reason_of(error);
        }
        const std::chrono::duration<double> took = std::chrono::steady_clock::now() - start;
        std::ostringstream line;
        line << std::fixed << std::setprecision(1) << "[vg call] assembly: paths of "
             << units.size() << " units together, " << units.front().unit->name << " first: "
             << (found.declined.empty() ? "found" : found.declined) << "; unitigs "
             << graph.unitigs.size() << "; cost " << found.cost << "; proved " << found.proved
             << (found.proved || !found.declined.empty() ? ""
                 : ", " + std::to_string((size_t)std::ceil(found.cost - found.least))
                       + " above the least there could be")
             << "; searched apart";
        for (const int units : found.groups) {
            line << ' ' << units;
        }
        line << "; spent " << std::scientific << found.spent << std::fixed << " in " << found.matchings
             << " matchings"
             << "; open unitigs " << found.open_unitigs << ',' << found.open_bases
             << "; shared unitigs " << found.shared_unitigs << ',' << found.shared_bases
             << "; joins by reads " << (how.joining_reads ? "on" : "off") << "; "
             << took.count() << " s" << endl;
        report << line.str();
        return found;
    };
    // A unit that has no paths is left out and the rest searched again, so that they are not charged for
    // what it leaves. One whose paths were not found may have some, so its reads still count.
    auto search_all = [&](vector<Traced> together, optional<size_t> open) {
        bool looked = false;
        while (together.size() > 1) {
            PoolPaths found = search(together);
            if (!looked) {
                looked = true;
                vector<Traced> grown = together;
                bool any = false;
                for (Traced& one : grown) {
                    any = grow(one) || any;
                }
                if (any) {
                    PoolPaths moved = search(grown);
                    const bool better = better_paths(moved, found);
                    report << "[vg call] assembly: pool of " << together.front().unit->name << ": the units are "
                           << (better ? "grown" : "left as they are") << endl;
                    if (better) {
                        together = std::move(grown);
                        found = std::move(moved);
                    }
                }
            }
            if (!found.declined.empty() || found.units.size() != together.size()) {
                break;
            }
            vector<Traced> rest;
            for (size_t u = 0; u < together.size(); ++u) {
                if (found.units[u].declined != "nopath") {
                    rest.push_back(std::move(together[u]));
                }
            }
            if (rest.size() == together.size()) {
                for (size_t u = 0; u < rest.size(); ++u) {
                    UnitPaths& paths = found.units[u];
                    if (!paths.declined.empty()) {
                        report << "[vg call] assembly unit " << rest[u].unit->name << ": its paths are found without"
                               << " those of the units assembled with it, as together they are "
                               << paths.declined << endl;
                        continue;
                    }
                    for (int strand = 0; strand < 2; ++strand) {
                        if (optional<ScaffoldedAllele>& allele = paths.alleles[strand]) {
                            allele->start += rest[u].cut[strand];
                            allele->end += rest[u].cut[strand];
                        }
                    }
                    if (open) {
                        rest[u].unit->pool_open[*open] = FoundPaths{.paths = std::move(paths), .moves = rest[u].moves};
                        continue;
                    }
                    rest[u].unit->pool_moves = rest[u].moves;
                    rest[u].unit->pool_paths = std::move(paths);
                }
                break;
            }
            together = std::move(rest);
        }
    };
    search_all(together, nullopt);
    for (Unit* unit : pool) {
        unit->pool_open.assign(graphs.with_open.size(), nullopt);
    }
    for (size_t open = 0; open < graphs.with_open.size(); ++open) {
        report << "[vg call] assembly: pool of " << pool.front()->name << ": its paths are also looked for with set "
               << open + 1 << " of " << graphs.with_open.size() << " of the " << graphs.open
               << " joins of ends without tails that reads leave open" << endl;
        graph = without_tails(assembled.unitigs, graphs.with_open[open]);
        const auto start = std::chrono::steady_clock::now();
        try {
            search_all(together, open);
            report << "[vg call] assembly: pool of " << pool.front()->name << " with open joins " << open + 1
                   << ": looked for in " << since(start) << endl;
        } catch (const std::exception& error) {
            // The paths without them are still good.
            report << "[vg call] assembly: pool of " << pool.front()->name << " with its open joins: "
                   << reason_of(error) << endl;
        }
    }
    if (graphs.with_open.empty()) {
        return;
    }
    vector<Unit*> traced;
    std::ranges::copy_if(pool, std::back_inserter(traced), [](const Unit* unit) { return unit->pool_paths.has_value(); });
    vector<map<string, size_t>> without;
    vector<optional<map<string, size_t>>> with(traced.size());
    vector<optional<OpenSet>> best(traced.size());
    for (size_t u = 0; u < traced.size(); ++u) {
        Unit& unit = *traced[u];
        without.push_back(unit.pool_paths->taken);
        const vector<size_t> members = unit.span ? unit.span->run.members : vector<size_t>{unit.top_members.front()};
        best[u] = best_with_open(parts, selected, members, *unit.pool_windows,
                                 FoundPaths{.paths = *unit.pool_paths, .moves = unit.pool_moves}, unit.pool_open, run_tasks,
                                 "[vg call] assembly unit " + unit.name + " site "
                                     + (unit.span ? unit.span->label : sites[unit.members.front()]->id),
                                 report);
        if (best[u]) {
            with[u] = unit.pool_open[best[u]->best]->paths.taken;
        }
    }
    const vector<char> keeps = keeping_choices(without, with, [&](const string& unitig, const vector<size_t>& back) {
        report << "[vg call] assembly: pool of " << pool.front()->name << ": its units take " << unitig
               << " more than twice, so these go back to their paths without open joins:";
        for (const size_t u : back) {
            report << ' ' << traced[u]->name;
        }
        report << endl;
    });
    for (size_t u = 0; u < traced.size(); ++u) {
        if (keeps[u]) {
            FoundPaths& chosen = *traced[u]->pool_open[best[u]->best];
            mark_near_sets(chosen.paths, assembled.unitigs, graphs.with_open, best[u]->best, best[u]->near,
                           "[vg call] assembly unit " + traced[u]->name, report);
            traced[u]->pool_paths = std::move(chosen.paths);
            traced[u]->pool_moves = chosen.moves;
        }
        traced[u]->pool_open.clear();
    }
}

AssemblyProposer::Scaffolding AssemblyProposer::trace(
        const Parts& parts, const Selected& selected, const Unit& unit,
        const vector<ScaffoldContig>& contigs, const string& label, const vector<size_t>& members,
        const unordered_set<size_t>& crossed, const array<optional<Window>, 2>& windows,
        AssemblyCounts& counts, ostream& report, const RealignRunner& run_tasks) const {
    FoundPaths chosen;
    // The same with each set of the joins that reads leave open.
    vector<optional<FoundPaths>> with_open;
    vector<TailJoins> open_sets;
    UnitPaths& paths = chosen.paths;
    RunLengthCounts lengths;
    const bool with_pool = unit.pool_paths && unit.pool_windows == &windows;
    array<optional<ScaffoldBoundPair>, 2>& moves = chosen.moves;
    array<vector<BoundCandidate>, 2> candidates;
    size_t stopped = 0;
    if (windows[0] && windows[1]) {
        candidates = candidates_of(parts, selected, members, windows, stopped, true);
    }
    if (with_pool) {
        paths = *unit.pool_paths;
        moves = unit.pool_moves;
    } else if (unit.assemblies.size() != 1 || unit.assemblies.front().strand) {
        paths.declined = "strands_apart";
    } else if (!windows[0] || !windows[1]) {
        paths.declined = "one_strand";
    } else {
        StageTimer timed("unit " + unit.name + ": paths traced", 2.0);
        array<ScaffoldGuide, 2> guides = guides_of(windows);
        vector<NamedBases> named;
        for (const ScaffoldContig& contig : contigs) {
            named.emplace_back(contig.name, contig.bases);
        }
        const PathAligner align = minimap2_aligner(unit.directory, omp_get_max_threads());
        const UnitPathOptions how = path_options(options, unit.assemblies.front().directory);
        // The paths through a graph, of the unit as it stands or grown.
        auto search = [&](const UnitigGraph& graph, const string& about) {
            FoundPaths found{.paths = trace_unit(graph, named, guides, align, how)};
            try {
                if (optional<GrownGuides> grown = grown_to_assembly(graph, named, guides, candidates, align)) {
                    UnitPaths moved = trace_unit(graph, named, grown->guides, align, how);
                    const bool better = better_paths(PoolPaths{.units = {moved}, .cost = moved.cost},
                                                     PoolPaths{.units = {found.paths}, .cost = found.paths.cost});
                    report << about << " site " << label
                           << growth_text(grown->moves, guides, better, moved.cost, found.paths.cost) << endl;
                    if (better) {
                        found = FoundPaths{.paths = std::move(moved), .moves = grown->moves};
                    }
                }
            } catch (const std::exception& error) {
                // The paths of the unit as it stands are still good.
                report << about << ": not looked at grown: " << reason_of(error) << endl;
            }
            return found;
        };
        const string about = "[vg call] assembly unit " + unit.name;
        try {
            const UnitigGraph& assembled = unit.assemblies.front().result.unitigs;
            TailGraphs graphs = unit.trimmed->of(assembled, [&]() {
                return tails_left_off(assembled, align, unit.directory, how, options.hifi, about, report);
            });
            chosen = search(graphs.graph, about);
            report << overlap_lines(paths.unlinked, about);
            open_sets = std::move(graphs.with_open);
            for (const TailJoins& joins : open_sets) {
                with_open.emplace_back();
                const string set = about + " with open joins " + std::to_string(with_open.size());
                const auto start = std::chrono::steady_clock::now();
                try {
                    with_open.back() = search(without_tails(assembled, joins), set);
                    report << set << ": looked for in " << since(start) << endl;
                } catch (const std::exception& error) {
                    report << set << ": " << reason_of(error) << endl;
                }
            }
        } catch (const std::exception& error) {
            report << "[vg call] assembly unit " << unit.name << ": " << reason_of(error) << endl;
            paths.declined = "not_aligned";
        }
    }
    bool unopposed = false;
    if (!with_open.empty()) {
        if (const optional<OpenSet> best = best_with_open(parts, selected, members, windows, chosen, with_open, run_tasks,
                                                         "[vg call] assembly unit " + unit.name + " site " + label,
                                                         report)) {
            unopposed = !paths.declined.empty();
            chosen = std::move(*with_open[best->best]);
            mark_near_sets(chosen.paths, unit.assemblies.front().result.unitigs, open_sets, best->best, best->near,
                           "[vg call] assembly unit " + unit.name + " site " + label, report);
        }
    }
    if (with_pool && paths.open_shared > 0) {
        // Another unit could as well have a stretch of these alleles, so they do not say what
        // is on one strand on both sides of it.
        for (optional<ScaffoldedAllele>& allele : paths.alleles) {
            if (allele) {
                allele->one_piece = false;
            }
        }
    }
    const bool taken = paths.declined.empty();
    if (taken) {
        restate_fills(parts, windows, paths.alleles, moves);
        lengths = keep_run_lengths(parts, selected, crossed, windows, paths.alleles, moves);
    }
    if (taken) {
        ++counts.traced;
        counts.one_path += paths.one_path;
        counts.run_lengths += lengths;
    } else {
        ++counts.untraced[paths.declined];
    }
    std::ostringstream detail;
    detail << std::fixed << std::setprecision(1) << "result="
           << (!taken ? paths.declined : paths.one_path ? "one-path" : "taken")
           << ";worst=" << paths.worst << ";unused="
           << std::setprecision(3) << paths.unused << ";cost=" << paths.cost << ";next=";
    if (std::isfinite(paths.margin)) {
        detail << paths.margin;
    } else {
        detail << '.';
    }
    detail << ";joins=" << paths.joins << ";open-phase=" << paths.open_phase << ";open-order="
           << paths.open_order << ";open-unitigs=" << paths.open_unitigs << ',' << paths.open_bases;
    if (with_pool) {
        detail << ";open-shared=" << paths.open_shared << ',' << paths.open_shared_bases;
    }
    if (!paths.proved) {
        detail << ";unproved;least=" << paths.least << ";gap=" << paths.cost - paths.least;
    }
    detail << ";left-unitigs=" << paths.left_unitigs << ',' << paths.left_bases;
    for (size_t k = 0; k < paths.apart.size(); ++k) {
        detail << (k == 0 ? ";apart=" : ",") << paths.apart[k].first << ':' << paths.apart[k].second;
    }
    if (taken && (paths.left_out[0] > 0 || paths.left_out[1] > 0)) {
        detail << ";left-out=" << paths.left_out[0] << ',' << paths.left_out[1];
    }
    for (size_t k = 0; k < paths.bare_ends.size(); ++k) {
        // The strand, the end of the chromosome, and how far on the nearest telomere is.
        const UnitPaths::BareEnd& end = paths.bare_ends[k];
        detail << (k == 0 ? ";no-telomere=" : ",") << end.strand << (end.side == 0 ? ":start:" : ":end:");
        if (end.to_telomere) {
            detail << *end.to_telomere;
        } else {
            detail << (end.telomeres == 0 ? "none" : "apart");
        }
    }
    report << "[vg call] assembly: contig graph at " << label
           << (unit.divergent ? " (divergent unit)" : unit.repeat ? " (repeat unit)" : "")
           << ' ' << detail.str() << ";runs=" << lengths.same << ',' << lengths.taken << ','
           << lengths.left << endl;
    if (taken) {
        report << open_lines(paths, "[vg call] assembly unit " + unit.name + " site " + label);
    }
    const size_t marks = counts.unused.size();
    mark(parts, *selected.top_level[members.front()], *selected.top_level[members.back()],
         MarkKind::unit_path, detail.str(), counts);
    if (!taken) {
        Scaffolding scaffolded = scaffold(parts, selected, contigs, label, members, windows);
        counts.run_lengths += keep_run_lengths(parts, selected, crossed, windows, scaffolded.result.alleles);
        return scaffolded;
    }
    Scaffolding traced{.label = label, .members = members, .windows = &windows};
    traced.result.alleles = std::move(paths.alleles);
    traced.traced = true;
    for (optional<ScaffoldedAllele>& allele : traced.result.alleles) {
        if (allele) {
            allele->is_path = true;
        }
    }
    for (int side = 0; side < 2; ++side) {
        if (moves[side]) {
            traced.result.moves[side] = ScaffoldBoundMove{.pair = *moves[side]};
            traced.candidates = candidates;
        }
    }
    traced.one_path = paths.one_path;
    traced.unopposed = unopposed;
    traced.unused = paths.unused;
    traced.run_lengths = lengths;
    if (counts.unused.size() > marks) {
        traced.mark = marks;
    }
    return traced;
}

void AssemblyProposer::finish(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit,
                              const Selected& selected, vector<SiteProposals>& proposed,
                              const function<void(SiteProposals&)>& build, AssemblyCounts& counts,
                              ostream& report,
                              const RealignRunner& run_tasks, PoolAlleles* pool) const {
    // The haplotype contigs of an assembly of all the unit's reads, or the primary contigs of
    // each strand's, which serve that strand.
    vector<ScaffoldContig> contigs;
    bool ran = false;
    unit.alleles.clear();
    for (const Assembly& assembly : unit.assemblies) {
        if (!assembly.result.error.empty()) {
            report << "[vg call] assembly unit " << unit.name << ": the assembler failed: "
                   << assembly.result.error << endl;
            continue;
        }
        ran = true;
        if (!assembly.strand) {
            for (int haplotype = 0; haplotype < 2; ++haplotype) {
                for (const auto& [name, bases] : assembly.result.haplotypes[haplotype]) {
                    contigs.push_back(ScaffoldContig{
                        .name = "hap" + std::to_string(haplotype + 1) + ":" + name,
                        .bases = bases, .strand = nullopt});
                }
            }
        } else {
            for (const auto& [name, bases] : assembly.result.primary) {
                contigs.push_back(ScaffoldContig{
                    .name = "strand" + std::to_string(*assembly.strand) + ":" + name,
                    .bases = bases, .strand = assembly.strand});
            }
        }
    }
    // Each site's strands' alleles, scaffolded from the unit's contigs, and those across the
    // unit's run, last.
    if (ran) {
        ++counts.units_assembled;
        if (!pool || !std::exchange(pool->counted, true)) {
            counts.contigs += contigs.size();
        }
        counts.unit_lines.push_back(
            sites[unit.members.front()]->id + " " + std::to_string(unit.members.size())
            + " sites: " + std::to_string(contigs.size()) + " haplotype contigs; "
            + (unit.spanned ? "a read spans the unit" : "no read spans the unit")
            + (unit.unseparated ? "; strands not separable, assembled together" : "")
            + (unit.pooled ? "; pooled" : ""));
    }
    // A site or run is counted where its scaffold is used, once, as first scaffolded (the bound
    // moves a growth tries): a unit's sites only where its run is not made one site.
    vector<Scaffolding> done;
    optional<Scaffolding> across;
    auto count_used = [&](size_t candidates_stopped, const ScaffoldCounters& scaffolded) {
        counts.candidates_stopped += candidates_stopped;
        add_counters(counts.scaffolder, scaffolded);
    };
    auto scaffolded = [&](const vector<ScaffoldContig>& from, const string& label,
                          const vector<size_t>& members, const unordered_set<size_t>& crossed,
                          const array<optional<Window>, 2>& windows) {
        Scaffolding made = scaffold(parts, selected, from, label, members, windows);
        made.run_lengths = keep_run_lengths(parts, selected, crossed, windows, made.result.alleles);
        return made;
    };
    auto alleles_of = [&](const string& label, const vector<size_t>& members,
                          const unordered_set<size_t>& crossed,
                          const array<optional<Window>, 2>& windows, bool by_graph) {
        if (!ran) {
            return Scaffolding{.label = label, .members = members, .windows = &windows};
        }
        if (by_graph) {
            return trace(parts, selected, unit, contigs, label, members, crossed, windows, counts,
                         report, run_tasks);
        }
        return scaffolded(contigs, label, members, crossed, windows);
    };
    // Whether the paths' alleles, of which none is proposed, are left for the scaffolder's: where one
    // could not be placed, but not over the copies of a repeat, where the scaffolder's say less.
    auto left_to_scaffolder = [&](const Scaffolding& one, bool refused, const char* why) {
        if (!one.traced || !refused) {
            return false;
        }
        --counts.traced;
        ++counts.untraced[why];
        counts.one_path -= one.one_path;
        counts.run_lengths -= one.run_lengths;
        if (one.mark) {
            string& reason = counts.unused[*one.mark].reason;
            reason = "result=" + string(why) + reason.substr(std::min(reason.find(';'), reason.size()));
        }
        return true;
    };
    const bool graph_first = options.builder == AlleleBuilder::graph;
    auto position = [&](size_t t) {
        return (size_t)(std::ranges::find(unit.top_members, t) - unit.top_members.begin());
    };
    bool run_made = false;
    if (unit.span) {
        // The unit as one site across its run, which is proposed where it keeps an allele and is
        // made; across the run grown to where the scaffolder moved its bounds, where it can be.
        const Span& span = *unit.span;
        const unordered_set<size_t> crossed(span.run.crossed.begin(), span.run.crossed.end());
        vector<const array<optional<Window>, 2>*> windows;
        for (const array<optional<Window>, 2>& both : unit.windows) {
            windows.push_back(&both);
        }
        optional<SpanRefusal> why;
        unique_ptr<Span> grown;
        // As first scaffolded, before a growth not made scaffolds it again.
        ScaffoldCounters counted;
        for (bool by_graph = graph_first; ; by_graph = false) {
            across = alleles_of(span.label, span.run.members, crossed, span.windows, by_graph);
            counted = across->result.counters;
            const bool moved = across->result.moves[0] || across->result.moves[1];
            grown = grow(parts, unit, selected, contigs, *across,
                         unit.windows[position(span.run.members.front())],
                         unit.windows[position(span.run.members.back())], windows, proposed, build,
                         counts, report, run_tasks);
            if (!grown && moved && left_to_scaffolder(*across, true, "not_grown")) {
                continue;
            }
            bool refused = false;
            PathCheck check{.scaffolded = [&]() {
                return scaffolded(contigs, span.label, span.run.members, crossed, span.windows)
                    .result.alleles;
            }, .unopposed = across->unopposed};
            why = grown ? nullopt
                        : file_run(parts, unit, span, across->result, proposed, build, counts,
                                   report, run_tasks, &refused,
                                   across->traced ? &check : nullptr);
            if (!left_to_scaffolder(*across, check.worse, "worse")
                && !left_to_scaffolder(*across, why == SpanRefusal::not_made, "not_made")
                && !left_to_scaffolder(*across, why == SpanRefusal::none_kept && refused
                                                    && !unit.repeat, "refused")) {
                break;
            }
        }
        const Span& made = grown ? *grown : span;
        if (!why) {
            run_made = true;
            count_used(across->candidates_stopped, counted);
            ++counts.merged;
            counts.run_sites += made.run.members.size();
            counts.between += std::ranges::count_if(span.run.members, [&](size_t t) {
                return std::ranges::find(unit.top_members, t) == unit.top_members.end();
            });
            unit.claimed.insert(made.run.members.begin(), made.run.members.end());
        } else {
            ++counts.apart[(size_t)*why];
            if (across->traced) {
                // Its paths have no large indel anywhere across it, so none of its sites has one.
                run_made = true;
                mark(parts, *span.sites.front(), *span.sites.back(), MarkKind::assembly_dropped,
                     "dropped", counts);
            }
            if (options.report) {
                report << "[vg call] assembly unit " << unit.name << " site " << span.label
                       << ": " << (*why == SpanRefusal::none_kept ? "no allele kept" : "not made")
                       << ", so its lines above are not counted and its snarls are "
                       << (across->traced ? "left as called" : "proposed one by one") << endl;
            }
        }
    }
    for (size_t k = 0; k < unit.members.size() && !run_made; ++k) {
        done.push_back(alleles_of(sites[unit.members[k]]->id, {unit.top_members[k]}, {},
                                  unit.windows[k], graph_first));
    }
    // The contigs each site is scaffolded from: all the unit's, unless the flank partition takes
    // some away.
    vector<vector<ScaffoldContig>> site_contigs(unit.members.size(), contigs);
    if (ran && options.partition && unit.members.size() > 1 && !run_made) {
        site_contigs = rescaffold_apart(parts, selected, sites, unit, contigs, done, counts);
    }
    for (size_t k = 0; k < unit.members.size() && !run_made; ++k) {
        const StagedSite& site = *sites[unit.members[k]];
        count_used(done[k].candidates_stopped, done[k].result.counters);
        const bool moved = done[k].result.moves[0] || done[k].result.moves[1];
        if (grow(parts, unit, selected, site_contigs[k], done[k], unit.windows[k], unit.windows[k],
                 {&unit.windows[k]}, proposed, build, counts, report, run_tasks)) {
            continue;
        }
        if (moved && left_to_scaffolder(done[k], true, "not_grown")) {
            done[k] = scaffolded(site_contigs[k], done[k].label, done[k].members, {},
                                 unit.windows[k]);
            --k;
            continue;
        }
        string why_none;
        array<bool, 2> refused{false, false};
        const array<size_t, 8> strands_before = strand_counts(counts);
        const size_t alleles_before = unit.alleles.size();
        PathCheck check{.scaffolded = [&]() {
            return scaffolded(site_contigs[k], done[k].label, done[k].members, {},
                              unit.windows[k]).result.alleles;
        }, .unopposed = done[k].unopposed};
        vector<AlleleProposal> proposals = propose_strands(
            parts, unit.name, site.id, site.record_key, {&site},
            parts.sites->get_site_start(site.net), parts.sites->get_site_end(site.net),
            unit.windows[k], done[k].result.alleles, counts, unit.alleles, report, run_tasks,
            &why_none, &refused, done[k].traced ? &check : nullptr, unit.divergent);
        if (proposals.empty()
            && (left_to_scaffolder(done[k], check.worse, "worse")
                || left_to_scaffolder(done[k], (refused[0] || refused[1]) && !unit.repeat, "refused"))) {
            set_strand_counts(counts, strands_before);
            unit.alleles.resize(alleles_before);
            done[k] = scaffolded(site_contigs[k], done[k].label, done[k].members, {},
                                 unit.windows[k]);
            --k;
            continue;
        }
        if (!proposals.empty()) {
            unit.claimed.insert(unit.top_members[k]);
            proposed.push_back(SiteProposals{.run = SiteRun{{unit.top_members[k]}, {}},
                                             .proposals = std::move(proposals),
                                             .refused = refused});
        } else if (ran) {
            mark(parts, site, site, MarkKind::assembly_dropped, why_none, counts);
        }
    }
    // Each site proposed on its own is made here too, and one that is not made is left out, to
    // go to read consensus. A run made one site is made already.
    for (SiteProposals& one : proposed) {
        if (!one.site) {
            build(one);
            if (!one.site && ran) {
                const StagedSite& site = *selected.top_level[one.run.members.front()];
                mark(parts, site, site, MarkKind::assembly_dropped, "not_made", counts);
            }
        }
    }
    std::erase_if(proposed, [](const SiteProposals& one) { return !one.site; });
    if (ran && !pool) {
        note_left_out(unit.name, contigs, unit.alleles, counts);
    } else if (ran) {
        // A contig is left out where no unit of the pool uses it.
        std::ranges::copy(unit.alleles, std::back_inserter(pool->alleles));
        if (--pool->left == 0) {
            note_left_out(pool->name, contigs, pool->alleles, counts);
        }
    }
    if (unit.directory.empty()) {
        return;
    }
    if (!options.keep_directory.empty()) {
        // Keep the assembler's work, with each site strand's guide, its bases before, at and
        // after the site as the scaffolder sees them, the bound pairs offered, and the allele
        // scaffolded for it, with where each stretch of the allele comes from and the bounds on
        // the guide it replaces. A unit made one site has its run last.
        ofstream fasta(unit.directory + "/site_strands.fa");
        ofstream alleles(unit.directory + "/site_alleles.fa");
        ofstream provenance(unit.directory + "/site_alleles.prov");
        ofstream pairs(unit.directory + "/site_pairs.tsv");
        if (across) {
            done.push_back(std::move(*across));
        }
        for (const Scaffolding& one : done) {
            if (one.windows == nullptr) {
                continue;
            }
            for (const ScaffoldBoundPair& pair : one.pairs) {
                pairs << pair[0] << '\t' << pair[1] << '\t' << one.label << '\n';
            }
            for (int strand = 0; strand < 2; ++strand) {
                const string label = one.label + "_strand" + std::to_string(strand);
                if (const optional<Window>& window = (*one.windows)[strand]) {
                    fasta << '>' << label << "_before\n" << window->guide_before << '\n'
                          << '>' << label << "_called\n" << called_bases(window->steps) << '\n'
                          << '>' << label << "_after\n" << window->guide_after << '\n';
                }
                if (const optional<ScaffoldedAllele>& allele = one.result.alleles[strand]) {
                    alleles << '>' << label << '\n' << allele->bases << '\n';
                    for (const ScaffoldInterval& stretch : allele->provenance) {
                        provenance << label << '\t' << stretch.from << '\t' << stretch.to << '\t'
                                   << (stretch.from_contig ? "contig" : "fill") << '\t'
                                   << stretch.source << '\t' << stretch.source_from + stretch.source_cut << '\t'
                                   << stretch.source_to + stretch.source_cut << '\t' << allele->start << '\t'
                                   << allele->end << '\n';
                    }
                }
            }
        }
        fasta.close();
        alleles.close();
        provenance.close();
        pairs.close();
        const string kept = options.keep_directory + "/" + unit.name;
        std::error_code error;
        std::filesystem::create_directories(options.keep_directory, error);
        std::filesystem::copy(unit.directory, kept,
                              std::filesystem::copy_options::recursive
                                  | std::filesystem::copy_options::overwrite_existing,
                              error);
        if (error) {
            report << "[vg call] assembly: cannot keep " << unit.directory << " as " << kept
                   << ": " << error.message() << endl;
        }
    }
    // The assembler's work is let go once the unit is proposed, or the last that is made of it.
    if (!unit.directory_shared) {
        temp_file::remove(unit.directory);
    }
}

/// Return what the reads of `region` say of a pair of alleles, by their alignments to each.
static PairFit fit_of(const vector<ReadRecord>& region, const array<shared_ptr<const RealignedReads>, 2>& reads,
                      const PathJoins* joins = nullptr) {
    unordered_set<string_view> by_record;
    for (const ReadRecord& read : region) {
        if (read.mapping_quality >= UNEXPLAINED_MAPQ) {
            by_record.insert(read.name);
        }
    }
    return pair_fit({reads[0].get(), reads[1].get()}, [](const string&) { return true; }, joins,
                    [&](const string& name) { return by_record.contains(name); });
}

optional<AssemblyProposer::OpenSet> AssemblyProposer::best_with_open(
        const Parts& parts, const Selected& selected, const vector<size_t>& members,
        const array<optional<Window>, 2>& windows, const FoundPaths& without, const vector<optional<FoundPaths>>& with,
        const RealignRunner& run_tasks, const string& about, ostream& report) const try {
    // Each pair that differs: which of `with` it is of, or nothing for that without them, and its alleles.
    struct Pair {
        optional<size_t> of;
        array<ScaffoldedAllele, 2> alleles;
        array<string, 2> bases;
        double cost = 0;
    };
    report << about << ": of the paths with " << with.size() << " sets of joins that reads leave open, ";
    const string& declined = without.paths.declined;
    if (!declined.empty() && declined != "nopath") {
        report << "none are taken, decided by " << choose_open(declined, nullopt, {}).by << endl;
        return nullopt;
    }
    vector<Pair> pairs;
    for (size_t i = 0; i <= with.size(); ++i) {
        const FoundPaths* found = i == 0 ? &without : with[i - 1] ? &*with[i - 1] : nullptr;
        if (found == nullptr || !found->paths.declined.empty() || !found->paths.alleles[0] || !found->paths.alleles[1]) {
            continue;
        }
        array<optional<ScaffoldedAllele>, 2> restated = found->paths.alleles;
        restate_fills(parts, windows, restated, found->moves);
        pairs.push_back(Pair{.alleles = {std::move(*restated[0]), std::move(*restated[1])},
                             .cost = found->paths.cost});
        if (i > 0) {
            pairs.back().of = i - 1;
        }
    }
    auto name = [](const Pair& pair) {
        return pair.of ? "with open joins " + std::to_string(*pair.of + 1) : string("without them");
    };
    if (pairs.empty() || (pairs.size() == 1 && !pairs[0].of)) {
        report << "none are taken, as there are none" << endl;
        return nullopt;
    }
    // The pairs are put in the same stretch of the strands, as their bounds can have moved apart.
    array<array<size_t, 2>, 2> site;
    for (int strand = 0; strand < 2; ++strand) {
        const Window& window = *windows[strand];
        const string strand_bases = window.guide_before + called_bases(window.steps) + window.guide_after;
        size_t start = strand_bases.size(), end = 0;
        for (const Pair& pair : pairs) {
            start = std::min(start, pair.alleles[strand].start);
            end = std::max(end, pair.alleles[strand].end);
        }
        const size_t from = start - std::min(start, window.before.size());
        const size_t to = std::min(strand_bases.size(), end + window.after.size());
        site[strand] = {start - from, to - end};
        for (Pair& pair : pairs) {
            const ScaffoldedAllele& allele = pair.alleles[strand];
            pair.bases[strand] = strand_bases.substr(from, allele.start - from) + allele.bases
                                 + strand_bases.substr(allele.end, to - allele.end);
        }
    }
    // Of pairs that are the same the first is kept, and so that without the joins.
    vector<Pair> differing;
    for (Pair& pair : pairs) {
        if (std::ranges::none_of(differing, [&](const Pair& other) { return other.bases == pair.bases; })) {
            differing.push_back(std::move(pair));
        }
    }
    if (differing.size() == 1) {
        report << (differing[0].of ? "all are the same, and there are none without them, so they are taken"
                                   : "all are the same as without them")
               << endl;
        return differing[0].of ? optional<OpenSet>(OpenSet{.best = *differing[0].of}) : nullopt;
    }
    vector<const StagedSite*> scored;
    for (const size_t member : members) {
        scored.push_back(selected.top_level[member]);
    }
    const auto aligning = std::chrono::steady_clock::now();
    const vector<ReadRecord> region = region_of(parts, scored, windows);
    std::ostringstream failed;
    auto fit = [&](Pair& pair) -> optional<PairFit> {
        // The reads are held as aligned to one pair at a time, as they take much memory.
        vector<RealignTarget> targets;
        for (int strand = 0; strand < 2; ++strand) {
            const size_t size = pair.bases[strand].size();
            targets.push_back({.bases = std::move(pair.bases[strand]), .site_from = site[strand][0],
                               .site_to = size - site[strand][1]});
        }
        const vector<shared_ptr<RealignedReads>> reads = reads_on(std::move(targets), region, run_tasks, about, failed);
        if (reads.size() != 2) {
            return nullopt;
        }
        PairFit found = fit_of(region, {reads[0], reads[1]});
        for (const ScaffoldedAllele& allele : pair.alleles) {
            found.unspanned += allele.fill_bases;
        }
        report << name(pair) << " have " << found.unexplained << " places that neither allele has, "
               << found.unspanned << " bases that no read runs through or filled in, " << found.placed
               << " reads placed, score " << found.score << " and path cost " << pair.cost << "; ";
        return found;
    };
    // That without the joins is the first, where there is one.
    const size_t first = differing[0].of ? 0 : 1;
    const optional<PairFit> as_it_is = first == 1 ? fit(differing[0]) : nullopt;
    vector<optional<PairFit>> fits;
    for (size_t i = first; i < differing.size(); ++i) {
        fits.push_back(fit(differing[i]));
    }
    report << "aligned in " << since(aligning) << "; ";
    const OpenChoice choice = choose_open(declined, as_it_is, fits);
    for (size_t i = 0; i < choice.against.size(); ++i) {
        report << name(differing[first + i]) << (choice.against[i].other ? " better" : " not better")
               << " than without by " << choice.against[i].by << ", by " << reads_more(*fits[i], *as_it_is)
               << " reads' mean score; ";
    }
    report << "so " << (choice.best ? "those " + name(differing[first + *choice.best]) : string("none"))
           << " are taken, decided by " << choice.by;
    if (!choice.best) {
        report << endl << failed.str();
        return nullopt;
    }
    optional<double> next;
    for (size_t i = 0; i < fits.size(); ++i) {
        if (i != *choice.best && (choice.against.empty() || choice.against[i].other)) {
            const double more = reads_more(*fits[*choice.best], *fits[i]);
            next = next ? std::min(*next, more) : more;
        }
    }
    if (next) {
        report << ", by " << *next << " reads' mean score more than the next";
    }
    report << endl;
    OpenSet chosen{.best = *differing[first + *choice.best].of};
    for (const size_t i : choice.near) {
        chosen.near.push_back(*differing[first + i].of);
    }
    return chosen;
} catch (const std::exception& error) {
    // The paths without them are still good.
    report << "none are taken, as they could not be compared: " << reason_of(error) << endl;
    return nullopt;
}

vector<AlleleProposal> AssemblyProposer::propose_strands(
        const Parts& parts, const string& unit_name, const string& label, size_t record_key,
        const vector<const StagedSite*>& scored, const handle_t& start, const handle_t& end,
        const array<optional<Window>, 2>& both,
        const array<optional<ScaffoldedAllele>, 2>& scaffolded, AssemblyCounts& counts,
        vector<ScaffoldedAllele>& offered, ostream& report,
        const RealignRunner& run_tasks, string* why_none, array<bool, 2>* refused,
        PathCheck* check, bool any_change) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    vector<AlleleProposal> proposals;
    if (refused != nullptr) {
        *refused = {false, false};
    }
    StageTimer timed("unit " + unit_name + ": alleles placed", 2.0);
    // Each strand's allele and where it is placed on the strand's called walk.
    array<optional<Placement>, 2> placements;
    string alleles[2];
    // What each strand is called as, and filed with where it has no proposal.
    array<string, 2> as_filed;
    // Whether each strand's allele differs from the bases it is called as.
    array<bool, 2> differs{false, false};
    for (int strand = 0; strand < 2; ++strand) {
        if (!both[strand]) {
            continue;
        }
        const Window& window = *both[strand];
        const string& called = (as_filed[strand] = as_called(parts, window).bases);
        // An allele no contig gives a base is not proposed.
        const optional<ScaffoldedAllele>& built = scaffolded[strand];
        const bool assembled = built && built->contig_bases > 0;
        optional<Placement> placed;
        if (assembled) {
            count_joins(*built, counts);
            offered.push_back(*built);
            placed = place_on_called_walk(graph, window.walk, start, end, built->bases);
        }
        if (options.report) {
            report << "[vg call] assembly unit " << unit_name << " site " << label
                 << " strand " << strand << ": before " << window.before.size() << " called "
                 << called.size() << " after " << window.after.size() << " contigs ";
            if (built && !built->contigs.empty()) {
                for (size_t i = 0; i < built->contigs.size(); ++i) {
                    report << (i == 0 ? "" : ",") << built->contigs[i];
                }
                report << " junctions ";
                for (size_t i = 0; i < built->junctions.size(); ++i) {
                    report << (i == 0 ? "" : ",") << junction_name(built->junctions[i]);
                }
            } else {
                report << "none";
            }
            report << " contig-bases " << (built ? built->contig_bases : 0) << " fill-bases "
                 << (built ? built->fill_bases : 0) << " allele "
                 << (assembled ? std::to_string(built->bases.size()) : string("none")) << ' '
                 << (placed ? "placed" : "refused");
            if (built && built->uncalled_reference + built->uncalled_shortest > 0) {
                report << "; its fills cross sites with no call, " << built->uncalled_reference
                       << " as the reference does and " << built->uncalled_shortest
                       << " that it does not cross by the shortest walk" << (built->uncalled_notes.empty() ? "" : ":")
                       << built->uncalled_notes;
            }
            report << endl;
        }
        if (!placed) {
            ++counts.refused;
            if (refused != nullptr) {
                (*refused)[strand] = true;
            }
        } else {
            ++counts.alleles;
            differs[strand] = built->bases != called;
            alleles[strand] = built->bases;
            placements[strand] = std::move(placed);
        }
    }
    const array<bool, 2> kept = strands_to_propose(placements, differs, any_change);
    if (options.report) {
        for (int strand = 0; strand < 2; ++strand) {
            if (placements[strand]) {
                report << "[vg call] assembly unit " << unit_name << " site " << label
                     << " strand " << strand << ": "
                     << (kept[strand] ? "kept" : "dropped")
                     << (differs[strand] ? "" : " same-as-called") << endl;
            }
        }
    }
    const bool links_flanks = placements[0] && placements[1] && scaffolded[0]->one_piece
                              && scaffolded[1]->one_piece;
    for (int strand = 0; strand < 2; ++strand) {
        if (!placements[strand]) {
            continue;
        }
        if (!kept[strand]) {
            ++counts.dropped;
            continue;
        }
        ++counts.kept;
        // The stretches of the allele no contig gives, which keep the called bases.
        AlleleFill fill{.length = alleles[strand].size()};
        for (const ScaffoldInterval& stretch : scaffolded[strand]->provenance) {
            if (stretch.from_contig || stretch.to <= stretch.from) {
                continue;
            }
            if (!fill.stretches.empty() && fill.stretches.back().second == stretch.from) {
                fill.stretches.back().second = stretch.to;
            } else {
                fill.stretches.emplace_back(stretch.from, stretch.to);
            }
        }
        proposals.push_back(AlleleProposal{.record_key = record_key, .strand = strand,
                                           .allele = std::move(alleles[strand]),
                                           .assembled = true, .fill = std::move(fill),
                                           .links_flanks = links_flanks,
                                           .walk = both[strand]->walk,
                                           .edits = std::move(placements[strand]->edits)});
    }
    if (!proposals.empty() && !options.no_realign) {
        timed.next("unit " + unit_name + ": reads gathered");
        const vector<ReadRecord> region = region_of(parts, scored, both);
        timed.next("unit " + unit_name + ": reads realigned");
        const string about = "[vg call] assembly unit " + unit_name + " site " + label;
        realign(parts, both, region, proposals, counts, run_tasks, about, report);
        if (!proposals.empty()) {
            // A strand with no proposal has its called allele.
            array<shared_ptr<const RealignedReads>, 2> by_paths;
            for (const AlleleProposal& proposal : proposals) {
                by_paths[proposal.strand] = proposal.realigned;
            }
            bool aligned = true;
            // Whether the paths' alleles were compared with the scaffolder's, as they have to be if `unopposed`.
            bool compared = check == nullptr || !check->unopposed;
            string why_ended;
            for (int strand = 0; strand < 2 && aligned; ++strand) {
                if (!by_paths[strand] && both[strand]) {
                    const vector<shared_ptr<RealignedReads>> called = realigned_to(
                        both, region, {{strand, as_filed[strand]}}, run_tasks, about,
                        report);
                    if (!called.empty()) {
                        by_paths[strand] = called.front();
                    }
                }
                aligned = by_paths[strand] != nullptr;
            }
            if (aligned) {
                // Reads align to what is filled in as called, and that does not make it assembled.
                timed.next("unit " + unit_name + ": fit of the pair");
                array<string, 2> alleles;
                array<size_t, 2> before;
                // Whether both alleles are the paths', and not what a strand is called as.
                bool are_paths = true;
                for (int strand = 0; strand < 2; ++strand) {
                    const auto proposal = std::ranges::find(proposals, strand, &AlleleProposal::strand);
                    alleles[strand] = proposal != proposals.end() ? proposal->allele : as_filed[strand];
                    before[strand] = both[strand]->before.size();
                    are_paths = are_paths && scaffolded[strand] && scaffolded[strand]->is_path
                                && scaffolded[strand]->bases == alleles[strand];
                }
                PathJoins joins;
                if (are_paths) {
                    joins.shared = shared_stretches({scaffolded[0]->provenance, scaffolded[1]->provenance});
                    joins.crossings = open_crossings({scaffolded[0]->provenance, scaffolded[1]->provenance});
                    for (vector<PhaseBreak>* places : {&joins.shared, &joins.crossings}) {
                        for (PhaseBreak& stretch : *places) {
                            for (int strand = 0; strand < 2; ++strand) {
                                stretch.stretch[strand].first += before[strand];
                                stretch.stretch[strand].second += before[strand];
                            }
                        }
                    }
                }
                PairFit fit = fit_of(region, by_paths, are_paths ? &joins : nullptr);
                for (const optional<ScaffoldedAllele>& allele : scaffolded) {
                    fit.unspanned += allele ? allele->fill_bases : 0;
                }
                const auto breaks = make_shared<const PairBreaks>(breaks_of(fit.breaks, alleles, before));
                for (AlleleProposal& proposal : proposals) {
                    proposal.links_flanks = breaks->breaks.empty();
                    proposal.breaks = breaks;
                }
                std::ostringstream line;
                line << "[vg call] assembly unit " << unit_name << " site " << label << ": the reads"
                     << " agree on what neither path's allele has at " << fit.unexplained
                     << " places in " << UNEXPLAINED_WINDOW << " bases, " << fit.unspanned
                     << " bases no read runs through or filled in, " << breaks->breaks.size()
                     << " places no read links across, " << fit.placed << " reads placed";
                if (check != nullptr && (fit.flawed() || check->unopposed)) {
                    timed.next("unit " + unit_name + ": the scaffolder's alleles");
                    const array<optional<ScaffoldedAllele>, 2> others = check->scaffolded();
                    vector<pair<int, string>> alleles;
                    for (int strand = 0; strand < 2; ++strand) {
                        alleles.emplace_back(strand, others[strand] && others[strand]->contig_bases > 0
                                                         ? others[strand]->bases
                                                         : as_filed[strand]);
                    }
                    const vector<shared_ptr<RealignedReads>> reads = realigned_to(both, region, alleles,
                                                                                  run_tasks, about, report);
                    if (reads.size() == 2) {
                        PairFit other = fit_of(region, {reads[0], reads[1]});
                        other.assembled = std::ranges::any_of(others, [](const optional<ScaffoldedAllele>& allele) {
                            return allele && allele->contig_bases > 0;
                        });
                        for (int strand = 0; strand < 2; ++strand) {
                            other.unspanned += others[strand] && others[strand]->contig_bases > 0
                                                   ? others[strand]->fill_bases
                                                   : alleles[strand].second.size();
                        }
                        // Where the paths are there only with joins that reads leave open, they have to be the better.
                        PairChoice choice = check->unopposed ? fits_better(fit, other) : choose_pair(other, fit);
                        check->worse = choice.other != check->unopposed;
                        compared = true;
                        line << "; score " << fit.score << " against the scaffolder's " << other.score
                             << ", which has " << other.unexplained << " places and "
                             << other.unspanned << " bases and " << other.placed << " reads placed, so "
                             << (check->worse ? "left to it" : "taken") << ", by " << choice.by;
                    }
                }
                report << line.str() << endl;
                if (!breaks->breaks.empty()) {
                    why_ended = ended_text(*breaks, are_paths ? optional<size_t>(joins.shared.size()) : nullopt, fit);
                }
            }
            if (!compared) {
                check->worse = true;
                report << about << ": there are paths only with joins that reads leave open, and they could not be"
                       << " compared with the scaffolder's alleles, so they are left to those" << endl;
            }
            if (check != nullptr && check->worse) {
                proposals.clear();
            }
            if (!proposals.empty() && !why_ended.empty()) {
                report << "[vg call] assembly unit " << unit_name << " site " << label << why_ended << endl;
            }
            if (!proposals.empty() && proposals.front().links_flanks) {
                report << "[vg call] assembly unit " << unit_name << " site " << label
                       << ": reads link its flanks along its alleles" << endl;
            }
        }
    }
    if (proposals.empty() && why_none != nullptr) {
        // The words of the proposer's report: no strand placed, none kept, or the reads not
        // aligned to those kept.
        const bool placed = placements[0] || placements[1];
        *why_none = !placed ? "refused" : !kept[0] && !kept[1] ? "dropped"
                    : check != nullptr && check->worse ? "worse" : "realign_failed";
    }
    return proposals;
}

void AssemblyProposer::mark(const Parts& parts, const StagedSite& first, const StagedSite& last,
                            MarkKind kind, const string& reason, AssemblyCounts& counts) const {
    if (first.reference.no_reference) {
        return;
    }
    const optional<ReferenceSpan> span =
        reference_span(*parts.graph, parts.sites->get_site_start(first.net),
                       parts.sites->get_site_end(last.net), first.reference.path_name,
                       first.reference.offset);
    if (span) {
        counts.unused.push_back(RegionMark{.path = span->contig, .start = span->start,
                                           .end = span->end, .kind = kind, .reason = reason});
    }
}

vector<shared_ptr<RealignedReads>> AssemblyProposer::realigned_to(
        const array<optional<Window>, 2>& windows, const vector<ReadRecord>& region,
        const vector<pair<int, string>>& alleles, const RealignRunner& run_tasks,
        const string& about, ostream& report) const {
    vector<RealignTarget> targets;
    for (const auto& [strand, allele] : alleles) {
        const Window& window = *windows[strand];
        targets.push_back({.bases = window.before + allele + window.after,
                           .site_from = window.before.size() - window.start_bound,
                           .site_to = window.before.size() + allele.size() + window.end_bound});
    }
    return reads_on(std::move(targets), region, run_tasks, about, report);
}

vector<shared_ptr<RealignedReads>> AssemblyProposer::reads_on(vector<RealignTarget> on, const vector<ReadRecord>& region,
                                                              const RealignRunner& run_tasks, const string& about,
                                                              ostream& report) const {
    vector<string> targets;
    vector<shared_ptr<RealignedReads>> realigned;
    for (RealignTarget& target : on) {
        auto reads = make_shared<RealignedReads>();
        reads->site_from = target.site_from;
        reads->site_to = target.site_to;
        reads->length = target.bases.size();
        targets.push_back(std::move(target.bases));
        reads->by_fit = options.fit_quality;
        realigned.push_back(std::move(reads));
    }
    // The runs of giraffe are handed to `run_tasks`, which gives each its threads.
    RealignParams params{.vg = own_executable().value_or("vg"),
                         .threads = (size_t)std::max(1, omp_get_max_threads()),
                         .batch_reads = realign_batch,
                         .runs_at_once = run_tasks.at_once,
                         .run_tasks = run_tasks.run,
                         .max_chain_predecessors = options.chain_predecessors,
                         .preset = options.hifi ? "hifi" : "r10",
                         .by_fit = options.fit_quality};
    Realigned aligned = realign_reads(targets, region, params);
    if (!aligned.error.empty()) {
        report << about << ": its reads could not be aligned to its alleles: " << aligned.error << endl;
        return {};
    }
    for (size_t k = 0; k < realigned.size(); ++k) {
        realigned[k]->by_read = std::move(aligned.by_allele[k]);
    }
    return realigned;
}

void AssemblyProposer::realign(const Parts& parts, const array<optional<Window>, 2>& windows,
                               const vector<ReadRecord>& region,
                               vector<AlleleProposal>& proposals, AssemblyCounts& counts,
                               const RealignRunner& run_tasks, const string& about,
                               ostream& report) const {
    vector<pair<int, string>> alleles;
    for (const AlleleProposal& proposal : proposals) {
        alleles.emplace_back(proposal.strand, proposal.allele);
    }
    const vector<shared_ptr<RealignedReads>> realigned = realigned_to(windows, region, alleles,
                                                                      run_tasks, about, report);
    if (realigned.size() != proposals.size()) {
        // Without the reads aligned to them, the new alleles cannot be scored as the design
        // asks, so the site keeps none.
        ++counts.realign_failed;
        proposals.clear();
        return;
    }
    for (size_t k = 0; k < realigned.size(); ++k) {
        proposals[k].realigned = realigned[k];
    }
}


}

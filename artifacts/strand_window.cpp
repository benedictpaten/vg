#include "strand_window.hpp"
#include "assembly_proposer_internal.hpp"
#include "assembly_job_dispatcher.hpp"
#include "materialized_site.hpp"
#include "repeat_content.hpp"
#include "site_run.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <optional>
#include <queue>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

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

CrossUncalled crossing_of(const PathPositionHandleGraph& graph, const EditSnarlDecompositionOverlay& decomposition,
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
                if (window.after.size() < realign_flank) {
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
                    return window.after.size() < realign_flank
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
                if (leftwards.size() + window.start_bound < realign_flank) {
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
                    return leftwards.size() + window.start_bound < realign_flank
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
    if (window.before.size() > realign_flank) {
        window.before.erase(0, window.before.size() - realign_flank);
    }
    window.after.resize(std::min(window.after.size(), realign_flank));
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

string called_bases(const StepSequences& steps) {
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

}

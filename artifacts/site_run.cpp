#include "site_run.hpp"

#include <algorithm>
#include <utility>

#include "materialized_site.hpp"
#include "site_values.hpp"

/** \file
 * Implements the helpers of a run of neighbouring staged sites.
 */

namespace vg::multipass {

optional<string> bases_between(const string& sequence, size_t before, size_t after) {
    if (sequence.size() < before + after) {
        return std::nullopt;
    }
    return sequence.substr(before, sequence.size() - before - after);
}

optional<string> walk_interior(const HandleGraph& graph, const Traversal& walk) {
    string spelled;
    for (const handle_t& node : walk) {
        spelled += graph.get_sequence(node);
    }
    return bases_between(spelled, graph.get_length(walk.front()), graph.get_length(walk.back()));
}

optional<Traversal> join_walks(const vector<StagedSite*>& sites, const SiteRun& run,
                               const function<optional<int>(const StagedSite&)>& pick,
                               bool by_reference) {
    const vector<vector<handle_t>>& junctions =
        by_reference && !run.reference_junctions.empty() ? run.reference_junctions : run.junctions;
    optional<Traversal> walk(std::in_place);
    for (size_t m = 0; m < run.members.size(); ++m) {
        const StagedSite& member = *sites[run.members[m]];
        const optional<int> allele = pick(member);
        if (!allele || *allele < 0 || (size_t)*allele >= member.alleles.walks.size()) {
            walk.reset();
            return walk;
        }
        const Traversal& part = member.alleles.walks[*allele];
        if (m > 0) {
            walk->insert(walk->end(), junctions[m - 1].begin() + 1, junctions[m - 1].end());
        }
        walk->insert(walk->end(), part.begin() + (m > 0 ? 1 : 0), part.end());
    }
    return walk;
}

void place_on_walk(const HandleGraph& graph, const optional<Traversal>& walk,
                   const StringAlignerParams& aligner, AlleleProposal& allele) {
    if (!walk) {
        return;
    }
    if (walk_interior(graph, *walk) == allele.allele) {
        allele.walk = walk;
        return;
    }
    CandidateAlleles placed;
    if (add_walk_allele(graph, placed, *walk, allele.allele, aligner)) {
        allele.walk = std::move(placed.walks.back());
        allele.edits = std::move(placed.edits.back());
    }
}

bool same_phase(const PhaseTable& phases, const StagedSite& a, const StagedSite& b) {
    const PhaseCall* first = phases.rendered(a.record_key);
    const PhaseCall* second = phases.rendered(b.record_key);
    return first->contig == second->contig && first->phase_set == second->phase_set
           && first->ploidy == second->ploidy && first->nested_strand == second->nested_strand;
}

bool placed_alike(const vector<StagedSite*>& sites, const SiteRun& run) {
    const StagedSite& first = *sites[run.members.front()];
    return std::ranges::all_of(run.members, [&](size_t i) {
        const StagedSite& member = *sites[i];
        return member.reference.path_name == first.reference.path_name
               && member.reference.offset == first.reference.offset
               && member.reference.no_reference == first.reference.no_reference
               && member.placement.level == first.placement.level
               && member.placement.parent_record_key == first.placement.parent_record_key
               && member.ploidy == first.ploidy
               && (member.alleles.ref_allele >= 0 || member.reference.no_reference);
    });
}

bool edits_between(const HandleGraph& graph, const PhaseTable& phases,
                   const unordered_map<nid_t, vector<const StagedSite*>>& edits_on,
                   const SiteRun& run, vector<size_t>& found, size_t* unphased) {
    bool changed = false;
    // The run takes the place of what the reference has between its members, and of what the strands have.
    vector<vector<handle_t>> junctions = run.junctions;
    junctions.insert(junctions.end(), run.reference_junctions.begin(), run.reference_junctions.end());
    for (const vector<handle_t>& junction : junctions) {
        for (const handle_t& node : junction) {
            const auto on_node = edits_on.find(graph.get_id(node));
            if (on_node == edits_on.end()) {
                continue;
            }
            for (const StagedSite* edit : on_node->second) {
                vector<int> carried = edit->genotype;
                if (const PhaseCall* phase = phases.rendered(edit->record_key)) {
                    carried = {phase->trav_first};
                    if (phase->ploidy != 1) {
                        carried.push_back(phase->trav_second);
                    }
                }
                const bool called = std::ranges::any_of(carried, [&](int allele) {
                    return allele != edit->alleles.ref_allele;
                });
                changed = changed || called;
                if (std::ranges::find(found, edit->record_key) == found.end()) {
                    found.push_back(edit->record_key);
                    if (unphased != nullptr && called
                        && phases.rendered(edit->record_key) == nullptr) {
                        ++*unphased;
                    }
                }
            }
        }
    }
    return changed;
}

void spell_called(const ProposalParts& parts, const AlleleSplicer& splicer,
                  const vector<StagedSite*>& sites, const SiteRun& run, string (&called)[2],
                  bool (&crosses)[2]) {
    const HandleGraph& graph = *parts.graph;
    const size_t count = run.members.size();
    for (size_t m = 0; m < count; ++m) {
        const StagedSite& site = *sites[run.members[m]];
        const size_t before = graph.get_length(parts.sites->get_site_start(site.net));
        const size_t after = graph.get_length(parts.sites->get_site_end(site.net));
        string junction;
        if (m > 0) {
            for (const handle_t& node : run.junctions[m - 1]) {
                junction += graph.get_sequence(node);
            }
        }
        for (int strand = 0; strand < 2; ++strand) {
            optional<string> interior;
            if (const optional<string> spelled = splicer.strand_sequence(site, strand)) {
                interior = bases_between(*spelled, before, after);
            }
            if (!interior) {
                crosses[strand] = false;
            }
            if (crosses[strand]) {
                called[strand] += junction + *interior;
            }
        }
    }
}

optional<vector<handle_t>> path_between(const PathPositionHandleGraph& graph, const path_handle_t& path,
                                        const handle_t& start, const handle_t& end, size_t max_bases,
                                        bool* too_long) {
    // The steps of the path on each bound, by position, that read it as given (true) or turned.
    auto steps_on = [&](const handle_t& bound) {
        vector<tuple<size_t, bool, step_handle_t>> steps;
        graph.for_each_step_on_handle(bound, [&](const step_handle_t& step) {
            if (graph.get_path_handle_of_step(step) == path) {
                steps.emplace_back(graph.get_position_of_step(step), graph.get_handle_of_step(step) == bound,
                                   step);
            }
        });
        return steps;
    };
    const auto starts = steps_on(start);
    const auto ends = steps_on(end);
    optional<tuple<size_t, bool, step_handle_t, step_handle_t>> nearest;
    for (const auto& [from, along, first] : starts) {
        for (const auto& [to, end_along, last] : ends) {
            if (along != end_along || (along ? to < from : from < to)) {
                continue;
            }
            const size_t apart = along ? to - from : from - to;
            if (!nearest || apart < std::get<0>(*nearest)) {
                nearest.emplace(apart, along, first, last);
            }
        }
    }
    if (!nearest) {
        return std::nullopt;
    }
    const auto& [apart, along, first, last] = *nearest;
    // The step of the lower position is `start`'s where the path goes along, and `end`'s where it goes back.
    if (const size_t bound = graph.get_length(along ? start : end); apart > bound && apart - bound > max_bases) {
        if (too_long != nullptr) {
            *too_long = true;
        }
        return std::nullopt;
    }
    vector<handle_t> nodes;
    for (step_handle_t step = first;; step = along ? graph.get_next_step(step) : graph.get_previous_step(step)) {
        const handle_t node = graph.get_handle_of_step(step);
        nodes.push_back(along ? node : graph.flip(node));
        if (step == last) {
            return nodes;
        }
    }
}

}

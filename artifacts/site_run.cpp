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
                               const function<optional<int>(const StagedSite&)>& pick) {
    optional<Traversal> walk(std::in_place);
    if (run.left_nodes.size() >= 2) {
        walk->insert(walk->end(), run.left_nodes.begin(), run.left_nodes.end() - 1);
    }
    for (size_t m = 0; m < run.members.size(); ++m) {
        const StagedSite& member = *sites[run.members[m]];
        const optional<int> allele = pick(member);
        if (!allele || *allele < 0 || (size_t)*allele >= member.alleles.walks.size()) {
            walk.reset();
            return walk;
        }
        const Traversal& part = member.alleles.walks[*allele];
        if (m > 0) {
            walk->insert(walk->end(), run.junctions[m - 1].begin() + 1, run.junctions[m - 1].end());
        }
        walk->insert(walk->end(), part.begin() + (m > 0 ? 1 : 0), part.end());
    }
    if (run.right_nodes.size() >= 2) {
        walk->insert(walk->end(), run.right_nodes.begin() + 1, run.right_nodes.end());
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
    auto scan_node = [&](const handle_t& node, bool block_called) {
        const auto on_node = edits_on.find(graph.get_id(node));
        if (on_node == edits_on.end()) {
            return;
        }
        for (const StagedSite* edit : on_node->second) {
            const PhaseCall* phase = phases.rendered(edit->record_key);
            vector<int> carried = edit->genotype;
            if (phase != nullptr) {
                carried = {phase->trav_first};
                if (phase->ploidy != 1) {
                    carried.push_back(phase->trav_second);
                }
            }
            const bool called = std::ranges::any_of(carried, [&](int allele) {
                return allele != edit->alleles.ref_allele;
            });
            if (block_called) {
                changed = changed || called;
            }
            if (std::ranges::find(found, edit->record_key) == found.end()) {
                found.push_back(edit->record_key);
                if (unphased != nullptr && called && phase == nullptr) {
                    ++*unphased;
                }
            }
        }
    };
    for (const vector<handle_t>& junction : run.junctions) {
        for (const handle_t& node : junction) {
            scan_node(node, true);
        }
    }
    for (size_t i = 1; i < run.left_nodes.size(); ++i) {
        scan_node(run.left_nodes[i], false);
    }
    for (size_t i = 0; i + 1 < run.right_nodes.size(); ++i) {
        scan_node(run.right_nodes[i], false);
    }
    return changed;
}

void spell_called(const ProposalParts& parts, const AlleleSplicer& splicer,
                  const vector<StagedSite*>& sites, const SiteRun& run, string (&called)[2],
                  bool (&crosses)[2],
                  const unordered_map<nid_t, vector<const StagedSite*>>* edits_on) {
    called[0].clear();
    called[1].clear();
    const HandleGraph& graph = *parts.graph;
    // Apply any called edit sites located on junction or extension nodes (O(1) via `edits_on`)
    // so called sequences match what the reads actually carry across those nodes.
    auto node_seq_for_strand = [&](handle_t h, int strand) -> string {
        string base = graph.get_sequence(h);
        if (edits_on == nullptr || parts.phase_table == nullptr) {
            return base;
        }
        const nid_t nid = graph.get_id(h);
        const auto found = edits_on->find(nid);
        if (found == edits_on->end()) {
            return base;
        }
        const bool h_rev = graph.get_is_reverse(h);
        vector<AlleleEdit> applicable;
        for (const StagedSite* sp : found->second) {
            const StagedSite& s = *sp;
            if (s.alleles.walks.empty() || s.alleles.edits.empty()) {
                continue;
            }
            int allele = -1;
            if (const PhaseCall* phase = parts.phase_table->rendered(s.record_key)) {
                allele = (phase->ploidy == 1)
                             ? phase->trav_first
                             : (strand == 0 ? phase->trav_first : phase->trav_second);
            } else if ((size_t)strand < s.genotype.size()) {
                allele = s.genotype[(size_t)strand];
            }
            if (allele < 0 || allele == s.alleles.ref_allele
                || (size_t)allele >= s.alleles.walks.size()
                || (size_t)allele >= s.alleles.edits.size()) {
                continue;
            }
            const Traversal& w = s.alleles.walks[(size_t)allele];
            for (const AlleleEdit& ae : s.alleles.edits[(size_t)allele]) {
                if (ae.step >= w.size() || graph.get_id(w[ae.step]) != nid) {
                    continue;
                }
                AlleleEdit mapped = ae;
                if (graph.get_is_reverse(w[ae.step]) != h_rev) {
                    const size_t nlen = base.size();
                    const size_t end = std::min(nlen, ae.at + ae.removed);
                    mapped.at = nlen - end;
                    mapped.added = reverse_complement(ae.added);
                }
                applicable.push_back(std::move(mapped));
            }
        }
        if (!applicable.empty()) {
            std::ranges::sort(applicable, [](const AlleleEdit& a, const AlleleEdit& b) {
                return a.at > b.at;
            });
            for (const AlleleEdit& ae : applicable) {
                if (ae.at <= base.size()) {
                    base.replace(ae.at, std::min(ae.removed, base.size() - ae.at), ae.added);
                }
            }
        }
        return base;
    };
    const size_t count = run.members.size();
    for (size_t m = 0; m < count; ++m) {
        const StagedSite& site = *sites[run.members[m]];
        const size_t before = graph.get_length(parts.sites->get_site_start(site.net));
        const size_t after = graph.get_length(parts.sites->get_site_end(site.net));
        for (int strand = 0; strand < 2; ++strand) {
            optional<string> interior;
            if (const optional<string> spelled = splicer.strand_sequence(site, strand)) {
                interior = bases_between(*spelled, before, after);
            }
            if (!interior) {
                crosses[strand] = false;
            }
            if (crosses[strand]) {
                string junction;
                if (m > 0) {
                    for (const handle_t& node : run.junctions[m - 1]) {
                        junction += node_seq_for_strand(node, strand);
                    }
                }
                called[strand] += junction + *interior;
            }
        }
    }
    auto add_flank = [&](const vector<handle_t>& nodes, size_t from, size_t to, bool prepend) {
        if (nodes.size() < 2) {
            return;
        }
        for (int strand = 0; strand < 2; ++strand) {
            if (!crosses[strand]) {
                continue;
            }
            string seq;
            for (size_t i = from; i < to; ++i) {
                seq += node_seq_for_strand(nodes[i], strand);
            }
            if (prepend) {
                called[strand].insert(0, seq);
            } else {
                called[strand] += seq;
            }
        }
    };
    add_flank(run.left_nodes, 1, run.left_nodes.size(), true);
    add_flank(run.right_nodes, 0, run.right_nodes.size() - 1, false);
}

}

/// \file proposal_step.cpp
///
/// Unit tests for ProposalStep's dispatch of the staged sites to the proposers.

#include "../../src/unittest/catch.hpp"
#include "../../src/integrated_snarl_finder.hpp"
#include "../allele_splicer.hpp"
#include "../assembly_proposer.hpp"
#include "../edit_snarl_decomposition_overlay.hpp"
#include "../phase_table.hpp"
#include "../proposal_step.hpp"
#include "../site_run.hpp"
#include "../read_consensus_step.hpp"
#include "../staged_site.hpp"
#include "../vcf_record.hpp"
#include "support/decomposition_pair.hpp"
#include "support/nested_graph.hpp"

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace vg {
namespace multipass {
bool edit_covered_by_merged(const HandleGraph& graph, const PhaseTable& phases,
                            const StagedSite& edit, const StagedSite& merged);
}
}

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// A site to stage: its ID, the snarl it is staged at, and whether it is nested.
struct SiteSpec {
    string id;
    nid_t start;
    nid_t end;
    bool nested;
};

/**
 * A chain of the sites 1 to 4, 4 to 7, 7 to 12 and 12 to 18, the third holding the chain of the
 * sites 8 to 11 and 11 to 15 beside the edge from 7 to 12, and a second chain, running from node
 * 26 through nodes 19 and 24 to node 20, with what dispatch reads of them.
 *
 * The nested sites have lower node IDs than the top-level site 12 to 18, so the order of the
 * nested and the top-level sites is not that of their node IDs. A second site, "twin", is staged
 * at the snarl 1 to 4, as a site filed again in place of another is, so two sites have the same
 * boundary nodes. The sites 26 to 19 and 19 to 24 share their lower node, and the sites 26 to 19
 * and 24 to 20 come in one order by their lower nodes and the other by their higher ones.
 */
struct DispatchSites {
    bdsg::HashGraph graph;
    unique_ptr<bdsg::PositionOverlay> positioned;
    unique_ptr<IntegratedSnarlFinder> finder;
    unique_ptr<DecompositionPair> pair;
    unique_ptr<EditSnarlDecompositionOverlay> overlay;
    PhaseTable phases;
    StagedSiteTable table;

    const vector<SiteSpec> specs{{">1>4", 1, 4, false},    {">4>7", 4, 7, false},
                                 {">7>12", 7, 12, false},  {">12>18", 12, 18, false},
                                 {">8>11", 8, 11, true},   {">11>15", 11, 15, true},
                                 {"twin", 1, 4, false},    {">26>19", 26, 19, false},
                                 {">19>24", 19, 24, false}, {">24>20", 24, 20, false}};

    /// Give every site a phase but the site with ID `unphased`, where there is one.
    explicit DispatchSites(const optional<string>& unphased = std::nullopt) {
        for (nid_t id = 1; id <= 28; ++id) {
            graph.create_handle("ACGT", id);
        }
        for (const auto& [from, to] : vector<std::pair<nid_t, nid_t>>{
                 {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 12},
                 {8, 9}, {8, 10}, {9, 11}, {10, 11}, {11, 13}, {11, 14}, {13, 15}, {14, 15},
                 {15, 12}, {12, 16}, {12, 17}, {16, 18}, {17, 18},
                 {26, 27}, {26, 28}, {27, 19}, {28, 19}, {19, 21}, {19, 22}, {21, 24}, {22, 24},
                 {24, 23}, {24, 25}, {23, 20}, {25, 20}}) {
            graph.create_edge(graph.get_handle(from), graph.get_handle(to));
        }
        const path_handle_t ref = graph.create_path_handle("ref");
        for (nid_t id : {1, 2, 4, 5, 7, 8, 9, 11, 13, 15, 12, 16, 18}) {
            graph.append_step(ref, graph.get_handle(id));
        }
        positioned = make_unique<bdsg::PositionOverlay>(&graph);
        finder = make_unique<IntegratedSnarlFinder>(graph);
        pair = make_unique<DecompositionPair>(graph, *finder);
        overlay = make_unique<EditSnarlDecompositionOverlay>(pair->distance_index, graph);
        for (const SiteSpec& spec : specs) {
            if (unphased && *unphased == spec.id) {
                continue;
            }
            PhaseCall call;
            call.record_key = record_key_of(spec.id);
            call.contig = "ref";
            call.trav_first = 0;
            call.trav_second = 1;
            call.ploidy = 2;
            phases.calls().push_back(call);
        }
        phases.freeze_for_render(true);
    }

    /// Make the site `spec` as the direct pass stages a called site.
    StagedSite site(const SiteSpec& spec) const {
        StagedSite made;
        made.id = spec.id;
        made.record_key = record_key_of(made.id);
        made.net = find_snarl(*overlay, graph, spec.start, spec.end);
        made.genotype = {0, 1};
        made.ploidy = 2;
        made.score = make_unique<SiteScore>();
        made.alleles.walks = {{graph.get_handle(spec.start), graph.get_handle(spec.end)}};
        made.placement.level = spec.nested ? 1 : 0;
        if (spec.nested) {
            made.placement.parent_record_key = record_key_of(">7>12");
        }
        return made;
    }

    /// Stage the sites of `specs` in the order `filed` gives their indices, and return the IDs of
    /// the sites dispatch gives, in its order.
    vector<string> dispatched(const vector<size_t>& filed) {
        table.start(1);
        for (size_t i : filed) {
            if (specs[i].nested) {
                table.add_nested(site(specs[i]));
            } else {
                table.add_top_level(site(specs[i]));
            }
        }
        table.gather_nested();
        ProposalParts parts;
        parts.graph = positioned.get();
        parts.sites = overlay.get();
        parts.staged_sites = &table;
        parts.phase_table = &phases;
        const AlleleSplicer splicer(graph, *overlay, phases);
        ReadConsensusStep consensus;
        const AssemblyProposer assembly;
        const ProposalStep::Dispatched given =
            ProposalStep::dispatch(parts, splicer, consensus, assembly);
        vector<string> ids;
        for (size_t at = 0; at < given.phased.size(); ++at) {
            ids.push_back(given.phased[at]->id);
            // Each site's place is its index.
            REQUIRE(given.order.at(given.phased[at]) == at);
        }
        return ids;
    }
};

/// The order dispatch should give the sites of `DispatchSites`, without the site `left_out`:
/// the top-level sites by their lower and then their higher boundary node and then their record
/// key, and then the nested sites the same way.
vector<string> expected_order(const optional<string>& left_out = std::nullopt) {
    // ">1>4" and "twin" share both boundary nodes, so their record keys order them. Of the second
    // chain's sites, 19 to 24 and 26 to 19 share their lower node, so their higher nodes order
    // them, and 26 to 19 comes before 24 to 20 by its lower node though not by its higher one.
    const bool twin_first = record_key_of("twin") < record_key_of(">1>4");
    vector<string> order{twin_first ? "twin" : ">1>4", twin_first ? ">1>4" : "twin", ">4>7",
                         ">7>12", ">12>18", ">19>24", ">26>19", ">24>20", ">8>11", ">11>15"};
    if (left_out) {
        std::erase(order, *left_out);
    }
    return order;
}

}

TEST_CASE("Dispatch gives the proposers the sites in one order, whatever order they were staged in",
          "[proposal_step]") {
    // The nested sites come after the top-level site 12 to 18, though their nodes are lower, the
    // twin sites in the order of their record keys, and the second chain's sites by their lower
    // and then their higher nodes.
    for (const vector<size_t>& filed : vector<vector<size_t>>{
             {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}, {9, 8, 7, 6, 5, 4, 3, 2, 1, 0},
             {6, 3, 9, 2, 1, 0, 5, 8, 4, 7}, {1, 5, 7, 6, 3, 0, 9, 4, 2, 8},
             {8, 4, 0, 6, 5, 9, 3, 7, 2, 1}}) {
        DispatchSites sites;
        REQUIRE(sites.dispatched(filed) == expected_order());
    }
}

TEST_CASE("Dispatch leaves out a site with no phase, and keeps the order of the others",
          "[proposal_step]") {
    DispatchSites sites(string(">4>7"));
    REQUIRE(sites.dispatched({5, 9, 3, 2, 7, 1, 0, 4, 8, 6}) == expected_order(string(">4>7")));
}

TEST_CASE("A widened run has outer bounds only on the sides it is widened on",
          "[proposal_step][read_consensus]") {
    bdsg::HashGraph graph;
    std::vector<handle_t> nodes;
    for (int i = 0; i < 6; ++i) {
        nodes.push_back(graph.create_handle("ACGT"));
    }
    SiteRun run;
    run.members = {0};
    // A run that is not widened has its member's own bounds.
    REQUIRE(ReadConsensusStep::widened_outer_bounds(graph, run).empty());
    // Widened to the left, from the new outer start bound through the member's start bound.
    run.left_nodes = {nodes[0], nodes[1], nodes[2]};
    REQUIRE(ReadConsensusStep::widened_outer_bounds(graph, run)
            == std::vector<nid_t>({graph.get_id(nodes[0])}));
    // Widened to the right too, from the member's end bound through the new outer end bound.
    run.right_nodes = {nodes[3], nodes[4], nodes[5]};
    REQUIRE(ReadConsensusStep::widened_outer_bounds(graph, run)
            == std::vector<nid_t>({graph.get_id(nodes[0]), graph.get_id(nodes[5])}));
}

TEST_CASE("Pinning a genotype leaves the site's score that genotype alone", "[proposal_step]") {
    StagedSite site;
    site.ploidy = 2;
    site.genotype = {0, 1};
    auto typed = std::make_unique<SiteScore>();
    typed->genotype_lls = {{{0, 0}, -3.0}, {{0, 1}, -1.0}, {{1, 2}, -7.0}};
    typed->alt_ploidy_best = {0};
    site.score = std::move(typed);

    // The strands keep their order in the site's genotype; the score is keyed by the sorted one,
    // at the likelihood the reads gave it.
    ProposalStep::pin_genotype(site, {2, 1});
    REQUIRE(site.genotype == std::vector<int>({2, 1}));
    REQUIRE(site.score->pinned);
    REQUIRE(site.score->genotype_lls.size() == 1);
    REQUIRE(site.score->genotype_lls.begin()->first == std::vector<int>({1, 2}));
    REQUIRE(site.score->genotype_lls.begin()->second == -7.0);
    REQUIRE(site.score->alt_ploidy_best.empty());

    // A genotype the reads did not score is kept at no likelihood.
    ProposalStep::pin_genotype(site, {2, 2});
    REQUIRE(site.genotype == std::vector<int>({2, 2}));
    REQUIRE(site.score->genotype_lls.begin()->first == std::vector<int>({2, 2}));
    REQUIRE(site.score->genotype_lls.begin()->second == 0.0);

    // A genotype of another ploidy, or a site without a read-likelihood score, is left as it is.
    ProposalStep::pin_genotype(site, {1});
    REQUIRE(site.genotype == std::vector<int>({2, 2}));
    StagedSite unscored;
    unscored.genotype = {0, 1};
    ProposalStep::pin_genotype(unscored, {1, 1});
    REQUIRE(unscored.genotype == std::vector<int>({0, 1}));
}

TEST_CASE("A multi-site merge losing over 40% of member spanning reads is rejected",
          "[proposal_step]") {
    auto make_site = [](uint32_t span_reads) {
        StagedSite site;
        auto score = std::make_unique<SiteScore>();
        score->spans.reads = span_reads;
        site.score = std::move(score);
        return site;
    };

    StagedSite a = make_site(40);
    StagedSite b = make_site(50);
    std::vector<StagedSite*> sites{&a, &b};

    SiteRun run;
    run.members = {0, 1};

    // Merging that retains 60% of the minimum member spanning reads (24 / 40) is kept.
    StagedSite kept = make_site(24);
    REQUIRE_FALSE(ProposalStep::loses_spanning_reads(sites, run, kept));

    // Merging that drops below 60% of the minimum member spanning reads (23 / 40) is rejected.
    StagedSite dropped = make_site(23);
    REQUIRE(ProposalStep::loses_spanning_reads(sites, run, dropped));

    // A single-member run is never rejected.
    SiteRun single;
    single.members = {0};
    REQUIRE_FALSE(ProposalStep::loses_spanning_reads(sites, single, dropped));

    // Low-depth members (< 10 spanning reads) are never rejected.
    StagedSite low_a = make_site(9);
    StagedSite low_b = make_site(20);
    std::vector<StagedSite*> low_sites{&low_a, &low_b};
    StagedSite low_merged = make_site(1);
    REQUIRE_FALSE(ProposalStep::loses_spanning_reads(low_sites, run, low_merged));

    // Missing scores on the merged site or any member leave the merge alone.
    StagedSite unscored;
    REQUIRE_FALSE(ProposalStep::loses_spanning_reads(sites, run, unscored));
    std::vector<StagedSite*> partial_sites{&a, &unscored};
    REQUIRE_FALSE(ProposalStep::loses_spanning_reads(partial_sites, run, dropped));
}


TEST_CASE("A multi-site HiFi run recovering an existing allele distinct from a strand call is built",
          "[proposal_step]") {
    SiteRun single;
    single.members = {0};

    SiteRun multi;
    multi.members = {0, 1};

    SiteRun widened;
    widened.members = {0};
    widened.left_nodes.resize(2);

    // Widened runs are always built, even without a new walk.
    REQUIRE(ProposalStep::should_build_without_new_walk(false, widened, false, false));
    REQUIRE(ProposalStep::should_build_without_new_walk(true, widened, false, false));

    // A multi-site HiFi run whose proposal matches an existing allele (e.g. REF) distinct from
    // what a strand was called as must be built and re-genotyped so the recovered allele can win.
    REQUIRE(ProposalStep::should_build_without_new_walk(false, multi, true, true));

    // Unchanged calls, single-site runs, assembly runs, and non-HiFi (ONT) runs keep prior gating.
    REQUIRE_FALSE(ProposalStep::should_build_without_new_walk(false, multi, false, true));
    REQUIRE_FALSE(ProposalStep::should_build_without_new_walk(false, single, true, true));
    REQUIRE_FALSE(ProposalStep::should_build_without_new_walk(true, multi, true, true));
    REQUIRE_FALSE(ProposalStep::should_build_without_new_walk(false, multi, true, false));
}

TEST_CASE("Called edits on widened run extensions are preserved when uncovered by the merged site",
          "[proposal_step]") {
    bdsg::HashGraph graph;
    const string n1_seq(200, 'A');
    const handle_t h0 = graph.create_handle("CCCCGGGG", 1);
    const handle_t h1 = graph.create_handle(n1_seq, 2);
    const handle_t h2 = graph.create_handle("TTTT", 3);
    const handle_t h3 = graph.create_handle("ACGTACGT", 4);
    graph.create_edge(h0, h1);
    graph.create_edge(h1, h2);
    graph.create_edge(h2, h3);

    PhaseTable phases;
    phases.freeze_for_render(true);

    auto make_edit = [&](const string& id, handle_t step, size_t at, size_t removed,
                         const string& added, const vector<int>& gt) {
        StagedSite s;
        s.id = id;
        s.record_key = record_key_of(id);
        s.genotype = gt;
        s.ploidy = 2;
        s.alleles.ref_allele = 0;
        s.alleles.walks = {{step}, {step}};
        s.alleles.edits.resize(2);
        s.alleles.edits[1].push_back(AlleleEdit{.step = 0, .at = at, .removed = removed,
                                                .added = added});
        return s;
    };

    // Merged read-consensus run spanning h0 -> h1 -> h2 -> h3 with a single SNV on h0 only.
    StagedSite merged;
    merged.id = ">1>4";
    merged.record_key = record_key_of(merged.id);
    merged.genotype = {0, 1};
    merged.ploidy = 2;
    merged.alleles.ref_allele = 0;
    merged.alleles.walks = {{h0, h1, h2, h3}, {h0, h1, h2, h3}};
    merged.alleles.edits.resize(2);
    merged.alleles.edits[1].push_back(AlleleEdit{.step = 0, .at = 2, .removed = 1, .added = "T"});

    // 1. Uncalled edit on h1 is absorbed.
    const StagedSite uncalled = make_edit("op2.164.IT.ref", h1, 164, 0, "T", {0, 0});
    REQUIRE(edit_covered_by_merged(graph, phases, uncalled, merged));

    // 2. Called 1bp insertion on h1 far from any edit in merged (like 53528051 A->AT) is preserved.
    const StagedSite called_uncovered = make_edit("op2.164.IT", h1, 164, 0, "T", {0, 1});
    REQUIRE_FALSE(edit_covered_by_merged(graph, phases, called_uncovered, merged));

    // 3. Called edit directly overlapping merged edit on h0 is absorbed.
    const StagedSite called_overlap = make_edit("op1.2.ST", h0, 2, 1, "T", {0, 1});
    REQUIRE(edit_covered_by_merged(graph, phases, called_overlap, merged));

    // 4. Called edit shifted onto an adjacent node (within 16 bp, identical change) is absorbed.
    merged.alleles.edits[1].push_back(AlleleEdit{.step = 2, .at = 0, .removed = 1, .added = "A"});
    const StagedSite shifted_neighbor = make_edit("op2.199.SA", h1, 199, 1, "A", {0, 1});
    REQUIRE(edit_covered_by_merged(graph, phases, shifted_neighbor, merged));

    // 5. Called insertion shifted inside a repeat on the same node (same delta, <=32 bp) is absorbed.
    merged.alleles.edits[1].push_back(AlleleEdit{.step = 1, .at = 10, .removed = 0, .added = "A"});
    const StagedSite shifted_indel = make_edit("op2.22.IA", h1, 22, 0, "A", {0, 1});
    REQUIRE(edit_covered_by_merged(graph, phases, shifted_indel, merged));

    // 6. Distinct edit far from the same-node indel is still preserved.
    const StagedSite far_snv = make_edit("op2.180.SG", h1, 180, 1, "G", {0, 1});
    REQUIRE_FALSE(edit_covered_by_merged(graph, phases, far_snv, merged));

    // 7. Called edit on a reverse-orientation step matching forward merged edit is absorbed.
    const StagedSite rev_overlap = make_edit("op1.rev.SA", graph.flip(h0), 5, 1, "A", {0, 1});
    REQUIRE(edit_covered_by_merged(graph, phases, rev_overlap, merged));

    // 8. Called edit on a node omitted from every called allele of merged is absorbed.
    StagedSite del_merged;
    del_merged.id = ">1>4.del";
    del_merged.record_key = record_key_of(del_merged.id);
    del_merged.genotype = {1, 1};
    del_merged.ploidy = 2;
    del_merged.alleles.ref_allele = 0;
    del_merged.alleles.walks = {{h0, h1, h2, h3}, {h0, h3}};
    del_merged.alleles.edits.resize(2);
    REQUIRE(edit_covered_by_merged(graph, phases, called_uncovered, del_merged));

    // 9. Called edit when merged carries a walkless sequence allele is absorbed.
    StagedSite seq_merged;
    seq_merged.id = ">1>4.seq";
    seq_merged.record_key = record_key_of(seq_merged.id);
    seq_merged.genotype = {0, 1};
    seq_merged.ploidy = 2;
    seq_merged.alleles.ref_allele = 0;
    seq_merged.alleles.walks = {{h0, h1, h2, h3}, {}};
    seq_merged.alleles.edits.resize(2);
    REQUIRE(edit_covered_by_merged(graph, phases, called_uncovered, seq_merged));

    // 10. edits_between records edits on right_nodes[..n-2] without blocking the merge.
    SiteRun run;
    run.members = {0};
    run.right_nodes = {h1, h2};
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;
    edits_on[graph.get_id(h1)].push_back(&called_uncovered);
    vector<size_t> found;
    REQUIRE_FALSE(edits_between(graph, phases, edits_on, run, found));
    REQUIRE(found == vector<size_t>({called_uncovered.record_key}));
}


TEST_CASE("Absorbed single-site parents remove children whose record_key changed in the same commit pass",
          "[proposal_step]") {
    StagedSiteTable staged; staged.start(1);
    StagedSite parent;
    parent.id = ">10>20";
    parent.record_key = record_key_of(parent.id);
    const size_t old_parent_key = parent.record_key;
    staged.add_top_level(std::move(parent));

    StagedSite child;
    child.id = ">12>18";
    child.record_key = record_key_of(child.id);
    const size_t old_child_key = child.record_key;
    child.placement.level = 1;
    child.placement.parent_record_key = old_parent_key;
    staged.add_nested(std::move(child));

    StagedSite grandchild;
    grandchild.id = ">14>16";
    grandchild.record_key = record_key_of(grandchild.id);
    const size_t old_grand_key = grandchild.record_key;
    grandchild.placement.level = 2;
    grandchild.placement.parent_record_key = old_child_key;
    staged.add_nested(std::move(grandchild));

    staged.gather_nested();
    REQUIRE(staged.children_of(old_parent_key) != nullptr);

    // Record the parent before in-place replacements run in commit().
    unordered_set<size_t> absorbed_parents{old_parent_key, old_child_key};
    unordered_set<size_t> absorbed;

    // Simulate both parent (extended single-site run) and child (merged nested run) being replaced
    // in place with new record keys while child keeps parent_record_key == old_parent_key.
    const size_t new_parent_key = record_key_of(">9>21");
    staged.queue(0)[0].id = ">9>21";
    staged.queue(0)[0].record_key = new_parent_key;

    const size_t new_child_key = record_key_of(">11>19");
    staged.nested()[0].id = ">11>19";
    staged.nested()[0].record_key = new_child_key;

    // Deferred expansion reads the child's new record_key instead of the stale old_child_key.
    ProposalStep::expand_absorbed_parents(staged, absorbed_parents, absorbed);
    REQUIRE(absorbed.contains(new_child_key));
    REQUIRE_FALSE(absorbed.contains(old_child_key));

    unordered_set<size_t> removed;
    staged.remove_with_nested(absorbed, [&](const StagedSite& gone) {
        removed.insert(gone.record_key);
    });
    REQUIRE(removed.contains(new_child_key));
    REQUIRE(removed.contains(old_grand_key));
    REQUIRE_FALSE(removed.contains(new_parent_key));
    REQUIRE(staged.queue(0).size() == 1);
    REQUIRE(staged.queue(0)[0].record_key == new_parent_key);
    REQUIRE(staged.nested().empty());
}

}
}
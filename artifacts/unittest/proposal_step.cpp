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
#include "../read_consensus_step.hpp"
#include "../site_run.hpp"
#include "../staged_site.hpp"
#include "../vcf_record.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../../src/sorted_vcf_writer.hpp"
#include "../allele_likelihood.hpp"
#include "../assembly_marks.hpp"
#include "../block_records.hpp"
#include "../flat_record_planner.hpp"
#include "../genotype_linker.hpp"
#include "../in_memory_read_source.hpp"
#include "../read_likelihood_caller.hpp"
#include "../read_strands.hpp"
#include "../staged_site_emitter.hpp"
#include "support/decomposition_pair.hpp"
#include "support/nested_graph.hpp"

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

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

TEST_CASE("pin_genotype collapses genotype likelihoods and marks the score pinned",
          "[proposal_step]") {
    StagedSite site;
    site.ploidy = 2;
    site.genotype = {0, 0};
    site.score = make_unique<SiteScore>();
    site.score->genotype_lls = {{{0, 0}, -10.0}, {{0, 1}, -2.5}, {{1, 1}, -8.0}};
    site.score->alt_ploidy_best = {1};

    ProposalStep::pin_genotype(site, {1, 0});

    REQUIRE(site.genotype == vector<int>{1, 0});
    REQUIRE(site.score->pinned);
    REQUIRE(site.score->genotype_lls.size() == 1);
    REQUIRE(site.score->genotype_lls.at({0, 1}) == Approx(-2.5));
    REQUIRE(site.score->alt_ploidy_info == nullptr);
    REQUIRE(site.score->alt_ploidy_best.empty());
}

TEST_CASE("edit_covered_by_merged guards called edits on visited nodes without a covering edit",
          "[proposal_step]") {
    bdsg::HashGraph graph;
    const handle_t h1 = graph.create_handle("ACGTACGT");
    const handle_t h2 = graph.create_handle("TTTTGGGG");
    const handle_t h3 = graph.create_handle("CCCCAAAA");
    graph.create_edge(h1, h2);
    graph.create_edge(h2, h3);

    PhaseTable phases;
    StagedSite merged;
    merged.alleles.walks = {{h1, h2, h3}, {h1, h2, h3}};
    merged.alleles.edits.resize(2);
    merged.genotype = {0, 1};

    StagedSite edit;
    edit.record_key = 42;
    edit.alleles.ref_allele = 0;
    edit.alleles.walks = {{h2}, {h2}};
    edit.alleles.edits.resize(2);
    edit.alleles.edits[1].push_back(AlleleEdit{.step = 0, .at = 2, .removed = 1, .added = "A"});

    // Uncalled edit is always safe to absorb.
    edit.genotype = {0, 0};
    REQUIRE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));

    // Called edit on a node visited by `merged` with no covering edit must NOT be absorbed.
    edit.genotype = {0, 1};
    REQUIRE_FALSE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));

    // Called edit on a node NOT visited by `merged` must NOT silently be absorbed.
    const Traversal saved_walk = merged.alleles.walks[1];
    merged.alleles.walks[1] = {saved_walk.front(), saved_walk.back()};
    REQUIRE_FALSE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));

    // Walkless merged allele must NOT falsely claim coverage of a called edit.
    merged.alleles.walks[1].clear();
    REQUIRE_FALSE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));
    merged.alleles.walks[1] = saved_walk;

    // Touching/different base change on the same node must NOT falsely match.
    merged.alleles.edits[1] = {AlleleEdit{.step = 1, .at = 2, .removed = 1, .added = "C"}};
    REQUIRE_FALSE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));

    // Same-delta shifted indel elsewhere on the same node must NOT falsely match.
    edit.alleles.edits[1] = {AlleleEdit{.step = 0, .at = 1, .removed = 0, .added = "G"}};
    merged.alleles.edits[1] = {AlleleEdit{.step = 1, .at = 6, .removed = 0, .added = "G"}};
    REQUIRE_FALSE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));

    // Exact matching edit on one strand covers a het (0/1) edit.
    edit.alleles.edits[1] = {AlleleEdit{.step = 0, .at = 2, .removed = 1, .added = "A"}};
    merged.alleles.edits[1] = {AlleleEdit{.step = 1, .at = 2, .removed = 1, .added = "A"}};
    REQUIRE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));

    // Homozygous alt (1/1) edit requires BOTH called strands of `merged` to spell it.
    edit.genotype = {1, 1};
    REQUIRE_FALSE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));
    merged.alleles.edits[0] = {AlleleEdit{.step = 1, .at = 2, .removed = 1, .added = "A"}};
    REQUIRE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));

    // A disjoint additional edit elsewhere on the same node still preserves `edit`.
    edit.genotype = {0, 1};
    merged.genotype = {0, 1};
    merged.alleles.edits[0].clear();
    merged.alleles.edits[1] = {AlleleEdit{.step = 1, .at = 2, .removed = 1, .added = "A"},
                               AlleleEdit{.step = 1, .at = 6, .removed = 1, .added = "C"}};
    REQUIRE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));

    // An overlapping edit on the same node conflicts with `edit` and must be refused.
    merged.alleles.edits[1] = {AlleleEdit{.step = 1, .at = 2, .removed = 1, .added = "A"},
                               AlleleEdit{.step = 1, .at = 2, .removed = 2, .added = "AC"}};
    REQUIRE_FALSE(ProposalStep::edit_covered_by_merged(graph, phases, edit, merged));
}

TEST_CASE("widened_outer_bounds reports only the outer nodes of widened sides",
          "[proposal_step]") {
    bdsg::HashGraph graph;
    const handle_t h1 = graph.create_handle("AAAA");
    const handle_t h2 = graph.create_handle("CCCC");
    const handle_t h3 = graph.create_handle("GGGG");
    const handle_t h4 = graph.create_handle("TTTT");

    SiteRun run;
    REQUIRE(ReadConsensusStep::widened_outer_bounds(graph, run).empty());

    run.left_nodes = {h1, h2};
    REQUIRE(ReadConsensusStep::widened_outer_bounds(graph, run) == vector<nid_t>{graph.get_id(h1)});

    run.right_nodes = {h3, h4};
    REQUIRE(ReadConsensusStep::widened_outer_bounds(graph, run)
            == vector<nid_t>{graph.get_id(h1), graph.get_id(h4)});
}

TEST_CASE("ReadConsensusParams keeps HiFi policy fields independent of keep_homopolymer_lengths",
          "[proposal_step]") {
    ReadConsensusParams params;
    params.keep_homopolymer_lengths = false;
    params.homopolymer_min_run = 0;
    REQUIRE_FALSE(params.use_repeat_consensus_ext());
    REQUIRE_FALSE(params.boundary_flanks);
    REQUIRE_FALSE(params.keep_repeat_interval_runs);
    REQUIRE_FALSE(params.pin_phased_consensus);
}

TEST_CASE("spell_called applies called edits on left_nodes and right_nodes per strand",
          "[proposal_step]") {
    bdsg::HashGraph raw_graph;
    // Outer left: TT, inner left: AAAA, site start: C, mid: GGGG (alt: AAAA), site end: T, inner right: CCCC, outer right: AA.
    const handle_t h_lout = raw_graph.create_handle("TT", 1);
    const handle_t h_lin = raw_graph.create_handle("AAAA", 2);
    const handle_t h_s = raw_graph.create_handle("C", 3);
    const handle_t h_mid = raw_graph.create_handle("GGGG", 4);
    const handle_t h_mid2 = raw_graph.create_handle("TTTT", 5);
    const handle_t h_e = raw_graph.create_handle("T", 6);
    const handle_t h_rin = raw_graph.create_handle("CCCC", 7);
    const handle_t h_rout = raw_graph.create_handle("AA", 8);
    raw_graph.create_edge(h_lout, h_lin);
    raw_graph.create_edge(h_lin, h_s);
    raw_graph.create_edge(h_s, h_mid);
    raw_graph.create_edge(h_s, h_mid2);
    raw_graph.create_edge(h_mid, h_e);
    raw_graph.create_edge(h_mid2, h_e);
    raw_graph.create_edge(h_e, h_rin);
    raw_graph.create_edge(h_rin, h_rout);
    const path_handle_t ref_path = raw_graph.create_path_handle("chr1");
    for (handle_t h : {h_lout, h_lin, h_s, h_mid, h_e, h_rin, h_rout}) {
        raw_graph.append_step(ref_path, h);
    }
    bdsg::PositionOverlay graph(&raw_graph);
    IntegratedSnarlFinder finder(raw_graph);
    DecompositionPair pair(raw_graph, finder);
    EditSnarlDecompositionOverlay overlay(pair.distance_index, raw_graph);

    auto add_phase = [&](PhaseTable& phases, size_t key, int t0, int t1) {
        PhaseCall call;
        call.record_key = key;
        call.contig = "chr1";
        call.trav_first = t0;
        call.trav_second = t1;
        call.ploidy = 2;
        phases.calls().push_back(call);
    };

    PhaseTable phases;
    add_phase(phases, 1, 0, 0);
    add_phase(phases, 2, 0, 1);
    add_phase(phases, 3, 1, 0);
    phases.freeze_for_render(true);

    StagedSiteTable staged;
    staged.start(1);

    StagedSite s1;
    s1.record_key = 1;
    s1.net = find_snarl(overlay, raw_graph, 3, 6);
    s1.alleles.ref_allele = 0;
    s1.alleles.walks = {{h_s, h_mid, h_e}};
    s1.genotype = {0, 0};

    // Edit site on h_lin: strand 1 mutates index 1 A -> G (AAAA -> AGAA).
    StagedSite edit_l;
    edit_l.record_key = 2;
    edit_l.alleles.ref_allele = 0;
    edit_l.alleles.walks = {{h_lin}, {h_lin}};
    edit_l.alleles.edits.resize(2);
    edit_l.alleles.edits[1].push_back(AlleleEdit{.step = 0, .at = 1, .removed = 1, .added = "G"});
    edit_l.genotype = {0, 1};

    // Edit site on h_rin: strand 0 mutates index 2 C -> T (CCCC -> CCTC).
    StagedSite edit_r;
    edit_r.record_key = 3;
    edit_r.alleles.ref_allele = 0;
    edit_r.alleles.walks = {{h_rin}, {h_rin}};
    edit_r.alleles.edits.resize(2);
    edit_r.alleles.edits[1].push_back(AlleleEdit{.step = 0, .at = 2, .removed = 1, .added = "T"});
    edit_r.genotype = {1, 0};

    staged.add_top_level(std::move(edit_l));
    staged.add_top_level(std::move(edit_r));
    const auto by_key = staged.by_key();
    unordered_map<nid_t, vector<const StagedSite*>> edits_on;
    edits_on[graph.get_id(h_lin)].push_back(by_key.at(2));
    edits_on[graph.get_id(h_rin)].push_back(by_key.at(3));

    AlleleSplicer splicer(graph, overlay, phases);
    ProposalParts parts;
    parts.graph = &graph;
    parts.sites = &overlay;
    parts.phase_table = &phases;
    parts.staged_sites = &staged;

    vector<StagedSite*> sites{&s1};
    SiteRun run;
    run.members = {0};
    run.left_nodes = {h_lout, h_lin, h_s};
    run.right_nodes = {h_e, h_rin, h_rout};

    string called[2] = {"STALE", "STALE"};
    bool crosses[2] = {true, true};
    spell_called(parts, splicer, sites, run, called, crosses, &edits_on);
    REQUIRE(crosses[0]);
    REQUIRE(crosses[1]);
    // Strand 0 gets edit_r (CCTC) and ref h_lin (AAAA).
    REQUIRE(called[0] == "AAAACGGGGTCCTC");
    // Strand 1 gets edit_l (AGAA) and ref h_rin (CCCC).
    REQUIRE(called[1] == "AGAACGGGGTCCCC");
}

TEST_CASE("strip_bound_flank trims matching flanks and rejects altered flanks",
          "[proposal_step]") {
    REQUIRE(ReadConsensusStep::strip_bound_flank("ACGT" "TTAA" "GGCC", "ACGT", "GGCC")
            == optional<string>("TTAA"));
    REQUIRE_FALSE(ReadConsensusStep::strip_bound_flank("ACGA" "TTAA" "GGCC", "ACGT", "GGCC"));
    REQUIRE_FALSE(ReadConsensusStep::strip_bound_flank("ACGT" "TTAA" "GGCA", "ACGT", "GGCC"));
    REQUIRE_FALSE(ReadConsensusStep::strip_bound_flank("ACG", "ACGT", "GGCC"));
}

TEST_CASE("loses_spanning_reads flags depleted merges and spares well-supported ones",
          "[proposal_step]") {
    StagedSite m1;
    m1.score = make_unique<SiteScore>();
    m1.score->spans.reads = 30;
    StagedSite m2;
    m2.score = make_unique<SiteScore>();
    m2.score->spans.reads = 28;
    vector<StagedSite*> sites{&m1, &m2};

    SiteRun run;
    run.members = {0, 1};

    StagedSite merged;
    merged.score = make_unique<SiteScore>();
    merged.score->spans.reads = 10;
    REQUIRE(ProposalStep::loses_spanning_reads(sites, run, merged));

    merged.score->spans.reads = 25;
    REQUIRE_FALSE(ProposalStep::loses_spanning_reads(sites, run, merged));

    // Un-widened single-member run is never refused for low span.
    SiteRun single;
    single.members = {0};
    merged.score->spans.reads = 5;
    REQUIRE_FALSE(ProposalStep::loses_spanning_reads(sites, single, merged));

    // Widened single-member run IS checked for depleted spanning reads.
    bdsg::HashGraph g;
    handle_t h1 = g.create_handle("ACGT");
    handle_t h2 = g.create_handle("TGCA");
    single.left_nodes = {h1, h2};
    REQUIRE(ProposalStep::loses_spanning_reads(sites, single, merged));
    merged.score->spans.reads = 25;
    REQUIRE_FALSE(ProposalStep::loses_spanning_reads(sites, single, merged));
}

TEST_CASE("should_build_without_new_walk handles widened and HiFi multi-site runs",
          "[proposal_step]") {
    SiteRun single;
    single.members = {0};
    REQUIRE_FALSE(ProposalStep::should_build_without_new_walk(false, single, false, false));
    REQUIRE_FALSE(ProposalStep::should_build_without_new_walk(false, single, true, true));

    SiteRun multi;
    multi.members = {0, 1};
    REQUIRE_FALSE(ProposalStep::should_build_without_new_walk(false, multi, true, false));
    REQUIRE(ProposalStep::should_build_without_new_walk(false, multi, true, true));

    bdsg::HashGraph graph;
    single.left_nodes = {graph.create_handle("A"), graph.create_handle("C")};
    REQUIRE(ProposalStep::should_build_without_new_walk(false, single, false, false));
}


TEST_CASE("match_diploid_clusters breaks equal-length ties deterministically",
          "[proposal_step]") {
    {
        const string called[2] = {"AAAA", "AAAAAAAA"};
        REQUIRE(ReadConsensusStep::match_diploid_clusters(called, "AAAAAAA", "AAA"));
        REQUIRE_FALSE(ReadConsensusStep::match_diploid_clusters(called, "AAA", "AAAAAAA"));
    }
    {
        const string called[2] = {"ACGT", "TGCA"};
        REQUIRE(ReadConsensusStep::match_diploid_clusters(called, "TGCA", "GGGG"));
        REQUIRE_FALSE(ReadConsensusStep::match_diploid_clusters(called, "GGGG", "TGCA"));
    }
    {
        const string called[2] = {"ACGT", "TGCA"};
        const string p0 = "TGCT";  // Hamming 1 to called[1], 3 to called[0]
        const string p1 = "ACGA";  // Hamming 1 to called[0], 3 to called[1]
        const bool swap_ab = ReadConsensusStep::match_diploid_clusters(called, p0, p1);
        const bool swap_ba = ReadConsensusStep::match_diploid_clusters(called, p1, p0);
        REQUIRE(swap_ab);
        REQUIRE_FALSE(swap_ba);
        const string assigned_ab[2] = {swap_ab ? p1 : p0, swap_ab ? p0 : p1};
        const string assigned_ba[2] = {swap_ba ? p0 : p1, swap_ba ? p1 : p0};
        REQUIRE(assigned_ab[0] == assigned_ba[0]);
        REQUIRE(assigned_ab[1] == assigned_ba[1]);
    }
}


TEST_CASE("StagedSiteEmitter emits INFO/PINNED on pinned records and omits it on unpinned records",
          "[proposal_step]") {
    bdsg::HashGraph raw;
    const handle_t h1 = raw.create_handle("CCGGAATTCCGG", 1);
    const handle_t h2 = raw.create_handle("G", 2);
    const handle_t h3 = raw.create_handle("A", 3);
    const handle_t h4 = raw.create_handle("TTGGCCAATTGG", 4);
    const handle_t h5 = raw.create_handle("C", 5);
    const handle_t h6 = raw.create_handle("T", 6);
    const handle_t h7 = raw.create_handle("AACCTTGGCCAA", 7);
    raw.create_edge(h1, h2); raw.create_edge(h1, h3);
    raw.create_edge(h2, h4); raw.create_edge(h3, h4);
    raw.create_edge(h4, h5); raw.create_edge(h4, h6);
    raw.create_edge(h5, h7); raw.create_edge(h6, h7);
    const path_handle_t refp = raw.create_path_handle("chr1");
    for (handle_t h : {h1, h2, h4, h5, h7}) {
        raw.append_step(refp, h);
    }
    bdsg::PositionOverlay graph(&raw);
    IntegratedSnarlFinder finder(raw);
    DecompositionPair pair(raw, finder);
    EditSnarlDecompositionOverlay overlay(pair.distance_index, raw);

    InMemorySiteReadSource source;
    QualAdjAlignmentScorer qual_scorer;
    MatrixAlignmentScorer plain_scorer;
    AlleleLikelihoodParams scoring;
    GraphAlignedAlleleLikelihoodCalculator calc(graph, source, qual_scorer, plain_scorer, scoring);
    ReadLikelihoodSnarlCaller genotyper(calc);

    PhaseTable phases;
    phases.freeze_for_render(false);
    AlleleSplicer splicer(graph, overlay, phases);
    GenotypeLinker linker;
    ReadStrandTable read_strands;
    BlockRecordWriter block_records;
    AssemblyMarks assembly_marks(graph, overlay, splicer);
    SortedVCFWriter writer("HG002");

    StagedSite s_pinned;
    s_pinned.id = ">1>4";
    s_pinned.record_key = record_key_of(s_pinned.id);
    s_pinned.net = find_snarl(overlay, raw, 1, 4);
    s_pinned.alleles.ref_allele = 0;
    s_pinned.alleles.walks = {{h1, h2, h4}, {h1, h3, h4}};
    s_pinned.genotype = {0, 1};
    s_pinned.ploidy = 2;
    s_pinned.reference.path_name = "chr1";
    s_pinned.reference.offset = 0;
    s_pinned.score = std::make_unique<SiteScore>();
    s_pinned.score->genotype_lls = {{{0, 0}, -20.0}, {{0, 1}, -2.0}, {{1, 1}, -20.0}};
    s_pinned.score->gq = 18.0;
    s_pinned.score->gq_undiscounted = 18.0;
    s_pinned.score->gq_fraction = 0.9;
    s_pinned.score->posterior = 0.99;
    s_pinned.score->n_reads = 10;
    s_pinned.score->allele_support = {5, 5};
    ProposalStep::pin_genotype(s_pinned, {0, 1});

    StagedSite s_unpinned;
    s_unpinned.id = ">4>7";
    s_unpinned.record_key = record_key_of(s_unpinned.id);
    s_unpinned.net = find_snarl(overlay, raw, 4, 7);
    s_unpinned.alleles.ref_allele = 0;
    s_unpinned.alleles.walks = {{h4, h5, h7}, {h4, h6, h7}};
    s_unpinned.genotype = {0, 1};
    s_unpinned.ploidy = 2;
    s_unpinned.reference.path_name = "chr1";
    s_unpinned.reference.offset = 13;
    s_unpinned.score = std::make_unique<SiteScore>();
    s_unpinned.score->genotype_lls = {{{0, 0}, -20.0}, {{0, 1}, -2.0}, {{1, 1}, -20.0}};
    s_unpinned.score->gq = 18.0;
    s_unpinned.score->gq_undiscounted = 18.0;
    s_unpinned.score->gq_fraction = 0.9;
    s_unpinned.score->posterior = 0.99;
    s_unpinned.score->n_reads = 10;
    s_unpinned.score->allele_support = {5, 5};

    unordered_map<size_t, StagedSite*> rendered = {{s_pinned.record_key, &s_pinned}, {s_unpinned.record_key, &s_unpinned}};
    FlatRecordPlanner flat_records(FlatRecordPlanner::Parts{
        .graph = graph,
        .sites = overlay,
        .splicer = splicer,
        .linker = linker,
        .phase_table = phases,
        .read_strands = read_strands,
        .rendered_sites = rendered,
        .block_records = block_records,
        .output = writer,
    });
    const string sample_name = "HG002";
    StagedSiteEmitter emitter(StagedSiteEmitter::Parts{
        .graph = graph,
        .sites = overlay,
        .genotyper = genotyper,
        .splicer = splicer,
        .linker = linker,
        .phase_table = phases,
        .read_strands = read_strands,
        .rendered_sites = rendered,
        .flat_records = flat_records,
        .block_records = block_records,
        .assembly_marks = assembly_marks,
        .sample_name = sample_name,
        .vcf_writer = writer,
    });
    StagedSiteEmitter::Options opts;
    opts.consensus_alleles = true;
    emitter.configure(opts);
    emitter.add_header_lines(false);
    genotyper.add_header_lines(writer);
    emitter.write_site(s_pinned, {0, 1});
    emitter.write_site(s_unpinned, {0, 1});

    std::ostringstream vcf;
    writer.set_contigs({{"chr1", graph.get_path_length(refp)}});
    writer.write_variants(vcf);
    const string text = vcf.str();
    REQUIRE(text.find("##INFO=<ID=PINNED,Number=0,Type=Flag,") != string::npos);

    string pinned_line;
    string unpinned_line;
    std::istringstream in(text);
    for (string line; std::getline(in, line);) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        if (line.find(">1>4") != string::npos) {
            pinned_line = line;
        } else if (line.find(">4>7") != string::npos) {
            unpinned_line = line;
        }
    }
    REQUIRE(!pinned_line.empty());
    REQUIRE(!unpinned_line.empty());
    REQUIRE(pinned_line.find("PINNED") != string::npos);
    REQUIRE(unpinned_line.find("PINNED") == string::npos);
}

}
}

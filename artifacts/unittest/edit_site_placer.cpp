/// \file edit_site_placer.cpp
///
/// Unit tests for EditSitePlacer homopolymer-branch suppression: pure homopolymer indel edits
/// whose run straddles a node boundary into a branching homopolymer snarl are suppressed when
/// `suppress_branch_hp_edits` is enabled, while self-contained linear HP indels, non-HP indels,
/// and single-branch base mismatches are preserved.

#include <string>
#include <vector>

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include "../../src/integrated_snarl_finder.hpp"
#include "../../src/unittest/catch.hpp"
#include "../edit_site_placer.hpp"
#include "support/decomposition_pair.hpp"

namespace vg {
namespace unittest {

using namespace std;
using namespace vg::multipass;

namespace {

EditCandidate make_indel(nid_t node, uint32_t offset, char kind, const string& seq,
                         const vector<nid_t>& walk) {
    EditCandidate c;
    c.node = node;
    c.offset = offset;
    c.ref = 'C';
    c.alt = 0;
    c.kind = kind;
    c.sequence = seq;
    c.walk = walk;
    c.span = (kind == 'D') ? (uint32_t)seq.size() + 1 : 1;
    c.homopolymer = 6;
    c.alt_fragments = 12;
    c.ref_fragments = 12;
    return c;
}

vector<HeldEdit> run_free_edits(bdsg::HashGraph& graph, const vector<EditCandidate>& cands,
                                bool suppress_branch_hp, vector<EditOutcome>* outcomes_out) {
    bdsg::PositionOverlay overlay_graph(&graph);
    IntegratedSnarlFinder finder(graph);
    DecompositionPair pair(graph, finder);
    EditSnarlDecompositionOverlay sites(pair.adapter, graph);
    DescentCounters counters;
    DescentPolicy policy;
    policy.configure(&graph, &sites, &counters);
    ReferencePathTable ref_paths;
    EditOutcomes outcomes(1);
    EditCallBar bar;
    bar.indel_min_alt_fragments = 4;
    bar.indel_min_fraction = 0.2;
    bar.indel_max_homopolymer = 0;

    EditSitePlacer placer;
    placer.configure(EditSitePlacer::Parts{.graph = &overlay_graph,
                                           .descent_policy = &policy,
                                           .edit_source = nullptr,
                                           .edit_outcomes = &outcomes,
                                           .ref_paths = &ref_paths,
                                           .sites = &sites,
                                           .suppress_branch_hp_edits = suppress_branch_hp},
                     bar);

    vector<HeldEdit> placed;
    placer.place_free_edits(cands, [&](const HeldEdit& e) { placed.push_back(e); });
    if (outcomes_out != nullptr) {
        *outcomes_out = outcomes.all();
    }
    return placed;
}

}  // namespace

TEST_CASE("Pure HP indel on a bound node touching a branching HP snarl is suppressed when enabled",
          "[edit_site_placer]") {
    // 1 ("ACGTAC") -> [2 ("A") / 3 ("AA")] -> 4 ("AAAAGTCG")
    // Both outgoing branches of node 1 start with 'A'.
    bdsg::HashGraph g;
    g.create_handle("ACGTAC", 1);
    g.create_handle("A", 2);
    g.create_handle("AA", 3);
    g.create_handle("AAAAGTCG", 4);
    g.create_edge(g.get_handle(1), g.get_handle(2));
    g.create_edge(g.get_handle(1), g.get_handle(3));
    g.create_edge(g.get_handle(2), g.get_handle(4));
    g.create_edge(g.get_handle(3), g.get_handle(4));

    const EditCandidate hp_ins = make_indel(1, 5, 'I', "A", {1});
    vector<EditOutcome> outcomes;
    REQUIRE(run_free_edits(g, {hp_ins}, false, &outcomes).size() == 1);
    REQUIRE(run_free_edits(g, {hp_ins}, true, &outcomes).empty());
    REQUIRE(outcomes.size() == 1);
    REQUIRE(outcomes[0].placed == "hp_touches_branch");

    // Non-HP dinucleotide insertion on the exact same node/offset is preserved.
    const EditCandidate non_hp = make_indel(1, 5, 'I', "CA", {1});
    REQUIRE(run_free_edits(g, {non_hp}, true, &outcomes).size() == 1);
}

TEST_CASE("Pure HP indel on a linear chain entering a skip-edge HP join is suppressed",
          "[edit_site_placer]") {
    // Pattern of 3811275: 1 ("GCTCTC") -> [2 ("A") / skip] -> 3 ("A") -> 4 ("A") -> 5 ("AAAAAGTC")
    bdsg::HashGraph g;
    g.create_handle("GCTCTC", 1);
    g.create_handle("A", 2);
    g.create_handle("A", 3);
    g.create_handle("A", 4);
    g.create_handle("AAAAAGTC", 5);
    g.create_edge(g.get_handle(1), g.get_handle(2));
    g.create_edge(g.get_handle(1), g.get_handle(3));
    g.create_edge(g.get_handle(2), g.get_handle(3));
    g.create_edge(g.get_handle(3), g.get_handle(4));
    g.create_edge(g.get_handle(4), g.get_handle(5));

    // Anchor at start of node 5 (offset 0, 'A') deleting 'A' touches the left branch join.
    const EditCandidate hp_del = make_indel(5, 0, 'D', "A", {5});
    vector<EditOutcome> outcomes;
    REQUIRE(run_free_edits(g, {hp_del}, true, &outcomes).empty());
    REQUIRE(outcomes.size() == 1);
    REQUIRE(outcomes[0].placed == "hp_touches_branch");

    // Self-contained interior HP indel far from any node end is preserved.
    bdsg::HashGraph lin;
    lin.create_handle("ACGTACGTAAAAAAGTCGTCGT", 10);
    const EditCandidate interior_hp = make_indel(10, 7, 'I', "A", {10});
    REQUIRE(run_free_edits(lin, {interior_hp}, true, &outcomes).size() == 1);
}

TEST_CASE("Pure HP insertion touching a branch with only one matching base branch is preserved",
          "[edit_site_placer]") {
    // Pattern of 8429944: 1 ("TTTTTT") -> [2 ("T") / 3 ("A")] -> 4 ("AAAAAGTC")
    bdsg::HashGraph g;
    g.create_handle("TTTTTT", 1);
    g.create_handle("T", 2);
    g.create_handle("A", 3);
    g.create_handle("AAAAAGTC", 4);
    g.create_edge(g.get_handle(1), g.get_handle(2));
    g.create_edge(g.get_handle(1), g.get_handle(3));
    g.create_edge(g.get_handle(2), g.get_handle(4));
    g.create_edge(g.get_handle(3), g.get_handle(4));

    const EditCandidate single_br = make_indel(1, 5, 'I', "A", {1});
    vector<EditOutcome> outcomes;
    REQUIRE(run_free_edits(g, {single_br}, true, &outcomes).size() == 1);
}

TEST_CASE("Multi-node walk HP indel crossing a branching HP snarl is suppressed",
          "[edit_site_placer]") {
    // Multi-node c.walk along the skip edge spanning from anchor node across the HP branch to a
    // trailing non-A base (pattern of op115097673.46.IA):
    //   1 ("ATGAGCCAAAAAA") -> [2 ("A") / skip] -> 4 ("A") -> 5 ("AAAAGTCG")
    bdsg::HashGraph g;
    g.create_handle("ATGAGCCAAAAAA", 1);
    g.create_handle("A", 2);
    g.create_handle("A", 4);
    g.create_handle("AAAAGTCG", 5);
    g.create_edge(g.get_handle(1), g.get_handle(2));
    g.create_edge(g.get_handle(1), g.get_handle(4));
    g.create_edge(g.get_handle(2), g.get_handle(4));
    g.create_edge(g.get_handle(4), g.get_handle(5));

    const EditCandidate multi_hp = make_indel(1, 6, 'I', "A", {1, 4, 5});
    vector<EditOutcome> outcomes;
    REQUIRE(run_free_edits(g, {multi_hp}, false, &outcomes).size() == 1);
    REQUIRE(run_free_edits(g, {multi_hp}, true, &outcomes).empty());
    REQUIRE(outcomes.size() == 1);
    REQUIRE(outcomes[0].placed == "hp_touches_branch");

    // Multi-node TP 8429944 pattern: 1 ("TTTTTT") -> [2 ("T") / skip] -> 4 ("A") -> 5 ("AAAAAGTC")
    // Only one outgoing branch starts with 'A', so it is preserved.
    bdsg::HashGraph g2;
    g2.create_handle("TTTTTT", 1);
    g2.create_handle("T", 2);
    g2.create_handle("A", 4);
    g2.create_handle("AAAAAGTC", 5);
    g2.create_edge(g2.get_handle(1), g2.get_handle(2));
    g2.create_edge(g2.get_handle(1), g2.get_handle(4));
    g2.create_edge(g2.get_handle(2), g2.get_handle(4));
    g2.create_edge(g2.get_handle(4), g2.get_handle(5));

    const EditCandidate single_multi = make_indel(1, 5, 'I', "A", {1, 4, 5});
    REQUIRE(run_free_edits(g2, {single_multi}, true, &outcomes).size() == 1);
}

TEST_CASE("STR indel touching a branching STR snarl is suppressed when gated",
          "[edit_site_placer]") {
    // Pattern of chr20:10746473 CCTTT>C across a branching CTTT repeat snarl:
    //   1 ("ATGCCCTTTCTTT") -> [2 ("CTTT") / skip] -> 4 ("CTTT") -> 5 ("CTTTGTCG")
    bdsg::HashGraph g;
    g.create_handle("ATGCCCTTTCTTT", 1);
    g.create_handle("CTTT", 2);
    g.create_handle("CTTT", 4);
    g.create_handle("CTTTGTCG", 5);
    g.create_edge(g.get_handle(1), g.get_handle(2));
    g.create_edge(g.get_handle(1), g.get_handle(4));
    g.create_edge(g.get_handle(2), g.get_handle(4));
    g.create_edge(g.get_handle(4), g.get_handle(5));

    const EditCandidate str_del = make_indel(1, 4, 'D', "CTTT", {1, 4, 5});
    vector<EditOutcome> outcomes;
    REQUIRE(run_free_edits(g, {str_del}, false, &outcomes).size() == 1);
    REQUIRE(run_free_edits(g, {str_del}, true, &outcomes).empty());
    REQUIRE(outcomes.size() == 1);
    REQUIRE(outcomes[0].placed == "str_touches_branch");
}

TEST_CASE("STR insertion with repeated motif reaching branching motif snarl is suppressed",
          "[edit_site_placer]") {
    // ACACAC has primitive period 2 (motif "AC"). Single-node walk reaches branching node 1.
    //   1 ("GTCACACAC") -> [2 ("AC") / 3 ("ACAC")] -> 4 ("GTCG")
    bdsg::HashGraph g;
    g.create_handle("GTCACACAC", 1);
    g.create_handle("AC", 2);
    g.create_handle("ACAC", 3);
    g.create_handle("GTCG", 4);
    g.create_edge(g.get_handle(1), g.get_handle(2));
    g.create_edge(g.get_handle(1), g.get_handle(3));
    g.create_edge(g.get_handle(2), g.get_handle(4));
    g.create_edge(g.get_handle(3), g.get_handle(4));

    const EditCandidate str_ins = make_indel(1, 2, 'I', "ACACAC", {1});
    vector<EditOutcome> outcomes;
    REQUIRE(run_free_edits(g, {str_ins}, false, &outcomes).size() == 1);
    REQUIRE(run_free_edits(g, {str_ins}, true, &outcomes).empty());
    REQUIRE(outcomes.size() == 1);
    REQUIRE(outcomes[0].placed == "str_touches_branch");
}

TEST_CASE("STR insertion touching an unrelated SNP bubble is preserved",
          "[edit_site_placer]") {
    // Single-bp SNP bubble ("A" vs "G") after an AC repeat is not a branching STR snarl.
    bdsg::HashGraph g;
    g.create_handle("GTCACAC", 1);
    g.create_handle("A", 2);
    g.create_handle("G", 3);
    g.create_handle("CGTCG", 4);
    g.create_edge(g.get_handle(1), g.get_handle(2));
    g.create_edge(g.get_handle(1), g.get_handle(3));
    g.create_edge(g.get_handle(2), g.get_handle(4));
    g.create_edge(g.get_handle(3), g.get_handle(4));

    const EditCandidate str_ins = make_indel(1, 2, 'I', "AC", {1});
    vector<EditOutcome> outcomes;
    REQUIRE(run_free_edits(g, {str_ins}, true, &outcomes).size() == 1);
}

}  // namespace unittest
}  // namespace vg

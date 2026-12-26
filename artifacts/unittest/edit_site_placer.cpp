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
                                bool suppress_branch_hp, vector<EditOutcome>* outcomes_out,
                                double indel_min_qual = 0.0) {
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
    bar.indel_min_qual = indel_min_qual;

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

    EditCandidate str_del = make_indel(1, 4, 'D', "CTTT", {1, 4, 5});
    str_del.alt_fragments = 8;
    str_del.ref_fragments = 16;
    vector<EditOutcome> outcomes;
    REQUIRE(run_free_edits(g, {str_del}, false, &outcomes).size() == 1);
    REQUIRE(run_free_edits(g, {str_del}, true, &outcomes).empty());
    REQUIRE(outcomes.size() == 1);
    REQUIRE(outcomes[0].placed == "str_touches_branch");

    // Strong STR (>= 10 alt fragments and >= 30% AF) is rescued when HiFi-gated.
    EditCandidate strong_del = make_indel(1, 4, 'D', "CTTT", {1, 4, 5});
    REQUIRE(run_free_edits(g, {strong_del}, true, &outcomes).size() == 1);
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

    EditCandidate str_ins = make_indel(1, 2, 'I', "ACACAC", {1});
    str_ins.alt_fragments = 8;
    str_ins.ref_fragments = 16;
    vector<EditOutcome> outcomes;
    REQUIRE(run_free_edits(g, {str_ins}, false, &outcomes).size() == 1);
    REQUIRE(run_free_edits(g, {str_ins}, true, &outcomes).empty());
    REQUIRE(outcomes.size() == 1);
    REQUIRE(outcomes[0].placed == "str_touches_branch");

    // Strong STR (>= 10 alt fragments and >= 30% AF) is rescued when HiFi-gated.
    EditCandidate strong_ins = make_indel(1, 2, 'I', "ACACAC", {1});
    REQUIRE(run_free_edits(g, {strong_ins}, true, &outcomes).size() == 1);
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


TEST_CASE("Compound-het STR insertions at one anchor merge when HiFi-gated",
          "[edit_site_placer]") {
    // Pattern of chr20:23744631 T -> TAC,TACACAC (1|2) along a linear CA repeat.
    bdsg::HashGraph g;
    g.create_handle("GGGTGATCCT", 1);
    g.create_handle("CACACACACACACACACTTT", 2);
    g.create_edge(g.get_handle(1), g.get_handle(2));

    EditCandidate ins2 = make_indel(1, 9, 'I', "AC", {1, 2});
    ins2.ref = 'T';
    ins2.alt_fragments = 24;
    ins2.ref_fragments = 2;
    ins2.other_fragments = 24;
    ins2.homopolymer = 1;

    EditCandidate ins6 = make_indel(1, 9, 'I', "ACACAC", {1, 2});
    ins6.ref = 'T';
    ins6.alt_fragments = 24;
    ins6.ref_fragments = 2;
    ins6.other_fragments = 24;
    ins6.homopolymer = 1;

    // ONT (suppress_branch_hp_edits = false): keeps only one indel candidate.
    vector<EditOutcome> outcomes;
    const auto ont_placed = run_free_edits(g, {ins2, ins6}, false, &outcomes);
    REQUIRE(ont_placed.size() == 1);
    REQUIRE(ont_placed[0].candidate.kind == 'I');

    // HiFi (suppress_branch_hp_edits = true): merges both into a single multi-allelic 'M' site.
    const auto hifi_placed = run_free_edits(g, {ins2, ins6}, true, &outcomes);
    REQUIRE(hifi_placed.size() == 1);
    REQUIRE(hifi_placed[0].candidate.kind == 'M');
    REQUIRE(hifi_placed[0].candidate.sequence == "T");
    REQUIRE(hifi_placed[0].candidate.alts == vector<string>{"TAC", "TACACAC"});
    REQUIRE(hifi_placed[0].alleles.sequence(g, 0) == "GGGTGATCCTCACACACACACACACACTTT");
    REQUIRE(hifi_placed[0].alleles.sequence(g, 1) == "GGGTGATCCTACCACACACACACACACACTTT");
    REQUIRE(hifi_placed[0].alleles.sequence(g, 2) == "GGGTGATCCTACACACCACACACACACACACACTTT");
}

TEST_CASE("Compound-het +1bp/-1bp HP and -2bp/-4bp STR indels merge into multi-allelic sites",
          "[edit_site_placer]") {
    SECTION("chr20:34626083 pattern: CA -> CAA,C (+1bp ins and -1bp del)") {
        bdsg::HashGraph g;
        g.create_handle("GAGACTCCGTCTC", 1);
        g.create_handle("AAAAAAAAAAAAAAA", 2);
        g.create_edge(g.get_handle(1), g.get_handle(2));

        EditCandidate ins1 = make_indel(1, 12, 'I', "A", {1, 2});
        ins1.alt_fragments = 21;
        ins1.ref_fragments = 5;
        ins1.other_fragments = 18;
        ins1.homopolymer = 15;

        EditCandidate del1 = make_indel(1, 12, 'D', "A", {1, 2});
        del1.alt_fragments = 18;
        del1.ref_fragments = 5;
        del1.other_fragments = 21;
        del1.homopolymer = 15;

        vector<EditOutcome> outcomes;
        const auto placed = run_free_edits(g, {del1, ins1}, true, &outcomes);
        REQUIRE(placed.size() == 1);
        REQUIRE(placed[0].candidate.kind == 'M');
        REQUIRE(placed[0].candidate.sequence == "CA");
        REQUIRE(placed[0].candidate.alts == vector<string>{"CAA", "C"});
    }

    SECTION("chr20:37565520 pattern: CCACA -> CCA,C (-2bp and -4bp del) capped at top 2") {
        bdsg::HashGraph g;
        g.create_handle("ATCATC", 1);
        g.create_handle("CACACACACACACTTT", 2);
        g.create_edge(g.get_handle(1), g.get_handle(2));

        EditCandidate del2 = make_indel(1, 5, 'D', "CA", {1, 2});
        del2.alt_fragments = 27;
        del2.ref_fragments = 3;
        del2.other_fragments = 30;
        del2.homopolymer = 1;

        EditCandidate del4 = make_indel(1, 5, 'D', "CACA", {1, 2});
        del4.alt_fragments = 30;
        del4.ref_fragments = 3;
        del4.other_fragments = 27;
        del4.homopolymer = 1;

        EditCandidate del6 = make_indel(1, 5, 'D', "CACACA", {1, 2});
        del6.alt_fragments = 8;
        del6.ref_fragments = 3;
        del6.other_fragments = 57;
        del6.homopolymer = 1;

        vector<EditOutcome> outcomes;
        const auto placed = run_free_edits(g, {del2, del4, del6}, true, &outcomes);
        REQUIRE(placed.size() == 1);
        REQUIRE(placed[0].candidate.kind == 'M');
        REQUIRE(placed[0].candidate.sequence == "CCACA");
        REQUIRE(placed[0].candidate.alts == vector<string>{"C", "CCA"});
    }
}

TEST_CASE("HiFi pure-HP anchor indels keep up to 6 admitted alleles while non-HiFi caps at 2",
          "[edit_site_placer]") {
    bdsg::HashGraph g;
    g.create_handle("GAGACTCCATCTC", 1);
    g.create_handle("AAAAAAAAAAAAAAAAAAGGG", 2);
    g.create_edge(g.get_handle(1), g.get_handle(2));

    auto make_hp = [](char kind, const string& seq, uint32_t alt_frags) {
        EditCandidate c = make_indel(1, 12, kind, seq, {1, 2});
        c.alt_fragments = alt_frags;
        c.ref_fragments = 4;
        c.other_fragments = 20;
        c.homopolymer = 18;
        return c;
    };

    const vector<EditCandidate> cands{
        make_hp('D', "A", 16),
        make_hp('I', "AAAAAA", 15),
        make_hp('I', "AAAAAAA", 10),
        make_hp('I', "AAAAA", 8),
        make_hp('I', "AAAAAAAA", 7),
        make_hp('I', "AAAA", 6),
        make_hp('I', "AAA", 5),
    };

    vector<EditOutcome> outcomes;
    // Non-HiFi (indel_min_qual == 0): capped at top 2 admitted indels.
    const auto non_hifi = run_free_edits(g, cands, true, &outcomes, 0.0);
    REQUIRE(non_hifi.size() == 1);
    REQUIRE(non_hifi[0].candidate.kind == 'M');
    REQUIRE(non_hifi[0].candidate.alts.size() == 2);

    // HiFi (indel_min_qual > 0): keeps up to 6 admitted pure-HP indels (including +7bp).
    const auto hifi = run_free_edits(g, cands, true, &outcomes, 15.0);
    REQUIRE(hifi.size() == 1);
    REQUIRE(hifi[0].candidate.kind == 'M');
    REQUIRE(hifi[0].candidate.alts.size() == 6);
    const auto& alts = hifi[0].candidate.alts;
    REQUIRE(std::find(alts.begin(), alts.end(), "CAAAAAAA") != alts.end());
    REQUIRE(std::find(alts.begin(), alts.end(), "CAAA") == alts.end());
}

}  // namespace unittest
}  // namespace vg

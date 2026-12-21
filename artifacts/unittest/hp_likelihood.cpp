/// \file unittest/hp_likelihood.cpp
///
/// Unit tests for the empirical shasta2 homopolymer likelihood model and its integration into
/// `GraphAlignedAlleleLikelihoodCalculator` (panel snarls and off-panel homopolymer indels).

#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include "../allele_likelihood.hpp"
#include "../hp_likelihood.hpp"
#include "../site_read_source.hpp"
#include "../site_values.hpp"
#include "../../src/alignment.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../../src/unittest/catch.hpp"

namespace vg {
namespace unittest {

using namespace std;

namespace {

struct TempFile {
    string path;
    explicit TempFile(const string& content) {
        char buf[] = "/tmp/vg_hp_test_XXXXXX";
        int fd = ::mkstemp(buf);
        REQUIRE(fd >= 0);
        path = buf;
        std::ofstream out(path);
        out << content;
        out.close();
        ::close(fd);
    }
    ~TempFile() {
        if (!path.empty()) {
            std::remove(path.c_str());
        }
    }
};

string make_test_csv() {
    // Minimal model covering base A, n=2..6, m=0..6, wildcard (*,*) on both strands
    // plus one specific flank (C,G) on strand 0 at n=5 to test fallback and strand asymmetry.
    string s = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    for (int strand = 0; strand < 2; ++strand) {
        for (int n = 2; n <= 6; ++n) {
            for (int m = 0; m <= 6; ++m) {
                double db = -20.0;
                if (m == n) {
                    db = -1.0;
                } else if (m == n - 1) {
                    db = (strand == 0) ? -6.0 : -12.0;
                } else if (m == n + 1) {
                    db = (strand == 0) ? -14.0 : -8.0;
                }
                s += "A," + std::to_string(strand) + ",*,*," + std::to_string(n) + ","
                     + std::to_string(m) + ",100,0.1," + std::to_string(db) + "\n";
            }
        }
    }
    // Specific flank C,G on strand 0, n=5: m=4 is much more likely (-2.0 dB vs -6.0 dB).
    for (int m = 0; m <= 6; ++m) {
        double db = (m == 5) ? -0.5 : (m == 4 ? -2.0 : -30.0);
        s += "A,0,C,G,5," + std::to_string(m) + ",100,0.1," + std::to_string(db) + "\n";
    }
    return s;
}

Alignment make_mapped_read(const string& name, const string& seq,
                           const vector<pair<nid_t, size_t>>& steps,
                           size_t first_offset = 0) {
    Alignment aln;
    aln.set_name(name);
    aln.set_sequence(seq);
    aln.set_mapping_quality(60);
    Path* p = aln.mutable_path();
    for (size_t i = 0; i < steps.size(); ++i) {
        Mapping* m = p->add_mapping();
        m->set_rank(i + 1);
        m->mutable_position()->set_node_id(steps[i].first);
        m->mutable_position()->set_offset(i == 0 ? first_offset : 0);
        Edit* e = m->add_edit();
        e->set_from_length(steps[i].second);
        e->set_to_length(steps[i].second);
    }
    return aln;
}

}  // namespace

TEST_CASE("HomopolymerModel loads CSV, falls back to wildcard flanks, and averages strands",
          "[hp_likelihood]") {
    string err;
    REQUIRE(!HomopolymerModel::load("/nonexistent/hp_model.csv", err));
    REQUIRE(!err.empty());

    TempFile csv(make_test_csv());
    auto model = HomopolymerModel::load(csv.path, err);
    REQUIRE(model != nullptr);
    REQUIRE(err.empty());
    REQUIRE(model->max_n() == 6);
    REQUIRE(model->max_m() == 6);
    REQUIRE(model->covers(HP_BASE_A, 5));
    REQUIRE(model->covers(HP_BASE_A, 20));  // clamped to max_n
    REQUIRE(!model->covers(HP_BASE_A, 1));
    REQUIRE(!model->covers(HP_BASE_C, 5));

    const double db_to_nats = std::log(10.0) / 10.0;
    // Specific flank C,G present on strand 0, n=5, m=4 -> -2.0 dB
    REQUIRE(model->ln_prob(HP_BASE_A, HP_BASE_C, HP_BASE_G, 5, 4, HP_STRAND_FWD)
            == Approx(-2.0 * db_to_nats));
    // Missing flank T,T falls back to (*,*) -> -6.0 dB
    REQUIRE(model->ln_prob(HP_BASE_A, HP_BASE_T, HP_BASE_T, 5, 4, HP_STRAND_FWD)
            == Approx(-6.0 * db_to_nats));
    // Unknown strand averages strand 0 (-2.0 dB) and strand 1 (*,* fallback -12.0 dB)
    const double p0 = std::exp(-2.0 * db_to_nats);
    const double p1 = std::exp(-12.0 * db_to_nats);
    REQUIRE(model->ln_prob(HP_BASE_A, HP_BASE_C, HP_BASE_G, 5, 4, HP_STRAND_UNKNOWN)
            == Approx(std::log(0.5 * (p0 + p1))));
}

TEST_CASE("detect_pure_homopolymer_site extends into flanks and measures reads",
          "[hp_likelihood]") {
    string err;
    TempFile csv(make_test_csv());
    auto model = HomopolymerModel::load(csv.path, err);
    REQUIRE(model != nullptr);

    // Run of A spanning bound nodes: before="TTCAA", interiors={"AA","AAA"}, after="AAG"
    // => lengths 6 and 7, left=C, right=G.
    auto site = detect_pure_homopolymer_site({"AA", "AAA"}, "TTCAA", "AAG", *model);
    REQUIRE(site.active());
    REQUIRE(site.base == HP_BASE_A);
    REQUIRE(site.left == HP_BASE_C);
    REQUIRE(site.right == HP_BASE_G);
    REQUIRE(site.prefix_b == 2);
    REQUIRE(site.suffix_b == 2);
    REQUIRE(site.allele_lengths == vector<int>({6, 7}));

    // Read matching interior "AAAA" => full run length 8.
    auto obs = measure_pure_homopolymer_read(site, "AAAA");
    REQUIRE(obs.has_value());
    REQUIRE(*obs == 8);
    // Read with non-A substitution rejected.
    REQUIRE(!measure_pure_homopolymer_read(site, "AAGA").has_value());
    // Non-HP site rejected.
    REQUIRE(!detect_pure_homopolymer_site({"AC", "AG"}, "TT", "GG", *model).active());
    // Run dropping to length 1 rejected (model starts at 2).
    REQUIRE(!detect_pure_homopolymer_site({"", "A"}, "TT", "GG", *model).active());
}

TEST_CASE("Calculator scores a pure homopolymer panel snarl with the HP model",
          "[hp_likelihood]") {
    string err;
    TempFile csv(make_test_csv());
    auto model = HomopolymerModel::load(csv.path, err);
    REQUIRE(model != nullptr);

    // Graph: 1 ("TTC") -> 2 ("AAAAA", n=5) / 3 ("AAAAAA", n=6) -> 4 ("GTG")
    bdsg::HashGraph graph;
    handle_t h1 = graph.create_handle("TTC", 1);
    handle_t h2 = graph.create_handle("AAAAA", 2);
    handle_t h3 = graph.create_handle("AAAAAA", 3);
    handle_t h4 = graph.create_handle("GTG", 4);
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h4);
    graph.create_edge(h3, h4);

    // One read spanning node 1 -> 2 -> 4 with 4 A's (m=4)
    Alignment r1 = make_mapped_read("r1", "TTCAAAAGTG", {{1, 3}, {2, 5}, {4, 3}});
    r1.mutable_path()->mutable_mapping(1)->clear_edit();
    Edit* e1 = r1.mutable_path()->mutable_mapping(1)->add_edit();
    e1->set_from_length(4);
    e1->set_to_length(4);
    Edit* e2 = r1.mutable_path()->mutable_mapping(1)->add_edit();
    e2->set_from_length(1);
    e2->set_to_length(0);
    InMemorySiteReadSource source;
    source.add(r1);

    MatrixAlignmentScorer plain_scorer(default_score_matrix, 1, 1);
    QualAdjAlignmentScorer qual_scorer(default_score_matrix, 1, 1);
    AlleleLikelihoodParams params;
    params.hp_model = model;
    params.min_mismap_prob = 1e-6;
    params.max_mismap_prob = 0.99;
    GraphAlignedAlleleLikelihoodCalculator calc(graph, source, qual_scorer, plain_scorer, params);

    CandidateAlleles alleles;
    alleles.walks = {{h1, h2, h4}, {h1, h3, h4}};
    MaterializedSite site{h1, 3, h4, 0, alleles};

    AlleleReadLikelihoods mat = calc.compute(site, {}, 2);
    REQUIRE(mat.num_reads() == 1);
    REQUIRE(mat.num_alleles() == 2);
    // m=4 on strand 0, flanks C,G: n=5 has -2.0 dB, n=6 (*,* fallback) has -20.0 dB.
    const double db_to_nats = std::log(10.0) / 10.0;
    const double expected_ratio = std::exp((-20.0 - (-2.0)) * db_to_nats);
    REQUIRE(mat.rel(0, 0) == Approx(1.0));
    REQUIRE(mat.rel(0, 1) == Approx(expected_ratio).margin(1e-6));
}


TEST_CASE("detect_graph_homopolymer_site walks linear chains and rejects branching continuations",
          "[hp_likelihood]") {
    // Model covering A, n=2..16, m=0..16 so 12/13 bp runs are scored cleanly.
    string csv_s = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    for (int strand = 0; strand < 2; ++strand) {
        for (int n = 2; n <= 16; ++n) {
            for (int m = 0; m <= 16; ++m) {
                double db = -25.0;
                if (m == n) {
                    db = -1.0;
                } else if (m == n - 1) {
                    db = -4.0;
                } else if (m == n + 1) {
                    db = -10.0;
                }
                csv_s += "A," + std::to_string(strand) + ",*,*," + std::to_string(n) + ","
                         + std::to_string(m) + ",100,0.1," + std::to_string(db) + "\n";
            }
        }
    }
    TempFile csv(csv_s);
    string err;
    auto model = HomopolymerModel::load(csv.path, err);
    REQUIRE(model != nullptr);

    // Shape matching chr20:794829:
    //   1 ("TTC") -> [2 ("A") / empty] -> 3 ("A") -> 4 ("AAAAAAAAAAAGTG")
    // Alleles: 1->3->4 (n=12), 1->2->3->4 (n=13).
    bdsg::HashGraph graph;
    handle_t h1 = graph.create_handle("TTC", 1);
    handle_t h2 = graph.create_handle("A", 2);
    handle_t h3 = graph.create_handle("A", 3);
    handle_t h4 = graph.create_handle("AAAAAAAAAAAGTG", 4);
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h3);
    graph.create_edge(h3, h4);

    auto gsite = detect_graph_homopolymer_site(graph, h1, h3, {"", "A"}, *model);
    REQUIRE(gsite.active());
    REQUIRE(gsite.extended());
    REQUIRE(gsite.hp.left == HP_BASE_C);
    REQUIRE(gsite.hp.right == HP_BASE_G);
    REQUIRE(gsite.hp.allele_lengths == vector<int>({12, 13}));
    REQUIRE(gsite.right_chain.size() == 2);
    REQUIRE(gsite.right_anchor_off == 11);

    // Read takes node 2 ("A") and has a 1-bp deletion inside node 4 => observed m=12 (not 13!).
    Alignment r1 = make_mapped_read("r_del", "TTCAAAAAAAAAAAAGTG", {{1, 3}, {2, 1}, {3, 1}, {4, 14}});
    r1.mutable_path()->mutable_mapping(3)->clear_edit();
    Edit* e1 = r1.mutable_path()->mutable_mapping(3)->add_edit();
    e1->set_from_length(1);
    e1->set_to_length(0);
    Edit* e2 = r1.mutable_path()->mutable_mapping(3)->add_edit();
    e2->set_from_length(13);
    e2->set_to_length(13);
    InMemorySiteReadSource source;
    source.add(r1);

    MatrixAlignmentScorer plain_scorer(default_score_matrix, 1, 1);
    QualAdjAlignmentScorer qual_scorer(default_score_matrix, 1, 1);
    AlleleLikelihoodParams params;
    params.hp_model = model;
    params.min_mismap_prob = 1e-6;
    params.max_mismap_prob = 0.99;
    GraphAlignedAlleleLikelihoodCalculator calc(graph, source, qual_scorer, plain_scorer, params);

    CandidateAlleles alleles;
    alleles.walks = {{h1, h3}, {h1, h2, h3}};
    MaterializedSite site{h1, 3, h3, 0, alleles};
    AlleleReadLikelihoods mat = calc.compute(site, {}, 2);
    REQUIRE(mat.num_reads() == 1);
    REQUIRE(mat.num_alleles() == 2);
    // m=12 favors n=12 (-1.0 dB) over n=13 (-4.0 dB), opposite of the graph walk!
    const double db_to_nats = std::log(10.0) / 10.0;
    REQUIRE(mat.rel(0, 0) == Approx(1.0));
    REQUIRE(mat.rel(0, 1) == Approx(std::exp((-4.0 - (-1.0)) * db_to_nats)).margin(1e-6));

    // Branching continuation before anchor returns inactive (never mis-scores partial run).
    bdsg::HashGraph bgraph;
    handle_t b1 = bgraph.create_handle("TTC", 1);
    handle_t b2 = bgraph.create_handle("A", 2);
    handle_t b3 = bgraph.create_handle("A", 3);
    handle_t b4 = bgraph.create_handle("AAA", 4);
    handle_t b5 = bgraph.create_handle("G", 5);
    handle_t b6 = bgraph.create_handle("T", 6);
    bgraph.create_edge(b1, b2);
    bgraph.create_edge(b1, b3);
    bgraph.create_edge(b2, b3);
    bgraph.create_edge(b3, b4);
    bgraph.create_edge(b4, b5);
    bgraph.create_edge(b4, b6);
    auto bsite = detect_graph_homopolymer_site(bgraph, b1, b3, {"", "A"}, *model);
    REQUIRE(bsite.active());
    REQUIRE(bsite.hp.left == HP_BASE_C);
    REQUIRE(bsite.hp.right == HP_FLANK_UNKNOWN);
    REQUIRE(bsite.hp.allele_lengths == vector<int>({4, 5}));
    REQUIRE(bsite.right_anchor_boundary);
    REQUIRE(bsite.right_anchor_off == 3);
}

TEST_CASE("Reverse-strand reads keep HP anchor chains and align_panel_indels scores by sequence",
          "[hp_likelihood]") {
    // 1. Reverse-strand extended linear-chain homopolymer (4-node right chain).
    string csv_s = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    for (int strand = 0; strand < 2; ++strand) {
        for (int n = 2; n <= 16; ++n) {
            for (int m = 0; m <= 16; ++m) {
                double db = -25.0;
                if (m == n) {
                    db = -1.0;
                } else if (m == n - 1) {
                    db = -4.0;
                } else if (m == n + 1) {
                    db = -10.0;
                }
                csv_s += "T," + std::to_string(strand) + ",*,*," + std::to_string(n) + ","
                         + std::to_string(m) + ",100,0.1," + std::to_string(db) + "\n";
            }
        }
    }
    TempFile csv(csv_s);
    string err;
    auto model = HomopolymerModel::load(csv.path, err);
    REQUIRE(model != nullptr);

    // 1 ("GGAC") -> [2 ("T") / empty] -> 3 ("T") -> 4 ("TT") -> 5 ("TT") -> 6 ("TTTTTTGTAC")
    // Allele 0 (1->3->...): 1 + 2 + 2 + 6 = 11 T's
    // Allele 1 (1->2->3->...): 1 + 1 + 2 + 2 + 6 = 12 T's
    bdsg::HashGraph graph;
    handle_t h1 = graph.create_handle("GGAC", 1);
    handle_t h2 = graph.create_handle("T", 2);
    handle_t h3 = graph.create_handle("T", 3);
    handle_t h4 = graph.create_handle("TT", 4);
    handle_t h5 = graph.create_handle("TT", 5);
    handle_t h6 = graph.create_handle("TTTTTTGTAC", 6);
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h3);
    graph.create_edge(h3, h4);
    graph.create_edge(h4, h5);
    graph.create_edge(h5, h6);

    // Reverse-strand read walking 6<5<4<3<2<1 with 1 A deleted inside node 6 (=11 T's forward!).
    // Node 6 revcomp is "GTACAAAAAA" (len 10); delete 1 'A' inside node 6 -> "GTACAAAAA".
    Alignment rev;
    rev.set_name("rev_del");
    rev.set_sequence("GTACAAAAA" "AA" "AA" "A" "A" "GTCC");
    rev.set_mapping_quality(60);
    auto add_rev = [&](nid_t id, size_t fl, size_t tl, bool del1 = false) {
        Mapping* m = rev.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(id);
        m->mutable_position()->set_is_reverse(true);
        if (del1) {
            Edit* e1 = m->add_edit();
            e1->set_from_length(5);
            e1->set_to_length(5);
            Edit* e2 = m->add_edit();
            e2->set_from_length(1);
            e2->set_to_length(0);
            Edit* e3 = m->add_edit();
            e3->set_from_length(4);
            e3->set_to_length(4);
        } else {
            Edit* e = m->add_edit();
            e->set_from_length((int32_t)fl);
            e->set_to_length((int32_t)tl);
        }
    };
    add_rev(6, 10, 9, true);
    add_rev(5, 2, 2);
    add_rev(4, 2, 2);
    add_rev(3, 1, 1);
    add_rev(2, 1, 1);
    add_rev(1, 4, 4);

    InMemorySiteReadSource source;
    source.add(rev);
    MatrixAlignmentScorer plain_scorer(default_score_matrix, 1, 1);
    QualAdjAlignmentScorer qual_scorer(default_score_matrix, 1, 1);
    AlleleLikelihoodParams params;
    params.hp_model = model;
    params.min_mismap_prob = 1e-6;
    params.max_mismap_prob = 0.99;
    GraphAlignedAlleleLikelihoodCalculator calc(graph, source, qual_scorer, plain_scorer, params);

    CandidateAlleles alleles;
    alleles.walks = {{h1, h3}, {h1, h2, h3}};
    MaterializedSite site{h1, 4, h3, 0, alleles};
    AlleleReadLikelihoods mat = calc.compute(site, {}, 2);
    REQUIRE(mat.num_reads() == 1);
    REQUIRE(mat.num_alleles() == 2);
    // Reverse-strand read must keep right_chain (4, 5, 6), measure m=11, and favor n=11 over n=12!
    const double db_to_nats = std::log(10.0) / 10.0;
    REQUIRE(mat.rel(0, 0) == Approx(1.0));
    REQUIRE(mat.rel(0, 1) == Approx(std::exp((-4.0 - (-1.0)) * db_to_nats)).margin(1e-6));

    // 2. align_panel_indels = true on a panel (CA)*n indel snarl (like chr20:207590).
    bdsg::HashGraph sgraph;
    handle_t s1 = sgraph.create_handle("A", 1);
    handle_t s2 = sgraph.create_handle("CA", 2);
    handle_t s3 = sgraph.create_handle("CACACACA", 3);
    handle_t s4 = sgraph.create_handle("GT", 4);
    sgraph.create_edge(s1, s2);
    sgraph.create_edge(s1, s3);
    sgraph.create_edge(s2, s3);
    sgraph.create_edge(s3, s4);

    // Read walks branch 1 (s1->s2->s3->s4) WITH a -CA deletion inside s3, so its base sequence
    // spells branch 0 (s1->s3->s4)!
    Alignment r_seq = make_mapped_read("r_ca", "ACACACACAGT", {{1, 1}, {2, 2}, {3, 8}, {4, 2}});
    r_seq.mutable_path()->mutable_mapping(2)->clear_edit();
    {
        Edit* e1 = r_seq.mutable_path()->mutable_mapping(2)->add_edit();
        e1->set_from_length(2);
        e1->set_to_length(0);
        Edit* e2 = r_seq.mutable_path()->mutable_mapping(2)->add_edit();
        e2->set_from_length(6);
        e2->set_to_length(6);
    }
    InMemorySiteReadSource ssrc;
    ssrc.add(r_seq);
    AlleleLikelihoodParams sparams;
    sparams.align_panel_indels = true;
    sparams.min_mismap_prob = 1e-6;
    sparams.max_mismap_prob = 0.99;
    GraphAlignedAlleleLikelihoodCalculator scalc(sgraph, ssrc, qual_scorer, plain_scorer, sparams);
    CandidateAlleles salleles;
    salleles.walks = {{s1, s3, s4}, {s1, s2, s3, s4}};
    MaterializedSite ssite{s1, 1, s4, 0, salleles};
    AlleleReadLikelihoods smat = scalc.compute(ssite, {}, 2);
    REQUIRE(smat.num_reads() == 1);
    REQUIRE(smat.rel(0, 0) == Approx(1.0));
    REQUIRE(smat.rel(0, 1) < 0.1);
}

TEST_CASE("Single-node boundary HP keeps right_chain so CIGAR indels inside end are scored",
          "[hp_likelihood]") {
    string csv_s = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    for (int strand = 0; strand < 2; ++strand) {
        for (int n = 2; n <= 16; ++n) {
            for (int m = 0; m <= 16; ++m) {
                double db = -25.0;
                if (m == n) {
                    db = -1.0;
                } else if (m == n - 1) {
                    db = -4.0;
                } else if (m == n + 1) {
                    db = -10.0;
                }
                csv_s += "A," + std::to_string(strand) + ",*,*," + std::to_string(n) + ","
                         + std::to_string(m) + ",100,0.1," + std::to_string(db) + "\n";
            }
        }
    }
    TempFile csv(csv_s);
    string err;
    auto model = HomopolymerModel::load(csv.path, err);
    REQUIRE(model != nullptr);

    // 1 ("G") -> [2 ("AA") / 3 ("A")] -> 4 ("AAAAAAAAAAAG")
    // Allele 0 (1->3->4): 1 + 11 = 12 A bases
    // Allele 1 (1->2->4): 2 + 11 = 13 A bases
    bdsg::HashGraph graph;
    handle_t h1 = graph.create_handle("G", 1);
    handle_t h2 = graph.create_handle("AA", 2);
    handle_t h3 = graph.create_handle("A", 3);
    handle_t h4 = graph.create_handle("AAAAAAAAAAAG", 4);
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h4);
    graph.create_edge(h3, h4);

    auto gsite = detect_graph_homopolymer_site(graph, h1, h4, {"A", "AA"}, *model);
    REQUIRE(gsite.active());
    REQUIRE(gsite.extended());
    REQUIRE(gsite.right_chain.size() == 1);
    REQUIRE(gsite.hp.suffix_b == 11);
    REQUIRE(gsite.hp.allele_lengths == vector<int>({12, 13}));

    // Read walks longer branch (1->2->4) WITH a -A CIGAR deletion inside node 4 => true m=12!
    Alignment r1 = make_mapped_read("r_end_del", "GAAAAAAAAAAAAG", {{1, 1}, {2, 2}, {4, 12}});
    r1.mutable_path()->mutable_mapping(2)->clear_edit();
    {
        Edit* e1 = r1.mutable_path()->mutable_mapping(2)->add_edit();
        e1->set_from_length(1);
        e1->set_to_length(0);
        Edit* e2 = r1.mutable_path()->mutable_mapping(2)->add_edit();
        e2->set_from_length(11);
        e2->set_to_length(11);
    }
    InMemorySiteReadSource source;
    source.add(r1);
    MatrixAlignmentScorer plain_scorer(default_score_matrix, 1, 1);
    QualAdjAlignmentScorer qual_scorer(default_score_matrix, 1, 1);
    AlleleLikelihoodParams params;
    params.hp_model = model;
    params.min_mismap_prob = 1e-6;
    params.max_mismap_prob = 0.99;
    GraphAlignedAlleleLikelihoodCalculator calc(graph, source, qual_scorer, plain_scorer, params);

    CandidateAlleles alleles;
    alleles.walks = {{h1, h3, h4}, {h1, h2, h4}};
    MaterializedSite site{h1, 1, h4, 0, alleles};
    AlleleReadLikelihoods mat = calc.compute(site, {}, 2);
    REQUIRE(mat.num_reads() == 1);
    const double db_to_nats = std::log(10.0) / 10.0;
    REQUIRE(mat.rel(0, 0) == Approx(1.0));
    REQUIRE(mat.rel(0, 1) == Approx(std::exp((-4.0 - (-1.0)) * db_to_nats)).margin(1e-6));
}


TEST_CASE("linear_flank_before and linear_flank_after walk unique linear chains and stop at branches",
          "[hp_likelihood]") {
    bdsg::HashGraph graph;
    handle_t h1 = graph.create_handle("ACGT", 1);
    handle_t h2 = graph.create_handle("GGTT", 2);
    handle_t h3 = graph.create_handle("CCAA", 3);
    handle_t h4 = graph.create_handle("TT", 4);
    handle_t h5 = graph.create_handle("AA", 5);
    handle_t h6 = graph.create_handle("GG", 6);
    handle_t h7 = graph.create_handle("CCCC", 7);
    handle_t h8 = graph.create_handle("GGGG", 8);
    handle_t h9 = graph.create_handle("TATA", 9);
    // h1 -> h2 -> h3 (branch into h4/h5 -> h6) -> h7 -> (branch into h8/h9)
    graph.create_edge(h1, h2);
    graph.create_edge(h2, h3);
    graph.create_edge(h3, h4);
    graph.create_edge(h3, h5);
    graph.create_edge(h4, h6);
    graph.create_edge(h5, h6);
    graph.create_edge(h6, h7);
    graph.create_edge(h7, h8);
    graph.create_edge(h7, h9);

    // Stops at h1 (degree 0)
    REQUIRE(linear_flank_before(graph, h3, 64) == "ACGTGGTTCCAA");
    // Stops once min_bases satisfied (h2+h3 = 8 >= 6)
    REQUIRE(linear_flank_before(graph, h3, 6) == "GGTTCCAA");
    // Stops at branch h7 (out-degree 2)
    REQUIRE(linear_flank_after(graph, h6, 64) == "GGCCCC");
    // Includes merge node h6 and stops there (h6 has in-degree 2)
    REQUIRE(linear_flank_before(graph, h7, 64) == "GGCCCC");
    // Cycle guard: h10 -> h11 -> h10
    handle_t h10 = graph.create_handle("AC", 10);
    handle_t h11 = graph.create_handle("GT", 11);
    graph.create_edge(h10, h11);
    graph.create_edge(h11, h10);
    REQUIRE(linear_flank_before(graph, h10, 64) == "GTAC");
    REQUIRE(linear_flank_after(graph, h10, 64) == "ACGT");
}

TEST_CASE("hp_alignment_nats_delta matches PureHomopolymerSite and preserves SNV/STR behavior",
          "[hp_likelihood]") {
    string csv_s = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    for (int strand = 0; strand <= 1; ++strand) {
        for (int n = 10; n <= 13; ++n) {
            for (int m = 9; m <= 14; ++m) {
                const double db = (n == m) ? -1.0 : -3.0 * std::abs(n - m);
                const double prob = std::pow(10.0, db / 10.0);
                csv_s += "T," + std::to_string(strand) + ",G,A," + std::to_string(n) + ","
                         + std::to_string(m) + ",100," + std::to_string(prob) + ","
                         + std::to_string(db) + "\n";
            }
        }
    }
    TempFile csv(csv_s);
    string err;
    auto model = HomopolymerModel::load(csv.path, err);
    REQUIRE(model != nullptr);

    MatrixAlignmentScorer plain_scorer(default_score_matrix, 1, 1);
    StringAlignerParams aligner;
    aligner.mismatch = 2 * ((int32_t)plain_scorer.match + (int32_t)plain_scorer.mismatch);
    aligner.gap_open = 2 * std::max(0, (int32_t)plain_scorer.gap_open
                                           - (int32_t)plain_scorer.gap_extension);
    aligner.gap_extend = 2 * (int32_t)plain_scorer.gap_extension + (int32_t)plain_scorer.match;
    aligner.long_gaps = false;
    aligner.wavefront = true;
    const double log_base = plain_scorer.get_log_base();
    const double ins_nats = -1.8;

    auto seq_score = [&](const string& allele, const string& read, const string& bf,
                         const string& af, int strand) -> double {
        if (allele == read) {
            return log_base * (double)plain_scorer.match * (double)read.size()
                   + hp_alignment_nats_delta(allele, read, {}, bf, af, strand, *model, log_base,
                                             plain_scorer.match, aligner, ins_nats);
        }
        auto aln = align_global(allele, read, aligner);
        REQUIRE(aln.has_value());
        left_align_gaps(allele, read, aln->runs);
        const size_t gaps = (size_t)std::ranges::count(aln->runs, AlignmentOp::Insertion,
                                                       &AlignmentRun::op);
        const double interior = 0.5 * ((double)plain_scorer.match
                                           * (double)(allele.size() + read.size())
                                       - (double)aln->cost);
        return log_base * interior + ins_nats * (double)gaps
               + hp_alignment_nats_delta(allele, read, aln->runs, bf, af, strand, *model, log_base,
                                         plain_scorer.match, aligner, ins_nats);
    };

    // 1. Compound allele: SNV + embedded 12-T HP (zero length bias on HP, exact mismatch on SNV).
    const string a_11_C = "CG" + string(11, 'T') + "AC";
    const string a_12_C = "CG" + string(12, 'T') + "AC";
    const string a_12_G = "CG" + string(12, 'T') + "AG";
    const string r_12_C = a_12_C;
    const string r_13_C = "CG" + string(13, 'T') + "AC";
    const double db_to_nats = std::log(10.0) / 10.0;

    // Exact match vs 1-bp HP deletion (allele=12, read=12 vs allele=11, read=12).
    REQUIRE(seq_score(a_12_C, r_12_C, "", "", HP_STRAND_FWD)
                - seq_score(a_11_C, r_12_C, "", "", HP_STRAND_FWD)
            == Approx((-1.0 - (-3.0)) * db_to_nats).margin(1e-6));
    // Read with 1-bp HP insertion (allele=12 vs 11, read=13).
    REQUIRE(seq_score(a_12_C, r_13_C, "", "", HP_STRAND_FWD)
                - seq_score(a_11_C, r_13_C, "", "", HP_STRAND_FWD)
            == Approx((-3.0 - (-6.0)) * db_to_nats).margin(1e-6));
    // Two SNVs with identical HP: with gap_open=4, gap_extend=1, 1X is cheaper than 1I+1D,
    // so the score difference equals the exact mismatch penalty.
    MatrixAlignmentScorer mm_scorer(default_score_matrix, 4, 1);
    StringAlignerParams mm_aligner = aligner;
    mm_aligner.mismatch = 2 * ((int32_t)mm_scorer.match + (int32_t)mm_scorer.mismatch);
    mm_aligner.gap_open = 2 * std::max(0, (int32_t)mm_scorer.gap_open
                                              - (int32_t)mm_scorer.gap_extension);
    mm_aligner.gap_extend = 2 * (int32_t)mm_scorer.gap_extension + (int32_t)mm_scorer.match;
    const double mm_log_base = mm_scorer.get_log_base();
    auto mm_seq_score = [&](const string& allele, const string& read) -> double {
        if (allele == read) {
            return mm_log_base * (double)mm_scorer.match * (double)read.size()
                   + hp_alignment_nats_delta(allele, read, {}, "", "", HP_STRAND_FWD, *model,
                                             mm_log_base, mm_scorer.match, mm_aligner, 0.0);
        }
        auto aln = align_global(allele, read, mm_aligner);
        REQUIRE(aln.has_value());
        left_align_gaps(allele, read, aln->runs);
        const double interior = 0.5 * ((double)mm_scorer.match
                                           * (double)(allele.size() + read.size())
                                       - (double)aln->cost);
        return mm_log_base * interior
               + hp_alignment_nats_delta(allele, read, aln->runs, "", "", HP_STRAND_FWD, *model,
                                         mm_log_base, mm_scorer.match, mm_aligner, 0.0);
    };
    const double expected_mm = mm_log_base * (double)(mm_scorer.match + mm_scorer.mismatch);
    REQUIRE(mm_seq_score(a_12_C, r_12_C) - mm_seq_score(a_12_G, r_12_C)
            == Approx(expected_mm).margin(1e-6));

    // 2. Boundary-touching HP using before_flank/after_flank.
    const string bf = "CGTTTT";  // 4 T's before allele
    const string af = "TTAC";    // 2 T's after allele
    const string a_mid_6 = string(6, 'T');  // total 12 T's
    const string a_mid_5 = string(5, 'T');  // total 11 T's
    REQUIRE(seq_score(a_mid_6, a_mid_6, bf, af, HP_STRAND_FWD)
                - seq_score(a_mid_5, a_mid_6, bf, af, HP_STRAND_FWD)
            == Approx((-1.0 - (-3.0)) * db_to_nats).margin(1e-6));

    // 3. Multi-motif STR deletion spanning past HP boundary is NOT adjusted
    //    (with affine gap_open=4 so the 4-bp "TTAC" deletion stays a single gap).
    const string str_a = "G" + string(10, 'T') + "ACACAC";
    const string str_r = "G" + string(8, 'T') + "ACAC";  // deletes "TTAC" across boundary
    auto str_aln = align_global(str_a, str_r, mm_aligner);
    REQUIRE(str_aln.has_value());
    left_align_gaps(str_a, str_r, str_aln->runs);
    REQUIRE(hp_alignment_nats_delta(str_a, str_r, str_aln->runs, "", "", HP_STRAND_FWD, *model,
                                    mm_log_base, mm_scorer.match, mm_aligner, 0.0)
            == Approx(0.0).margin(1e-9));
}


TEST_CASE("homopolymer_observations measures CIGAR indels inside bound nodes and strand",
          "[hp_likelihood]") {
    string csv_s = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    for (int strand = 0; strand <= 1; ++strand) {
        for (int n = 11; n <= 14; ++n) {
            for (int m = 10; m <= 15; ++m) {
                const double db = (n == m) ? -1.0 : -4.0 * std::abs(n - m);
                const double prob = std::pow(10.0, db / 10.0);
                csv_s += "A," + std::to_string(strand) + ",*,*," + std::to_string(n) + ","
                         + std::to_string(m) + ",100," + std::to_string(prob) + ","
                         + std::to_string(db) + "\n";
            }
        }
    }
    TempFile csv(csv_s);
    string err;
    auto model = HomopolymerModel::load(csv.path, err);
    REQUIRE(model != nullptr);

    // 1 ("G") -> [2 ("A") / 3 ("AAA")] -> 4 ("AAAAAAAAAAAG")
    // Allele 0: 12 A's, Allele 1: 14 A's (13 A's is missing from the panel).
    bdsg::HashGraph graph;
    handle_t h1 = graph.create_handle("G", 1);
    handle_t h2 = graph.create_handle("A", 2);
    handle_t h3 = graph.create_handle("AAA", 3);
    handle_t h4 = graph.create_handle("AAAAAAAAAAAG", 4);
    graph.create_edge(h1, h2);
    graph.create_edge(h1, h3);
    graph.create_edge(h2, h4);
    graph.create_edge(h3, h4);

    auto gsite = detect_graph_homopolymer_site(graph, h1, h4, {"A", "AAA"}, *model);
    REQUIRE(gsite.active());
    REQUIRE(gsite.extended());

    // Forward read walking 1->3->4 with -1A CIGAR deletion inside node 4 => obs_m = 13.
    Alignment rf = make_mapped_read("rf_del", "GAAAAAAAAAAAAAG", {{1, 1}, {3, 3}, {4, 12}});
    rf.mutable_path()->mutable_mapping(2)->clear_edit();
    {
        Edit* e1 = rf.mutable_path()->mutable_mapping(2)->add_edit();
        e1->set_from_length(1);
        e1->set_to_length(0);
        Edit* e2 = rf.mutable_path()->mutable_mapping(2)->add_edit();
        e2->set_from_length(11);
        e2->set_to_length(11);
    }
    // Reverse read of the exact same walk (reverse-complemented, -1T CIGAR del inside rev node 4).
    Alignment rr;
    rr.set_name("rr_del");
    rr.set_sequence("CTTTTTTTTTTTTTC");
    rr.set_mapping_quality(60);
    auto add_rev_m = [&](nid_t nid, size_t off, int32_t from_len, int32_t to_len) {
        Mapping* m = rr.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(nid);
        m->mutable_position()->set_is_reverse(true);
        m->mutable_position()->set_offset(off);
        Edit* e = m->add_edit();
        e->set_from_length(from_len);
        e->set_to_length(to_len);
    };
    {
        Mapping* m = rr.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(4);
        m->mutable_position()->set_is_reverse(true);
        m->mutable_position()->set_offset(0);
        Edit* e1 = m->add_edit();
        e1->set_from_length(11);
        e1->set_to_length(11);
        Edit* e2 = m->add_edit();
        e2->set_from_length(1);
        e2->set_to_length(0);
    }
    add_rev_m(3, 0, 3, 3);
    add_rev_m(1, 0, 1, 1);

    InMemorySiteReadSource source;
    source.add(rf);
    source.add(rr);
    MatrixAlignmentScorer plain_scorer(default_score_matrix, 1, 1);
    QualAdjAlignmentScorer qual_scorer(default_score_matrix, 1, 1);
    AlleleLikelihoodParams params;
    params.hp_model = model;
    GraphAlignedAlleleLikelihoodCalculator calc(graph, source, qual_scorer, plain_scorer, params);

    CandidateAlleles alleles;
    alleles.walks = {{h1, h2, h4}, {h1, h3, h4}};
    MaterializedSite site{h1, 1, h4, 0, alleles};
    auto obs = calc.homopolymer_observations(site, gsite);
    REQUIRE(obs.size() == 2);
    REQUIRE(obs[0].name == "rf_del");
    REQUIRE(obs[0].obs_m == 13);
    REQUIRE(obs[0].strand == HP_STRAND_FWD);
    REQUIRE(obs[1].name == "rr_del");
    REQUIRE(obs[1].obs_m == 13);
    REQUIRE(obs[1].strand == HP_STRAND_REV);
}

TEST_CASE("homopolymer_alleles_of_lengths gives the alleles that spell the strands' run lengths",
          "[hp_likelihood]") {
    string err;
    TempFile csv(make_test_csv());
    auto model = HomopolymerModel::load(csv.path, err);
    REQUIRE(model != nullptr);

    // A run of A with two bases in each bound node: the alleles are runs of 6, 7 and 8.
    const vector<string> interiors{"AA", "AAA", "AAAA"};
    auto site = detect_pure_homopolymer_site(interiors, "TTCAA", "AAG", *model);
    REQUIRE(site.active());
    REQUIRE(site.allele_lengths == vector<int>({6, 7, 8}));

    // Each strand takes the allele of its length, in the order of the strands.
    const int het[2] = {8, 6};
    REQUIRE(homopolymer_alleles_of_lengths(site, interiors, het) == vector<int>({2, 0}));
    // Both strands can take one allele.
    const int hom[2] = {7, 7};
    REQUIRE(homopolymer_alleles_of_lengths(site, interiors, hom) == vector<int>({1, 1}));
    // A length no allele has leaves the site to gain an allele instead.
    const int longer[2] = {7, 9};
    REQUIRE(!homopolymer_alleles_of_lengths(site, interiors, longer).has_value());
    const int shorter[2] = {5, 7};
    REQUIRE(!homopolymer_alleles_of_lengths(site, interiors, shorter).has_value());
}

TEST_CASE("detect_graph_homopolymer_site commits at clean branching flanks",
          "[hp_likelihood]") {
    // Model covering A, n=2..10, m=0..10.
    string csv = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    for (int strand = 0; strand < 2; ++strand) {
        for (int n = 2; n <= 10; ++n) {
            for (int m = 0; m <= 10; ++m) {
                double db = (m == n) ? -1.0 : ((m == n - 1 || m == n + 1) ? -8.0 : -20.0);
                csv += "A," + std::to_string(strand) + ",*,*," + std::to_string(n) + ","
                       + std::to_string(m) + ",100,0.1," + std::to_string(db) + "\n";
            }
        }
    }
    TempFile csv_file(csv);
    string err;
    auto model = HomopolymerModel::load(csv_file.path, err);
    REQUIRE(model != nullptr);

    SECTION("Differing SNP branch right after HP run commits with HP_FLANK_UNKNOWN") {
        bdsg::HashGraph g;
        auto h_start = g.create_handle("GAA");
        auto h_alt0 = g.create_handle("A");
        auto h_alt1 = g.create_handle("AA");
        auto h_end = g.create_handle("AA");
        auto h_b1 = g.create_handle("TGG");
        auto h_b2 = g.create_handle("CGG");
        g.create_edge(h_start, h_alt0);
        g.create_edge(h_start, h_alt1);
        g.create_edge(h_alt0, h_end);
        g.create_edge(h_alt1, h_end);
        g.create_edge(h_end, h_b1);
        g.create_edge(h_end, h_b2);

        auto gsite = detect_graph_homopolymer_site(g, h_start, h_end, {"A", "AA"}, *model);
        REQUIRE(gsite.active());
        REQUIRE(gsite.hp.base == HP_BASE_A);
        REQUIRE(gsite.hp.left == HP_BASE_G);
        REQUIRE(gsite.hp.right == HP_FLANK_UNKNOWN);
        REQUIRE(gsite.hp.allele_lengths == vector<int>({5, 6}));
        REQUIRE(gsite.right_anchor_boundary);
        REQUIRE(gsite.right_anchor_off == 2);
        REQUIRE(!gsite.left_anchor_boundary);

        // Read spanning through h_b1 (TGG): G + A*6 + TGG.
        auto aln = make_mapped_read("r_ok", "GAAAAAATGG",
                                    {{g.get_id(h_start), 3},
                                     {g.get_id(h_alt1), 2},
                                     {g.get_id(h_end), 2},
                                     {g.get_id(h_b1), 3}});
        const Mapping* m_start = &aln.path().mapping(0);
        const Mapping* m_end = &aln.path().mapping(2);
        auto obs = measure_graph_homopolymer_read(g, gsite, aln, m_start, m_end, 0, 5, 3, 5);
        REQUIRE(obs.has_value());
        REQUIRE(*obs == 6);

        // Read ending right at the end of h_end (no anchor base observed): rejected.
        auto aln_trunc = make_mapped_read("r_trunc", "GAAAAAA",
                                          {{g.get_id(h_start), 3},
                                           {g.get_id(h_alt1), 2},
                                           {g.get_id(h_end), 2}});
        auto obs_trunc = measure_graph_homopolymer_read(g, gsite, aln_trunc,
                                                        &aln_trunc.path().mapping(0),
                                                        &aln_trunc.path().mapping(2), 0, 5, 3, 5);
        REQUIRE(!obs_trunc.has_value());
    }

    SECTION("Shared non-base branch right after HP run preserves flank base") {
        bdsg::HashGraph g;
        auto h_start = g.create_handle("CAA");
        auto h_alt0 = g.create_handle("A");
        auto h_alt1 = g.create_handle("AA");
        auto h_end = g.create_handle("AA");
        auto h_b1 = g.create_handle("GT");
        auto h_b2 = g.create_handle("GC");
        g.create_edge(h_start, h_alt0);
        g.create_edge(h_start, h_alt1);
        g.create_edge(h_alt0, h_end);
        g.create_edge(h_alt1, h_end);
        g.create_edge(h_end, h_b1);
        g.create_edge(h_end, h_b2);

        auto gsite = detect_graph_homopolymer_site(g, h_start, h_end, {"A", "AA"}, *model);
        REQUIRE(gsite.active());
        REQUIRE(gsite.hp.left == HP_BASE_C);
        REQUIRE(gsite.hp.right == HP_BASE_G);
        REQUIRE(gsite.right_anchor_boundary);
        REQUIRE(gsite.right_anchor_off == 2);
    }

    SECTION("Branch starting with HP base aborts detection") {
        bdsg::HashGraph g;
        auto h_start = g.create_handle("CAA");
        auto h_alt0 = g.create_handle("A");
        auto h_alt1 = g.create_handle("AA");
        auto h_end = g.create_handle("AA");
        auto h_b1 = g.create_handle("ATG");
        auto h_b2 = g.create_handle("CTG");
        g.create_edge(h_start, h_alt0);
        g.create_edge(h_start, h_alt1);
        g.create_edge(h_alt0, h_end);
        g.create_edge(h_alt1, h_end);
        g.create_edge(h_end, h_b1);
        g.create_edge(h_end, h_b2);

        auto gsite = detect_graph_homopolymer_site(g, h_start, h_end, {"A", "AA"}, *model);
        REQUIRE(!gsite.active());
    }

    SECTION("Differing SNP branch immediately before HP run commits at left boundary") {
        bdsg::HashGraph g;
        auto h_p1 = g.create_handle("CGT");
        auto h_p2 = g.create_handle("CGC");
        auto h_start = g.create_handle("AA");
        auto h_alt0 = g.create_handle("A");
        auto h_alt1 = g.create_handle("AA");
        auto h_end = g.create_handle("AAG");
        g.create_edge(h_p1, h_start);
        g.create_edge(h_p2, h_start);
        g.create_edge(h_start, h_alt0);
        g.create_edge(h_start, h_alt1);
        g.create_edge(h_alt0, h_end);
        g.create_edge(h_alt1, h_end);

        auto gsite = detect_graph_homopolymer_site(g, h_start, h_end, {"A", "AA"}, *model);
        REQUIRE(gsite.active());
        REQUIRE(gsite.hp.left == HP_FLANK_UNKNOWN);
        REQUIRE(gsite.hp.right == HP_BASE_G);
        REQUIRE(gsite.left_anchor_boundary);
        REQUIRE(gsite.left_anchor_off == 0);
        REQUIRE(gsite.hp.allele_lengths == vector<int>({5, 6}));

        // Read spanning from h_p1 (CGT) through h_end (AAG): CGT + A*5 + G.
        auto aln = make_mapped_read("r_left", "CGTAAAAAG",
                                    {{g.get_id(h_p1), 3},
                                     {g.get_id(h_start), 2},
                                     {g.get_id(h_alt0), 1},
                                     {g.get_id(h_end), 3}});
        auto obs = measure_graph_homopolymer_read(g, gsite, aln,
                                                  &aln.path().mapping(1),
                                                  &aln.path().mapping(3), 3, 6, 5, 6);
        REQUIRE(obs.has_value());
        REQUIRE(*obs == 5);
    }
}

TEST_CASE("polish_embedded_homopolymers updates ML run length in HP+SNP window",
          "[hp_likelihood]") {
    string csv = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    for (int strand = 0; strand < 2; ++strand) {
        for (int n = 2; n <= 12; ++n) {
            for (int m = 0; m <= 12; ++m) {
                double db = -25.0;
                if (m == n) {
                    db = -0.5;
                } else if (m == n - 1 || m == n + 1) {
                    db = -8.0;
                } else if (m == n - 2 || m == n + 2) {
                    db = -16.0;
                }
                csv += "A," + std::to_string(strand) + ",*,*," + std::to_string(n) + ","
                       + std::to_string(m) + ",100,0.1," + std::to_string(db) + "\n";
            }
        }
    }
    TempFile csv_file(csv);
    string err;
    auto model = HomopolymerModel::load(csv_file.path, err);
    REQUIRE(model != nullptr);

    const string before = "CCGTAC";
    const string after = "GCTAGC";
    // Candidate has a SNP (T->C at start) plus an embedded 10-A run.
    const string candidate = "CGT" + string(10, 'A') + "TAG";
    const string expected = "CGT" + string(9, 'A') + "TAG";

    SECTION("Reads decisively preferring 9 A's polish 10-A run to 9-A run") {
        vector<string> reads(6, "CGT" + string(9, 'A') + "TAG");
        reads.push_back("CGT" + string(10, 'A') + "TAG");
        vector<bool> is_rev = {false, true, false, true, false, true, false};
        const string polished =
            polish_embedded_homopolymers(candidate, before, after, reads, is_rev, *model, 2.5);
        REQUIRE(polished == expected);
    }

    SECTION("Tied/weak reads leave candidate unchanged") {
        vector<string> reads = {"CGT" + string(9, 'A') + "TAG",
                                "CGT" + string(10, 'A') + "TAG"};
        vector<bool> is_rev = {false, true};
        const string polished =
            polish_embedded_homopolymers(candidate, before, after, reads, is_rev, *model, 2.5);
        REQUIRE(polished == candidate);
    }

    SECTION("Flank-crossing HP run is preserved intact") {
        const string run_at_start = string(9, 'A') + "TAG";
        const string polished = polish_embedded_homopolymers(
            run_at_start, "GCTA", after, {"C" + string(8, 'A') + "TAG"}, {false}, *model, 2.5);
        REQUIRE(polished == run_at_start);
    }
}

}  // namespace unittest
}  // namespace vg

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
#include <zlib.h>

#include <bdsg/hash_graph.hpp>

#include "../allele_likelihood.hpp"
#include "../hp_likelihood.hpp"
#include "../hp_models_data.hpp"
#include "../in_memory_read_source.hpp"
#include "../plegma_consensus.hpp"
#include "../site_read_source.hpp"
#include "../site_values.hpp"
#include "../string_aligner.hpp"
#include "../../src/alignment.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../../src/unittest/catch.hpp"

namespace vg {
namespace unittest {

using namespace std;

namespace {

struct TempFile {
    string path;
    explicit TempFile(const string& content, const string& suffix = "") {
        char buf[] = "/tmp/vg_hp_test_XXXXXX";
        int fd = ::mkstemp(buf);
        REQUIRE(fd >= 0);
        ::close(fd);
        if (suffix.empty()) {
            path = buf;
        } else {
            path = string(buf) + suffix;
            std::remove(buf);
        }
        std::ofstream out(path, std::ios::binary);
        out.write(content.data(), (std::streamsize)content.size());
        out.close();
    }
    ~TempFile() {
        if (!path.empty()) {
            std::remove(path.c_str());
        }
    }
};

string gzip_string(const string& input) {
    uLongf bound = compressBound((uLong)input.size());
    z_stream zs{};
    REQUIRE(deflateInit2(&zs, Z_DEFAULT_COMPRESSION, Z_DEFLATED, 15 + 16, 8,
                         Z_DEFAULT_STRATEGY) == Z_OK);
    string out;
    out.resize((size_t)bound + 64);
    zs.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(input.data()));
    zs.avail_in = (uInt)input.size();
    zs.next_out = reinterpret_cast<Bytef*>(&out[0]);
    zs.avail_out = (uInt)out.size();
    const int rc = deflate(&zs, Z_FINISH);
    REQUIRE(rc == Z_STREAM_END);
    out.resize((size_t)zs.total_out);
    deflateEnd(&zs);
    return out;
}

string make_linear_hp_csv(int max_n, int max_m, uint64_t count_per_row = 100) {
    string s = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    for (char base : {'A', 'C', 'G', 'T'}) {
        for (int strand = 0; strand < 2; ++strand) {
            for (int n = 2; n <= max_n; ++n) {
                for (int m = 0; m <= max_m; ++m) {
                    double db = -25.0;
                    if (m == n) {
                        db = -1.0;
                    } else if (m == n - 1) {
                        db = -4.0;
                    } else if (m == n + 1) {
                        db = -10.0;
                    }
                    s += string(1, base) + "," + std::to_string(strand) + ",*,*,"
                         + std::to_string(n) + "," + std::to_string(m) + ","
                         + std::to_string(count_per_row) + ",0.1," + std::to_string(db) + "\n";
                }
            }
        }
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

TEST_CASE("Built-in quantized ONT homopolymer model loads with RC symmetry and HPM2 prior counts",
          "[hp_likelihood]") {
    const BuiltinHpModelData* meta = find_builtin_hp_model("ont");
    REQUIRE(meta != nullptr);
    REQUIRE(find_builtin_hp_model("ont-r10.4.1-sup5.0.0") == meta);
    REQUIRE(meta->compressed_size > 0);
    REQUIRE(meta->compressed_size < 100 * 1024);

    string error;
    auto model = HomopolymerModel::builtin("ont", error);
    REQUIRE(model != nullptr);
    REQUIRE(error.empty());
    REQUIRE(model->max_n() >= 20);
    REQUIRE(model->max_m() >= model->max_n());
    REQUIRE(model->covers(HP_BASE_A, 10));
    // ONT n=2 pooled count exceeds UINT32_MAX (32,362,060,754).
    REQUIRE(model->prior_count(2) > (uint64_t)std::numeric_limits<uint32_t>::max());

    // Strand 0 (A, left=C, right=G) must match strand 1 RC (T, left=C, right=G).
    for (int n : {2, 5, 10, 20}) {
        for (int m : {n - 1, n, n + 1}) {
            const double p0 = model->ln_prob(HP_BASE_A, HP_BASE_C, HP_BASE_G, n, m, HP_STRAND_FWD);
            const double p1 = model->ln_prob(HP_BASE_T, HP_BASE_C, HP_BASE_G, n, m, HP_STRAND_REV);
            REQUIRE(p0 == Approx(p1).margin(1e-12));
        }
    }

    // Round-trip through to_shasta2_csv() preserves pooled P(n) prior counts exactly.
    const string csv = model->to_shasta2_csv();
    REQUIRE(!csv.empty());
    TempFile csv_file(csv, ".csv");
    auto reloaded = HomopolymerModel::load(csv_file.path, error);
    REQUIRE(reloaded != nullptr);
    REQUIRE(error.empty());
    for (int n = 2; n <= model->max_n(); ++n) {
        REQUIRE(reloaded->prior_count(n) == model->prior_count(n));
    }

    // Round-trip through parse_plegma_model() when plegma is available.
    if (have_plegma()) {
        auto pm = parse_plegma_model(csv, error);
        REQUIRE(pm != nullptr);
        REQUIRE(error.empty());
    }

    // Built-in HiFi model (HPM2) loads cleanly, has RC symmetry and pooled P(n) priors.
    const BuiltinHpModelData* hifi_meta = find_builtin_hp_model("hifi");
    REQUIRE(hifi_meta != nullptr);
    REQUIRE(find_builtin_hp_model("pacbio-revio-hifi-chr19cal") == hifi_meta);
    REQUIRE(hifi_meta->compressed_size > 0);
    REQUIRE(hifi_meta->compressed_size < 100 * 1024);
    auto hifi = HomopolymerModel::builtin("hifi", error);
    REQUIRE(hifi != nullptr);
    REQUIRE(error.empty());
    REQUIRE(hifi->max_n() >= 20);
    REQUIRE(hifi->max_m() >= hifi->max_n());
    REQUIRE(hifi->covers(HP_BASE_A, 10));
    REQUIRE(hifi->prior_count(2) > 0);
    for (int n : {2, 5, 10, 20}) {
        for (int m : {n - 1, n, n + 1}) {
            const double p0 = hifi->ln_prob(HP_BASE_A, HP_FLANK_UNKNOWN, HP_FLANK_UNKNOWN, n, m,
                                            HP_STRAND_FWD);
            const double p1 = hifi->ln_prob(HP_BASE_T, HP_FLANK_UNKNOWN, HP_FLANK_UNKNOWN, n, m,
                                            HP_STRAND_REV);
            REQUIRE(p0 == Approx(p1).margin(1e-12));
        }
    }
    const string hifi_csv = hifi->to_shasta2_csv();
    TempFile hifi_csv_file(hifi_csv, ".csv");
    auto hifi_reloaded = HomopolymerModel::load(hifi_csv_file.path, error);
    REQUIRE(hifi_reloaded != nullptr);
    for (int n = 2; n <= hifi->max_n(); ++n) {
        REQUIRE(hifi_reloaded->prior_count(n) == hifi->prior_count(n));
    }
    if (have_plegma()) {
        auto hpm = parse_plegma_model(hifi_csv, error);
        REQUIRE(hpm != nullptr);
        REQUIRE(error.empty());
    }

    // Unknown built-in name fails cleanly.
    REQUIRE(HomopolymerModel::builtin("does_not_exist", error) == nullptr);
    REQUIRE(!error.empty());
}

TEST_CASE("HomopolymerModel::load reads csv.gz and rejects truncated or malformed files",
          "[hp_likelihood]") {
    string error;
    const string csv = make_linear_hp_csv(6, 6, 5000000000ULL);
    const string gz = gzip_string(csv);

    TempFile plain_file(csv, ".csv");
    TempFile gz_file(gz, ".csv.gz");
    auto m_plain = HomopolymerModel::load(plain_file.path, error);
    REQUIRE(m_plain != nullptr);
    auto m_gz = HomopolymerModel::load(gz_file.path, error);
    REQUIRE(m_gz != nullptr);
    REQUIRE(error.empty());
    REQUIRE(m_gz->prior_count(2) == m_plain->prior_count(2));
    // 2 strands * 7 m values * 5,000,000,000 = 70,000,000,000 (> UINT32_MAX).
    REQUIRE(m_gz->prior_count(2) == 280000000000ULL);
    REQUIRE(m_gz->ln_prob(HP_BASE_A, HP_FLANK_UNKNOWN, HP_FLANK_UNKNOWN, 5, 4, HP_STRAND_FWD)
            == Approx(m_plain->ln_prob(HP_BASE_A, HP_FLANK_UNKNOWN, HP_FLANK_UNKNOWN, 5, 4,
                                       HP_STRAND_FWD)).margin(1e-12));

    // Truncated .csv.gz fails cleanly.
    TempFile trunc_gz(gz.substr(0, gz.size() / 2), ".csv.gz");
    REQUIRE(HomopolymerModel::load(trunc_gz.path, error) == nullptr);
    REQUIRE(!error.empty());

    const string hdr = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    // Missing column.
    TempFile missing_col(hdr + "A,0,*,*,2,2,10,0.9\n", ".csv");
    REQUIRE(HomopolymerModel::load(missing_col.path, error) == nullptr);
    // Extra column.
    TempFile extra_col(hdr + "A,0,*,*,2,2,10,0.9,-0.45,extra\n", ".csv");
    REQUIRE(HomopolymerModel::load(extra_col.path, error) == nullptr);
    // Bad count.
    TempFile bad_count(hdr + "A,0,*,*,2,2,abc,0.9,-0.45\n", ".csv");
    REQUIRE(HomopolymerModel::load(bad_count.path, error) == nullptr);
    // Bad probability.
    TempFile bad_prob(hdr + "A,0,*,*,2,2,10,1.5,-0.45\n", ".csv");
    REQUIRE(HomopolymerModel::load(bad_prob.path, error) == nullptr);
    // Bad logProbabilityDb.
    TempFile bad_db(hdr + "A,0,*,*,2,2,10,0.9,nan\n", ".csv");
    REQUIRE(HomopolymerModel::load(bad_db.path, error) == nullptr);
}

TEST_CASE("Homopolymer run helpers detect runs across cases and non-ACGT bases",
          "[hp_likelihood]") {
    REQUIRE(longest_homopolymer_run("") == 0);
    REQUIRE(longest_homopolymer_run("ACGTACGT") == 1);
    REQUIRE(longest_homopolymer_run("Gcaaaaatg") == 5);
    REQUIRE(longest_homopolymer_run("NNNNNN") == 0);
    REQUIRE(has_homopolymer_run("Gcaaaaatg", 5));
    REQUIRE(!has_homopolymer_run("Gcaaaaatg", 6));
    REQUIRE(has_homopolymer_run("", 0));
}

TEST_CASE("hp_alignment_nats_delta keeps ln P(n|n) baseline on non-HP edits including Del+Ins",
          "[hp_likelihood]") {
    string error;
    auto model = HomopolymerModel::builtin("ont", error);
    REQUIRE(model != nullptr);

    // Preset gap_open=1, gap_extend=1 matching --preset ont / --preset hifi.
    StringAlignerParams aligner;
    aligner.mismatch = 4;
    aligner.gap_open = 1;
    aligner.gap_extend = 1;
    const double log_base = 0.5;
    const int32_t match_score = 1;

    const string allele = "G" + string(20, 'A') + "C";
    const string sub_read = "G" + string(10, 'A') + "G" + string(9, 'A') + "C";

    const double exact_delta = hp_alignment_nats_delta(
        allele, allele, {}, "T", "T", HP_STRAND_FWD, *model, log_base, match_score, aligner, 0.0);
    const vector<AlignmentRun> mm_runs = {
        {AlignmentOp::Match, 11},
        {AlignmentOp::Mismatch, 1},
        {AlignmentOp::Match, 10},
    };
    const double mm_delta = hp_alignment_nats_delta(
        allele, sub_read, mm_runs, "T", "T", HP_STRAND_FWD, *model, log_base, match_score, aligner,
        0.0);
    // Del(A) + Ins(G) inside the 20-A run has the same cost (4) as Mismatch under gap_open=1, gap_extend=1.
    const vector<AlignmentRun> del_ins_runs = {
        {AlignmentOp::Match, 11},
        {AlignmentOp::Deletion, 1},
        {AlignmentOp::Insertion, 1},
        {AlignmentOp::Match, 10},
    };
    const double del_ins_delta = hp_alignment_nats_delta(
        allele, sub_read, del_ins_runs, "T", "T", HP_STRAND_FWD, *model, log_base, match_score,
        aligner, 0.0);

    REQUIRE(exact_delta < 0.0);
    REQUIRE(mm_delta == Approx(exact_delta).margin(1e-12));
    REQUIRE(del_ins_delta == Approx(exact_delta).margin(1e-12));

    // Cross-edge deletion also retains the ln P(n|n) baseline.
    const string xdel_read = "G" + string(19, 'A');
    const vector<AlignmentRun> xdel_runs = {
        {AlignmentOp::Match, 20},
        {AlignmentOp::Deletion, 2},
    };
    const double xdel_delta = hp_alignment_nats_delta(
        allele, xdel_read, xdel_runs, "T", "T", HP_STRAND_FWD, *model, log_base, match_score,
        aligner, 0.0);
    REQUIRE(xdel_delta == Approx(exact_delta).margin(1e-12));
}

TEST_CASE("hp_alignment_nats_delta handles empty alleles, n > max_n clamping, and obs_m == 0",
          "[hp_likelihood]") {
    string error;
    TempFile small_csv(make_linear_hp_csv(6, 6), ".csv");
    auto model = HomopolymerModel::load(small_csv.path, error);
    REQUIRE(model != nullptr);

    StringAlignerParams aligner;
    aligner.mismatch = 4;
    aligner.gap_open = 1;
    aligner.gap_extend = 1;
    const double log_base = 0.5;
    const int32_t match_score = 1;

    // Empty allele adjacent to flanking 4-A run scores an insertion of A at boundary 0.
    const double empty_exact = hp_alignment_nats_delta(
        "", "", {}, "GAAAA", "C", HP_STRAND_FWD, *model, log_base, match_score, aligner, 0.0);
    const double empty_ins = hp_alignment_nats_delta(
        "", "A", {{AlignmentOp::Insertion, 1}}, "GAAAA", "C", HP_STRAND_FWD, *model, log_base,
        match_score, aligner, 0.0);
    REQUIRE(empty_exact == Approx(model->ln_prob(HP_BASE_A, HP_BASE_G, HP_BASE_C, 4, 4,
                                                 HP_STRAND_FWD)).margin(1e-12));
    const double expected_ins =
        log_base * (match_score * 1.0 - 0.5 * (match_score * 1.0 - aligner.gap_cost(1)))
        + model->ln_prob(HP_BASE_A, HP_BASE_G, HP_BASE_C, 4, 5, HP_STRAND_FWD);
    REQUIRE(empty_ins == Approx(expected_ins).margin(1e-12));

    // n > max_n is clamped to max_n instead of skipped.
    const string long_hp(10, 'A');
    const double long_exact = hp_alignment_nats_delta(
        long_hp, long_hp, {}, "G", "C", HP_STRAND_FWD, *model, log_base, match_score, aligner, 0.0);
    REQUIRE(long_exact == Approx(model->ln_prob(HP_BASE_A, HP_BASE_G, HP_BASE_C, 6, 6,
                                                HP_STRAND_FWD)).margin(1e-12));

    // Complete deletion of run (obs_m == 0) is scored via ln_prob(..., clamped_n, 0).
    const string four_a = "AAAA";
    const double del_all = hp_alignment_nats_delta(
        four_a, "", {{AlignmentOp::Deletion, 4}}, "G", "C", HP_STRAND_FWD, *model, log_base,
        match_score, aligner, 0.0);
    const double raw_del_all =
        log_base * 0.5 * (match_score * 4.0 - (double)aligner.gap_cost(4));
    const double expected_del_all =
        model->ln_prob(HP_BASE_A, HP_BASE_G, HP_BASE_C, 4, 0, HP_STRAND_FWD) - raw_del_all;
    REQUIRE(del_all == Approx(expected_del_all).margin(1e-12));
}

TEST_CASE("detect_graph_homopolymer_site walks linear chains and handles branching flanks",
          "[hp_likelihood]") {
    string error;
    TempFile csv(make_linear_hp_csv(16, 16), ".csv");
    auto model = HomopolymerModel::load(csv.path, error);
    REQUIRE(model != nullptr);

    // 1 ("TTC") -> [2 ("A") / empty] -> 3 ("A") -> 4 ("AAAAAAAAAAAGTG")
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

    // Read takes node 2 ("A") and has a 1-bp deletion inside node 4 => observed m=12.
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
    const double db_to_nats = std::log(10.0) / 10.0;
    REQUIRE(mat.rel(0, 0) == Approx(1.0));
    REQUIRE(mat.rel(0, 1) == Approx(std::exp((-4.0 - (-1.0)) * db_to_nats)).margin(1e-6));

    // Branching continuation with differing SNP bases commits with HP_FLANK_UNKNOWN.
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

TEST_CASE("detect_graph_homopolymer_site commits at clean branching flanks", "[hp_likelihood]") {
    string error;
    TempFile csv_file(make_linear_hp_csv(10, 10), ".csv");
    auto model = HomopolymerModel::load(csv_file.path, error);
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
        REQUIRE(gsite.hp.left == HP_BASE_G);
        REQUIRE(gsite.hp.right == HP_FLANK_UNKNOWN);
        REQUIRE(gsite.hp.allele_lengths == vector<int>({5, 6}));
        REQUIRE(gsite.right_anchor_boundary);
        REQUIRE(gsite.right_anchor_off == 2);

        auto aln = make_mapped_read("r_ok", "GAAAAAATGG",
                                    {{g.get_id(h_start), 3},
                                     {g.get_id(h_alt1), 2},
                                     {g.get_id(h_end), 2},
                                     {g.get_id(h_b1), 3}});
        auto obs = measure_graph_homopolymer_read(g, gsite, aln,
                                                  &aln.path().mapping(0),
                                                  &aln.path().mapping(2), 0, 5, 3, 5);
        REQUIRE(obs.has_value());
        REQUIRE(*obs == 6);

        // Truncated read lacking anchor base is rejected.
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

TEST_CASE("hp_alignment_nats_delta keeps baseline on start/middle/end substitutions under gap 1,1",
          "[hp_likelihood]") {
    TempFile csv_file(make_linear_hp_csv(20, 22), ".csv");
    string err;
    auto model = HomopolymerModel::load(csv_file.path, err);
    REQUIRE(model != nullptr);

    StringAlignerParams aln;
    aln.mismatch = 4;
    aln.gap_open = 1;
    aln.gap_extend = 1;
    const int32_t match_score = 1;
    const double log_base = 0.5;
    const string left_flank = "GCGTACGT";
    const string right_flank = "CGATGCAT";

    for (size_t n : {size_t(6), size_t(10), size_t(20)}) {
        const string allele = string(n, 'A');
        for (size_t pos : {size_t(0), n / 2, n - 1}) {
            string read = allele;
            read[pos] = 'G';
            auto res = align_global(allele, read, aln);
            REQUIRE(res.has_value());
            auto runs = res->runs;
            left_align_gaps(allele, read, runs);
            const double expected = hp_alignment_nats_delta(
                allele, allele, {}, left_flank, right_flank, 0, *model, log_base,
                match_score, aln, 0.0);
            const double delta = hp_alignment_nats_delta(
                allele, read, runs, left_flank, right_flank, 0, *model, log_base,
                match_score, aln, 0.0);
            INFO("n=" << n << " pos=" << pos);
            REQUIRE(delta == Approx(expected).margin(1e-12));
        }
    }
}

TEST_CASE("HomopolymerModel::load rejects duplicate and incomplete rows", "[hp_likelihood]") {
    auto make_csv = [&](auto keep) {
        string csv = "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
        for (char b : {'A', 'C', 'G', 'T'}) {
            for (int st : {0, 1}) {
                for (int n = 2; n <= 3; ++n) {
                    for (int m = 0; m <= 4; ++m) {
                        if (!keep(b, st, n, m)) {
                            continue;
                        }
                        const double p = (m == n) ? 0.9 : 0.025;
                        const double db = 10.0 * std::log10(p);
                        csv += string(1, b) + "," + to_string(st) + ",*,*," + to_string(n) + ","
                               + to_string(m) + ",10," + to_string(p) + "," + to_string(db) + "\n";
                    }
                }
            }
        }
        return csv;
    };

    SECTION("Complete model loads") {
        TempFile csv_file(make_csv([](char, int, int, int) { return true; }), ".csv");
        string err;
        auto m = HomopolymerModel::load(csv_file.path, err);
        REQUIRE(m != nullptr);
    }

    SECTION("Duplicate (base,strand,left,right,n,m) row includes key") {
        string csv = make_csv([](char, int, int, int) { return true; });
        csv += "A,0,*,*,2,2,10,0.9,-0.45757\n";
        TempFile csv_file(csv, ".csv");
        string err;
        auto m = HomopolymerModel::load(csv_file.path, err);
        REQUIRE(m == nullptr);
        REQUIRE(err.find("duplicate") != string::npos);
        REQUIRE(err.find("(A,0,*,*,2,2)") != string::npos);
    }

    SECTION("Incomplete row missing an m value includes key") {
        TempFile csv_file(
            make_csv([](char b, int st, int n, int m) {
                return !(b == 'A' && st == 0 && n == 2 && m == 3);
            }), ".csv");
        string err;
        auto m = HomopolymerModel::load(csv_file.path, err);
        REQUIRE(m == nullptr);
        REQUIRE(err.find("incomplete") != string::npos);
        REQUIRE(err.find("(A,0,*,*,2)") != string::npos);
        REQUIRE(err.find("m=3") != string::npos);
    }

    SECTION("Missing base is rejected with key") {
        TempFile csv_file(make_csv([](char b, int, int, int) { return b != 'T'; }), ".csv");
        string err;
        auto m = HomopolymerModel::load(csv_file.path, err);
        REQUIRE(m == nullptr);
        REQUIRE(err.find("incomplete") != string::npos);
        REQUIRE(err.find("(T,0,*,*,2)") != string::npos);
    }

    SECTION("Missing strand is rejected with key") {
        TempFile csv_file(make_csv([](char, int st, int, int) { return st != 1; }), ".csv");
        string err;
        auto m = HomopolymerModel::load(csv_file.path, err);
        REQUIRE(m == nullptr);
        REQUIRE(err.find("incomplete") != string::npos);
        REQUIRE(err.find("(A,1,*,*,2)") != string::npos);
    }

    SECTION("Missing run length n is rejected with key") {
        TempFile csv_file(
            make_csv([](char, int, int n, int) { return n != 2; }), ".csv");
        string err;
        auto m = HomopolymerModel::load(csv_file.path, err);
        REQUIRE(m == nullptr);
        REQUIRE(err.find("incomplete") != string::npos);
        REQUIRE(err.find("(A,0,*,*,2)") != string::npos);
    }
}


TEST_CASE("measure_pure_homopolymer_span and score_pure_homopolymer_row match model lookups",
          "[hp_likelihood]") {
    REQUIRE(measure_pure_homopolymer_span(HP_BASE_A, "") == 0);
    REQUIRE(measure_pure_homopolymer_span(HP_BASE_A, "aAaA") == 4);
    REQUIRE_FALSE(measure_pure_homopolymer_span(HP_BASE_A, "AAGAA").has_value());
    REQUIRE_FALSE(measure_pure_homopolymer_span(-1, "AAAA").has_value());

    TempFile csv_file(make_linear_hp_csv(10, 12));
    string err;
    auto model = HomopolymerModel::load(csv_file.path, err);
    REQUIRE(model != nullptr);
    PureHomopolymerSite site =
        detect_pure_homopolymer_site({"AAAA", "AAAAA", "AAAAAA"}, "C", "G", *model);
    REQUIRE(site.active());
    vector<double> row(3, 0.0);
    score_pure_homopolymer_row(*model, site, 5, HP_STRAND_FWD, row);
    for (size_t a = 0; a < row.size(); ++a) {
        const double expected = model->ln_prob(site.base, site.left, site.right,
                                               site.allele_lengths[a], 5, HP_STRAND_FWD);
        REQUIRE(row[a] == Approx(expected));
        REQUIRE(score_pure_homopolymer_allele(*model, site, a, 5, HP_STRAND_FWD)
                == Approx(expected));
    }
}

TEST_CASE("Built-in HiFi homopolymer model P(n) priors decay monotonically", "[hp_likelihood]") {
    string err;
    auto model = HomopolymerModel::builtin("hifi", err);
    REQUIRE(model != nullptr);
    REQUIRE(model->max_n() >= 20);
    for (int n = 2; n < 20; ++n) {
        INFO("n=" << n << " count[n]=" << model->prior_count(n) << " count[n+1]=" << model->prior_count(n + 1));
        REQUIRE(model->prior_count(n) >= model->prior_count(n + 1));
    }
    REQUIRE(model->prior_count(2) > 100 * model->prior_count(8));
}

}  // namespace unittest
}  // namespace vg

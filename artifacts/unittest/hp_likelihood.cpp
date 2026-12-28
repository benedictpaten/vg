#include <cmath>
#include <string>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../hp_likelihood.hpp"
#include "../hp_models_data.hpp"
#include "../plegma_consensus.hpp"

namespace vg {
namespace unittest {

using namespace std;

TEST_CASE("Built-in quantized ONT homopolymer model loads with RC symmetry and round-trips",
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

    // Strand 0 (A, left=C, right=G) must match strand 1 RC (T, left=C, right=G).
    for (int n : {2, 5, 10, 20}) {
        for (int m : {n - 1, n, n + 1}) {
            const double p0 = model->ln_prob(HP_BASE_A, HP_BASE_C, HP_BASE_G, n, m, HP_STRAND_FWD);
            const double p1 = model->ln_prob(HP_BASE_T, HP_BASE_C, HP_BASE_G, n, m, HP_STRAND_REV);
            REQUIRE(p0 == Approx(p1).margin(1e-12));
        }
    }

    // Round-trip through parse_plegma_model() when plegma is available.
    if (have_plegma()) {
        const string csv = model->to_shasta2_csv();
        REQUIRE(!csv.empty());
        auto pm = parse_plegma_model(csv, error);
        REQUIRE(pm != nullptr);
        REQUIRE(error.empty());
    }

    // Unknown built-in name fails cleanly.
    REQUIRE(HomopolymerModel::builtin("does_not_exist", error) == nullptr);
    REQUIRE(!error.empty());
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

TEST_CASE("hp_alignment_nats_delta charges ln P(n|n) baseline on mismatch inside a run (Bug #6)",
          "[hp_likelihood]") {
    string error;
    auto model = HomopolymerModel::builtin("ont", error);
    REQUIRE(model != nullptr);

    const string allele = "G" + string(10, 'A') + "C";
    const string exact = allele;
    // One substitution inside the 10-bp A run.
    const string sub = "G" + string(4, 'A') + "T" + string(5, 'A') + "C";
    const StringAlignerParams aligner;
    const double log_base = 0.5;
    const int32_t match_score = 1;

    const double exact_delta = hp_alignment_nats_delta(
        allele, exact, {}, "T", "T", HP_STRAND_FWD, *model, log_base, match_score, aligner, 0.0);
    const vector<AlignmentRun> sub_runs = {
        {AlignmentOp::Match, 5},
        {AlignmentOp::Mismatch, 1},
        {AlignmentOp::Match, 6},
    };
    const double sub_delta = hp_alignment_nats_delta(
        allele, sub, sub_runs, "T", "T", HP_STRAND_FWD, *model, log_base, match_score, aligner,
        0.0);

    // Exact match and single-base substitution inside the run share the same HP baseline so the
    // substitution only loses its alignment mismatch penalty, never gaining -ln P(n|n).
    REQUIRE(sub_delta == Approx(exact_delta).margin(1e-12));
    REQUIRE(exact_delta < 0.0);
}

}  // namespace unittest
}  // namespace vg

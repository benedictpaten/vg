/// \file pgphase_noisy.cpp
///
/// Unit tests for pgphase_noisy (SDUST, tandem tracts, extension intervals,
/// widening, and widest_gap_middle).

#include <string>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../pgphase_noisy.hpp"

namespace vg {
namespace unittest {

using namespace vg::pgphase_noisy;

TEST_CASE("sdust finds homopolymers and dinucleotide repeats with T=5 W=20",
          "[pgphase_noisy]") {
    const std::string flank = "ACGTTGCACGTAGCATCGATCGTAGCTAGCATCGAT";
    const std::string hp(12, 'A');
    const std::string seq = flank + hp + flank;
    const auto ivs = sdust_intervals(seq, 5, 20);
    REQUIRE(!ivs.empty());
    bool covers_hp = false;
    const int hp_beg = static_cast<int>(flank.size());
    const int hp_end = hp_beg + static_cast<int>(hp.size());
    for (const auto& iv : ivs) {
        if (iv.beg <= hp_beg && iv.end >= hp_end) {
            covers_hp = true;
        }
    }
    REQUIRE(covers_hp);
}

TEST_CASE("sdust returns empty on short or N-only sequences", "[pgphase_noisy]") {
    REQUIRE(sdust_intervals("").empty());
    REQUIRE(sdust_intervals("AC").empty());
    REQUIRE(sdust_intervals(std::string(50, 'N')).empty());
}

TEST_CASE("tandem_tracts detects periods 1..6 within len 10..500", "[pgphase_noisy]") {
    const std::string flank_l = "GCTAGCATGCATGCTAGCAG";
    const std::string flank_r = "GTCGATCGTAGCTGACTGTC";
    const int f = static_cast<int>(flank_l.size());

    SECTION("homopolymer length 10 is detected with 1 bp padding") {
        const std::string seq = flank_l + std::string(10, 'T') + flank_r;
        const auto ivs = tandem_tracts(seq);
        REQUIRE(ivs.size() == 1);
        REQUIRE(ivs[0].beg == f - 1);
        REQUIRE(ivs[0].end == f + 10 + 1);
    }

    SECTION("homopolymer length 9 is ignored") {
        const std::string seq = flank_l + std::string(9, 'T') + flank_r;
        REQUIRE(tandem_tracts(seq).empty());
    }

    SECTION("period-4 STR with 3 copies (12 bp) is detected") {
        const std::string str = "CCCTCCCTCCCT";
        const std::string seq = flank_l + str + flank_r;
        const auto ivs = tandem_tracts(seq);
        REQUIRE(ivs.size() == 1);
        REQUIRE(ivs[0].beg == f - 1);
        REQUIRE(ivs[0].end == f + static_cast<int>(str.size()) + 1);
    }

    SECTION("period-6 STR requires 3 copies (18 bp)") {
        const std::string two_copies = "TTGCACTTGCAC";
        const std::string three_copies = "TTGCACTTGCACTTGCAC";
        REQUIRE(tandem_tracts(flank_l + two_copies + flank_r).empty());
        const auto ivs = tandem_tracts(flank_l + three_copies + flank_r);
        REQUIRE(ivs.size() == 1);
        REQUIRE(ivs[0].beg == f - 1);
        REQUIRE(ivs[0].end == f + static_cast<int>(three_copies.size()) + 1);
    }

    SECTION("tract longer than 500 bp is excluded") {
        const std::string long_hp(501, 'G');
        REQUIRE(tandem_tracts(flank_l + long_hp + flank_r).empty());
    }

    SECTION("lowercase input is handled identically") {
        const std::string str = "cacacacacaca";
        const auto ivs = tandem_tracts(flank_l + str + flank_r);
        REQUIRE(ivs.size() == 1);
        REQUIRE(ivs[0].beg == f - 1);
        REQUIRE(ivs[0].end == f + static_cast<int>(str.size()) + 1);
    }
}

TEST_CASE("extension_intervals merges sdust and tandem tracts and widens overlaps",
          "[pgphase_noisy]") {
    const std::string flank = "ACGTTGCACGTAGCATCGATCGTAGCTAGCATCGAT";
    const std::string compound = "ATATATATATAT" + std::string("G") + "CCCTCCCTCCCTCCCT";
    const std::string seq = flank + compound + flank;
    const auto ext = extension_intervals(seq);
    REQUIRE(!ext.empty());
    const int c_beg = static_cast<int>(flank.size());
    const int c_end = c_beg + static_cast<int>(compound.size());
    const Interval widened = widen_interval(ext, c_beg + 2, c_beg + 4);
    REQUIRE(widened.beg <= c_beg);
    REQUIRE(widened.end >= c_end);
}

TEST_CASE("widest_gap_middle and is_split_flank_clean match noisy.mojo semantics",
          "[pgphase_noisy]") {
    const std::vector<Interval> tight = {{10, 20}, {30, 50}, {90, 110}};
    REQUIRE(widest_gap_middle(tight, 0, 120) == 69);  // gap [50, 90) width 40
    REQUIRE(widest_gap_middle(tight, 10, 20) == -1);
    REQUIRE(widest_gap_middle(tight, 12, 18) == -1);
    REQUIRE(widest_gap_middle({}, 10, 20) == 14);

    const std::vector<Interval> repeats = {{0, 15}, {100, 120}};
    REQUIRE(!is_split_flank_clean(repeats, 40, 30));  // [10, 70) overlaps [0, 15)
    REQUIRE(is_split_flank_clean(repeats, 50, 30));   // [20, 80) is clean
    REQUIRE(!is_split_flank_clean(repeats, 80, 30));  // [50, 110) overlaps [100, 120)
}

}  // namespace unittest
}  // namespace vg

TEST_CASE("parallel extension_intervals matches sequential output exactly", "[pgphase_noisy]") {
    std::string seq;
    seq.reserve(320000);
    const char bases[] = "ACGT";
    uint64_t state = 0x123456789abcdefULL;
    for (size_t i = 0; i < 320000; ++i) {
        if (i % 50000 >= 24990 && i % 50000 < 25040) {
            seq.push_back("AT"[(i % 2)]);
        } else if (i % 40000 >= 39980) {
            seq.push_back('A');
        } else {
            state = state * 6364136223846793005ULL + 1442695040888963407ULL;
            seq.push_back(bases[(state >> 62) & 3]);
        }
    }
    const auto par = vg::pgphase_noisy::extension_intervals(seq);
    auto seq_res = vg::pgphase_noisy::sdust_intervals(seq);
    const auto tracts = vg::pgphase_noisy::tandem_tracts(seq, vg::pgphase_noisy::kDefaultTractMaxPeriod, vg::pgphase_noisy::kDefaultTractMinLen, vg::pgphase_noisy::kDefaultTractMaxLen, 1);
    seq_res.insert(seq_res.end(), tracts.begin(), tracts.end());
    seq_res = vg::pgphase_noisy::merge_intervals(std::move(seq_res));
    REQUIRE(par.size() == seq_res.size());
    for (size_t i = 0; i < par.size(); ++i) {
        REQUIRE(par[i].beg == seq_res[i].beg);
        REQUIRE(par[i].end == seq_res[i].end);
    }
}

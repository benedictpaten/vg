#include <string>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../pgphase_noisy.hpp"

namespace vg {
namespace unittest {

using namespace std;
using namespace vg::pgphase_noisy;

TEST_CASE("extension_intervals detects homopolymers and tandem repeats and widens overlaps",
          "[pgphase_noisy]") {
    REQUIRE(extension_intervals("").empty());
    REQUIRE(extension_intervals("NNNNNNNNNNNNNNNNNNNN").empty());

    // 18-bp A homopolymer inside neutral flanking DNA.
    const string hp = "ACGTCTAGACGTAGTCGA" + string(18, 'A') + "TGCTAGCATGCATGCTAG";
    const auto ivs = extension_intervals(hp);
    REQUIRE(!ivs.empty());
    const Interval widened = widen_interval(ivs, 20, 24);
    REQUIRE(widened.beg <= 18);
    REQUIRE(widened.end >= 36);

    // 18-bp dinucleotide repeat (AT x 9).
    string dinuc = "GCTAGCATGCTAGCATGC";
    for (int i = 0; i < 9; ++i) {
        dinuc += "AT";
    }
    dinuc += "GCTAGCATGCTAGCATGC";
    const auto divs = extension_intervals(dinuc);
    REQUIRE(!divs.empty());
    bool covers_repeat = false;
    for (const Interval& iv : divs) {
        if (iv.beg <= 20 && iv.end >= 34) {
            covers_repeat = true;
        }
    }
    REQUIRE(covers_repeat);
}

TEST_CASE("has_uncovered_stretch detects clean non-repeat stretches accurately",
          "[pgphase_noisy]") {
    const vector<Interval> ivs = {{10, 20}, {50, 70}};
    REQUIRE(has_uncovered_stretch(ivs, 0, 100, 30));
    REQUIRE_FALSE(has_uncovered_stretch(ivs, 0, 100, 31));
    REQUIRE(has_uncovered_stretch(ivs, 20, 50, 30));
    REQUIRE_FALSE(has_uncovered_stretch(ivs, 10, 20, 1));
}


TEST_CASE("tandem_repeat_intervals and leading_tandem_repeat match repeat boundaries", "[pgphase_noisy]") {
    const auto [hp_p, hp_len] = pgphase_noisy::leading_tandem_repeat("AAAAAAACGT");
    REQUIRE(hp_p == 1);
    REQUIRE(hp_len == 7);

    const auto [di_p, di_len] = pgphase_noisy::leading_tandem_repeat("atatatatGGCC");
    REQUIRE(di_p == 2);
    REQUIRE(di_len == 8);

    const auto [no_p, no_len] = pgphase_noisy::leading_tandem_repeat("ACGTACGT");
    REQUIRE(no_p == 4);
    REQUIRE(no_len == 8);

    const auto [none_p, none_len] = pgphase_noisy::leading_tandem_repeat("ACGTGCAT");
    REQUIRE(none_p == 0);
    REQUIRE(none_len == 0);

    const auto compound = pgphase_noisy::tandem_repeat_intervals("CCCTCCCTCTTCCTTC", 6, 6, 200, 2, 0);
    REQUIRE_FALSE(compound.empty());
    REQUIRE(compound.front().beg == 0);
    REQUIRE(compound.back().end == 16);

    const auto edge = pgphase_noisy::tandem_repeat_intervals("AAAAAAAAAAGTCATGCCAG", 6, 10, 200, 2, 0);
    REQUIRE(edge.size() == 1);
    REQUIRE(edge[0].beg == 0);
    REQUIRE(edge[0].end == 10);
}

}  // namespace unittest
}  // namespace vg

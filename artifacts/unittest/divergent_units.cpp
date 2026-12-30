/** \file
 * Unit tests for the stretches of a chain where many reads differ from the graph by more than their errors.
 */

#include <string>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../divergent_units.hpp"

namespace vg::unittest {

using namespace std;
using namespace vg::multipass;

namespace {

/// Blocks of 10 kb with 400 kb of judged reads each, the shares of them that are divergent being `shares`.
vector<DivergentBlock> blocks_of(const vector<double>& shares) {
    vector<DivergentBlock> blocks;
    for (const double share : shares) {
        blocks.push_back({10'000, 400'000, share * 400'000});
    }
    return blocks;
}

using Units = vector<pair<size_t, size_t>>;

}

TEST_CASE("The errors expected of a read are the mean of its bases'", "[assembly_proposer][divergent_units]") {
    REQUIRE(expected_error("") < 0.0);
    REQUIRE(expected_error(string(10, (char)20)) == Approx(0.01));
    REQUIRE(expected_error(string(5, (char)10) + string(5, (char)30)) == Approx(0.0505));
}

TEST_CASE("A read is divergent by what its own qualities do not explain", "[assembly_proposer][divergent_units]") {
    const DivergentUnitOptions options;
    DivergentBlock block;
    SECTION("A good read with 3% of substitutions is") {
        judge_read(block, 10'000, 300, 0.002, options);
        REQUIRE(block.judged == 10'000);
        REQUIRE(block.divergent == 10'000);
    }
    SECTION("A poor read with as many is not") {
        judge_read(block, 10'000, 300, 0.05, options);
        REQUIRE(block.judged == 10'000);
        REQUIRE(block.divergent == 0);
    }
    SECTION("One with no qualities, or few bases there, is not judged") {
        judge_read(block, 10'000, 300, expected_error(""), options);
        judge_read(block, 999, 300, 0.002, options);
        judge_read(block, 0, 0, 0.002, options);
        REQUIRE(block.judged == 0);
        REQUIRE(block.share() == 0);
    }
}

TEST_CASE("A divergent unit goes to the first block either way whose reads are the place's own",
          "[assembly_proposer][divergent_units]") {
    REQUIRE(divergent_units(blocks_of({0, 1, 0}), DivergentUnitOptions()).empty());
    DivergentUnitOptions options;
    options.share = 0.15;
    SECTION("With no share there are none") {
        REQUIRE(divergent_units(blocks_of({0, 0.1, 0.14, 0.1, 0}), options).empty());
        REQUIRE(divergent_units({}, options).empty());
    }
    SECTION("It includes that block") {
        REQUIRE(divergent_units(blocks_of({0, 0, 0.06, 0.3, 0.4, 0.12, 0.02, 0}), options) == Units{{1, 6}});
    }
    SECTION("A block with no judged reads does not end it") {
        vector<DivergentBlock> blocks = blocks_of({0, 0, 0.3, 0, 0, 0});
        blocks[3].judged = 0;
        REQUIRE(divergent_units(blocks, options) == Units{{1, 4}});
    }
    SECTION("At the end of the chain it ends where its share does") {
        REQUIRE(divergent_units(blocks_of({0.1, 0.3, 0.3, 0}), options) == Units{{1, 3}});
    }
    SECTION("Where no end is near it ends where its share does") {
        options.max_extension = 20'000;
        REQUIRE(divergent_units(blocks_of({0, 0.1, 0.1, 0.1, 0.1, 0.3, 0}), options) == Units{{5, 6}});
    }
    SECTION("Two with a block between them that is as long as a flank are apart, and neither has it") {
        vector<DivergentBlock> blocks = blocks_of({0, 0.3, 0, 0.3, 0});
        REQUIRE(divergent_units(blocks, options) == Units{{0, 4}});
        blocks[2].length = 100'000;
        REQUIRE(divergent_units(blocks, options) == Units{{0, 1}, {3, 4}});
    }
    SECTION("Two are one where there is too little between them for a flank") {
        vector<double> shares(30, 0.0);
        shares[5] = shares[12] = 0.3;
        REQUIRE(divergent_units(blocks_of(shares), options) == Units{{4, 13}});
        shares[12] = 0.0;
        shares[24] = 0.3;
        REQUIRE(divergent_units(blocks_of(shares), options) == Units{{4, 6}, {23, 25}});
    }
    SECTION("How many reads there are does not matter") {
        vector<DivergentBlock> blocks = blocks_of({0, 0.3, 0});
        for (DivergentBlock& block : blocks) {
            block.judged /= 20;
            block.divergent /= 20;
        }
        REQUIRE(divergent_units(blocks, options) == Units{{0, 2}});
    }
    SECTION("A share of 0 turns it off") {
        options.share = 0;
        REQUIRE(divergent_units(blocks_of({0, 1, 0}), options).empty());
    }
}

TEST_CASE("A divergent unit that shares a block with a repeat unit is not made, and leaves that as it is",
          "[assembly_proposer][divergent_units]") {
    const Units repeats{{10, 20}};
    REQUIRE(apart_from({{12, 14}}, repeats).empty());
    REQUIRE(apart_from({{5, 10}}, repeats).empty());
    REQUIRE(apart_from({{20, 25}}, repeats).empty());
    REQUIRE(apart_from({{5, 25}}, repeats).empty());
    REQUIRE(apart_from({{5, 9}, {15, 16}, {21, 25}}, repeats) == Units{{5, 9}, {21, 25}});
    REQUIRE(apart_from({{5, 9}}, {}) == Units{{5, 9}});
}

}

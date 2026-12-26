/** \file
 * Unit tests for the stretches of a chain with reads for fewer copies than are called, and the
 * runs assembled for them.
 */

#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../copy_deficit.hpp"

namespace vg::unittest {

using namespace std;
using namespace vg::multipass;

namespace {

/// Make a block of 10 kb called at `copies` copies, with primary and secondary records at these
/// depths.
ChainBlock block(double primary, double secondary, double copies = 2.0) {
    return ChainBlock{10'000, copies, primary * 10'000, secondary * 10'000};
}

/// Set the blocks of `blocks` from `from` to before `to` to `with`.
void fill(vector<ChainBlock>& blocks, size_t from, size_t to, const ChainBlock& with) {
    std::fill(blocks.begin() + from, blocks.begin() + to, with);
}

}

TEST_CASE("A long stretch with reads for one copy of two and secondary records is a deficit",
          "[assembly_proposer][copy_deficit]") {
    const CopyDeficitOptions options;
    vector<ChainBlock> blocks(100, block(40, 0));
    SECTION("It holds the blocks that lack a copy") {
        fill(blocks, 40, 70, block(20, 60));
        const vector<CopyStretch> found = copy_stretches(blocks, options);
        REQUIRE(found.size() == 1);
        REQUIRE(found[0].deficit);
        REQUIRE(found[0].first <= 40);
        REQUIRE(found[0].first >= 35);
        REQUIRE(found[0].last >= 69);
        REQUIRE(found[0].last <= 74);
    }
    SECTION("Without secondary records it is not one") {
        fill(blocks, 40, 70, block(20, 1));
        REQUIRE(copy_stretches(blocks, options).empty());
    }
    SECTION("With fewer bases in them than are missing it is not one") {
        fill(blocks, 40, 70, block(20, 15));
        REQUIRE(copy_stretches(blocks, options).empty());
    }
    SECTION("A stretch shorter than a window is not one") {
        fill(blocks, 40, 44, block(20, 60));
        REQUIRE(copy_stretches(blocks, options).empty());
    }
    SECTION("Depth as low as unique sequence can have is not one") {
        fill(blocks, 40, 70, block(28, 60));
        REQUIRE(copy_stretches(blocks, options).empty());
    }
    SECTION("A stretch called at one copy has reads for it") {
        fill(blocks, 40, 70, block(20, 60, 1.0));
        REQUIRE(copy_stretches(blocks, options).empty());
    }
    SECTION("Depth is compared with the chain's own") {
        fill(blocks, 40, 70, block(20, 60));
        REQUIRE(chain_depth(blocks) == 40);
        // Twice the reads everywhere say the same.
        vector<ChainBlock> twice = blocks;
        for (ChainBlock& one : twice) {
            one.primary *= 2;
            one.secondary *= 2;
        }
        REQUIRE(copy_stretches(twice, options).size() == 1);
        // A chain with one copy fewer than called throughout has nothing to compare with.
        REQUIRE(copy_stretches(vector<ChainBlock>(100, block(20, 60)), options).empty());
        REQUIRE(copy_stretches(vector<ChainBlock>(100, block(0, 60)), options).empty());
        REQUIRE(chain_depth({}) == 0);
    }
    SECTION("A chain shorter than a window has none") {
        REQUIRE(copy_stretches(vector<ChainBlock>(9, block(0, 60)), options).empty());
        REQUIRE(copy_stretches({}, options).empty());
    }
    SECTION("One long block is a window of its own") {
        blocks.resize(200, block(40, 0));
        blocks[50] = ChainBlock{1'000'000, 2.0, 15e6, 30e6};
        const vector<CopyStretch> found = copy_stretches(blocks, options);
        REQUIRE(found.size() == 1);
        REQUIRE(found[0].first <= 50);
        REQUIRE(found[0].last >= 50);
    }
}

TEST_CASE("A deficit is run together with the excess that has its reads", "[assembly_proposer][copy_deficit]") {
    const CopyDeficitOptions options;
    vector<ChainBlock> blocks(400, block(40, 0));
    fill(blocks, 100, 150, block(18, 60));
    fill(blocks, 250, 280, block(62, 20));
    const vector<CopyStretch> stretches = copy_stretches(blocks, options);
    REQUIRE(stretches.size() == 2);
    REQUIRE(stretches[0].deficit);
    REQUIRE(!stretches[1].deficit);
    const size_t margin = 10;
    SECTION("Where the excess's reads have secondary records on the deficit") {
        const auto runs = copy_runs(blocks, stretches, {{1, ExcessLinks{100, {{0, 60}}}}}, options);
        REQUIRE(runs == vector<pair<size_t, size_t>>{{stretches[0].first - margin,
                                                      stretches[1].last + margin}});
    }
    SECTION("Not where too few of them do, or it is too far away") {
        const vector<pair<size_t, size_t>> alone{{stretches[0].first - margin,
                                                  stretches[0].last + margin}};
        REQUIRE(copy_runs(blocks, stretches, {{1, ExcessLinks{100, {{0, 40}}}}}, options) == alone);
        REQUIRE(copy_runs(blocks, stretches, {{1, ExcessLinks{0, {{0, 0}}}}}, options) == alone);
        REQUIRE(copy_runs(blocks, stretches, {}, options) == alone);
        CopyDeficitOptions near = options;
        near.max_distance = 500'000;
        REQUIRE(copy_runs(blocks, stretches, {{1, ExcessLinks{100, {{0, 60}}}}}, near) == alone);
    }
    SECTION("An excess alone makes no run") {
        REQUIRE(copy_runs(blocks, {stretches[1]}, {{0, ExcessLinks{100, {}}}}, options).empty());
    }
    SECTION("Two deficits linked to one excess are one run, and a run ends with the chain") {
        const vector<CopyStretch> both{{0, 20, true}, {250, 280, false}, {380, 399, true}};
        const auto runs =
            copy_runs(blocks, both, {{1, ExcessLinks{100, {{0, 60}, {2, 60}}}}}, options);
        REQUIRE(runs == vector<pair<size_t, size_t>>{{0, 399}});
    }
}

}

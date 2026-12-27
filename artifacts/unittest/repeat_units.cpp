/** \file
 * Unit tests for the stretches of a chain that hold copies of a repeat, each assembled as one site.
 */

#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../repeat_units.hpp"

namespace vg::unittest {

using namespace std;
using namespace vg::multipass;

namespace {

/// Blocks of 10 kb at 40 reads deep, all of certain placement.
vector<ChainBlock> unique_blocks(size_t count) {
    return vector<ChainBlock>(count, ChainBlock{10'000, 400'000, 0});
}

/// Make the blocks from `a` on and those from `b` on, `count` of each, copies of each other, where
/// `share` of the reads of each fit the other.
void copies(vector<ChainBlock>& blocks, BlockLinks& links, size_t a, size_t b, size_t count,
            double share) {
    for (size_t i = 0; i < count; ++i) {
        for (const auto& [on, other] : {pair(a + i, b + i), pair(b + i, a + i)}) {
            blocks[on].uncertain = share * blocks[on].primary;
            links[on].emplace_back(other, (uint64_t)(share * blocks[on].primary));
        }
    }
}

}

TEST_CASE("A read links the blocks of its uncertain primary records to those of its secondary ones",
          "[assembly_proposer][repeat_units]") {
    SECTION("By the bases of the read on both") {
        const BlockLinks links = block_links({{7, 1, 0, 6'000, false}, {7, 2, 6'000, 9'000, false},
                                              {7, 5, 4'000, 9'000, true}}, 6);
        REQUIRE(links[1] == vector<pair<size_t, uint64_t>>{{5, 2'000}});
        REQUIRE(links[2] == vector<pair<size_t, uint64_t>>{{5, 3'000}});
        REQUIRE(links[5].empty());
    }
    SECTION("Not to those of another read") {
        const BlockLinks links = block_links({{7, 1, 0, 6'000, false}, {8, 5, 0, 6'000, true}}, 6);
        REQUIRE(links[1].empty());
    }
}

TEST_CASE("A repeat unit holds the copies of a repeat, and all between them",
          "[assembly_proposer][repeat_units]") {
    const RepeatUnitOptions options;
    vector<ChainBlock> blocks = unique_blocks(400);
    BlockLinks links(blocks.size());
    using Units = vector<pair<size_t, size_t>>;
    SECTION("Unique sequence has none") {
        REQUIRE(repeat_units(blocks, links, options).empty());
    }
    SECTION("No blocks have none") {
        REQUIRE(repeat_units({}, {}, options).empty());
    }
    SECTION("It goes on until a window has few reads of uncertain placement") {
        copies(blocks, links, 100, 200, 20, 0.5);
        const Units units = repeat_units(blocks, links, options);
        REQUIRE(units.size() == 1);
        // Links reach past the copies as far as their windows, and the ends a window past those.
        REQUIRE(units[0].first <= 90);
        REQUIRE(units[0].first >= 80);
        REQUIRE(units[0].second >= 229);
        REQUIRE(units[0].second <= 239);
    }
    SECTION("It does not depend on how many reads there are") {
        copies(blocks, links, 100, 200, 20, 0.5);
        const Units units = repeat_units(blocks, links, options);
        for (size_t b = 0; b < blocks.size(); ++b) {
            blocks[b].primary /= 4;
            blocks[b].uncertain /= 4;
            for (auto& [other, bases] : links[b]) {
                bases /= 4;
            }
        }
        REQUIRE(repeat_units(blocks, links, options) == units);
    }
    SECTION("Copies that few of the reads fit are none") {
        copies(blocks, links, 100, 200, 20, 0.2);
        REQUIRE(repeat_units(blocks, links, options).empty());
    }
    SECTION("Copies farther apart than its reach are none") {
        blocks = unique_blocks(1000);
        links.resize(blocks.size());
        copies(blocks, links, 100, 700, 20, 0.5);
        REQUIRE(repeat_units(blocks, links, options).empty());
    }
    SECTION("Units that meet are one, and others are apart") {
        copies(blocks, links, 50, 80, 20, 0.5);
        copies(blocks, links, 110, 140, 20, 0.5);
        copies(blocks, links, 250, 300, 20, 0.5);
        const Units units = repeat_units(blocks, links, options);
        REQUIRE(units.size() == 2);
        REQUIRE(units[0].first <= 50);
        REQUIRE(units[0].second >= 159);
        REQUIRE(units[1].first > units[0].second);
    }
    SECTION("A copy at the end of the chain ends there") {
        copies(blocks, links, 300, 380, 20, 0.5);
        REQUIRE(repeat_units(blocks, links, options).at(0).second == 399);
    }
    SECTION("A block with more bases than a window is a window") {
        blocks[150].length = 9'000'000;
        copies(blocks, links, 100, 130, 20, 0.5);
        REQUIRE(repeat_units(blocks, links, options).size() == 1);
    }
}

}

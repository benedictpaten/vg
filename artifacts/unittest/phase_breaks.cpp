/// \file phase_breaks.cpp
///
/// Unit tests for lining up the breaks of a pair of alleles.

#include "catch.hpp"
#include "../phase_breaks.hpp"

namespace vg::unittest {
using namespace std;
using namespace vg::multipass;

TEST_CASE("A stretch that reads do not link along either allele is a break of both", "[phase_breaks]") {
    // Allele 1 has 1,000 bases at 5,000 that allele 0 lacks.
    AllelePlaces alike;
    for (size_t at = 0; at < 20'000; at += 50) {
        alike.push_back({at, at < 5'000 ? at : at + 1'000});
    }
    // Reads of other copies put a few bases elsewhere.
    alike.push_back({8'010, 300});
    alike.push_back({12'010, 19'000});
    const array<size_t, 2> lengths{20'000, 21'000};
    REQUIRE(join_breaks({}, alike, lengths).empty());
    // One on each allele, apart.
    vector<PhaseBreak> breaks = join_breaks({{{{8'000, 9'000}}, {{16'000, 17'000}}}}, alike, lengths);
    REQUIRE(breaks.size() == 2);
    REQUIRE(breaks[0].stretch[0] == pair<size_t, size_t>(8'000, 9'000));
    REQUIRE(breaks[0].stretch[1] == pair<size_t, size_t>(9'000, 10'000));
    REQUIRE(breaks[1].stretch[0] == pair<size_t, size_t>(15'000, 16'000));
    REQUIRE((breaks[0].cut[0] < breaks[1].cut[0] && breaks[0].cut[1] < breaks[1].cut[1]));
    // Of the same stretch, one.
    REQUIRE(join_breaks({{{{8'000, 9'000}}, {{8'900, 10'500}}}}, alike, lengths).size() == 1);
    // In bases that the other allele lacks, it is a point of the other.
    breaks = join_breaks({{{}, {{5'300, 5'500}}}}, alike, lengths);
    REQUIRE(breaks.size() == 1);
    REQUIRE((breaks[0].stretch[0].first >= 4'900 && breaks[0].stretch[0].second <= 5'050));
    // One known on both alleles stays as it is, and what meets it on either is of it.
    const vector<PhaseBreak> known{PhaseBreak{{{{2'000, 2'100}, {2'400, 2'600}}}, {0, 0}}};
    breaks = join_breaks({}, alike, lengths, known);
    REQUIRE(breaks == vector<PhaseBreak>{PhaseBreak{{{{2'000, 2'100}, {2'400, 2'600}}}, {2'050, 2'500}}});
    REQUIRE(join_breaks({{{{2'050, 2'300}}, {}}}, alike, lengths, known).size() == 1);
    // With no read aligned to both, all of the other allele is the break's.
    REQUIRE(join_breaks({{{{10, 20}}, {}}}, {}, lengths)[0].stretch[1] == pair<size_t, size_t>(0, 21'000));
}

TEST_CASE("Breaks are of the strands that have the pair's bases", "[phase_breaks]") {
    PairBreaks pair;
    const array<string, 2> alleles{"ACGT", "ACGTT"};
    for (int allele = 0; allele < 2; ++allele) {
        pair.length[allele] = alleles[allele].size();
        pair.hash[allele] = std::hash<string>()(alleles[allele]);
    }
    REQUIRE(pair.first_allele({alleles[0], alleles[1]}) == 0);
    REQUIRE(pair.first_allele({alleles[1], alleles[0]}) == 1);
    REQUIRE(!pair.first_allele({alleles[0], alleles[0]}));
    REQUIRE(!pair.first_allele({alleles[0], std::nullopt}));
    // Of strands that have them the other way round, with the last piece phased with the next site.
    REQUIRE(!cut_site(pair, {alleles[0], alleles[1]}, 7, 90, 50));
    pair.breaks = {PhaseBreak{{{{0, 2}, {1, 3}}}, {1, 2}}, PhaseBreak{{{{3, 3}, {4, 4}}}, {3, 4}}};
    const optional<CutSite> cut = cut_site(pair, {alleles[1], alleles[0]}, 7, 90, 50);
    REQUIRE(cut);
    REQUIRE((cut->cuts[0] == vector<size_t>{2, 4} && cut->cuts[1] == vector<size_t>{1, 3}));
    REQUIRE(cut->phase_sets == vector<size_t>{7, 51, 90});
    REQUIRE(cut->blocks == vector<size_t>{51, 52});
    REQUIRE(cut_site(pair, {alleles[0], alleles[1]}, 7, std::nullopt, 50)->phase_sets.back() == 52);
}

}

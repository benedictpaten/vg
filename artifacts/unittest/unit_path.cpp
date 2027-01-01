/** \file
 * Unit tests for the alleles of a unit as paths through its unitigs.
 */

#include <map>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../../src/utility.hpp"
#include "../unit_path.hpp"
#include "../unit_tails.hpp"

namespace vg::unittest {

using namespace std;
using namespace vg::multipass;

namespace {

/// Random sequences, the same on every run.
class Sequences {
public:
    string make(size_t length) {
        string bases;
        for (size_t i = 0; i < length; ++i) {
            bases += "ACGT"[random() % 4];
        }
        return bases;
    }

    /// Return `bases` with one base in about `every` changed.
    string changed(string bases, size_t every) {
        for (size_t i = random() % every; i < bases.size(); i += 1 + random() % (2 * every)) {
            bases[i] = bases[i] == 'A' ? 'C' : 'A';
        }
        return bases;
    }

private:
    std::minstd_rand random{17};
};

/// Align as minimap2 does sequences without insertions or deletions: a hit for each diagonal that
/// has 50 31-mers of the query or more, from its first to its last.
vector<PathHit> align_by_diagonals(const vector<NamedBases>& queries, const vector<NamedBases>& targets) {
    constexpr size_t k = 31;
    vector<PathHit> hits;
    for (const auto& [target_name, target] : targets) {
        unordered_map<string_view, vector<size_t>> places;
        for (size_t t = 0; t + k <= target.size(); ++t) {
            places[string_view(target).substr(t, k)].push_back(t);
        }
        for (const auto& [query_name, query] : queries) {
            map<int64_t, vector<size_t>> diagonals;
            for (size_t q = 0; q + k <= query.size(); ++q) {
                const auto found = places.find(string_view(query).substr(q, k));
                if (found != places.end()) {
                    for (const size_t t : found->second) {
                        diagonals[(int64_t)t - (int64_t)q].push_back(q);
                    }
                }
            }
            for (const auto& [diagonal, on] : diagonals) {
                if (on.size() < 50) {
                    continue;
                }
                PathHit hit{.query = query_name, .query_length = query.size(), .query_from = on.front(),
                            .query_to = on.back() + k, .target = target_name,
                            .target_length = target.size(),
                            .target_from = (size_t)((int64_t)on.front() + diagonal),
                            .target_to = (size_t)((int64_t)on.back() + diagonal) + k};
                for (size_t q = hit.query_from; q < hit.query_to; ++q) {
                    if (query[q] != target[(size_t)((int64_t)q + diagonal)]) {
                        hit.differences_at.push_back(q);
                    }
                }
                hit.differences = hit.differences_at.size();
                hits.push_back(hit);
            }
        }
    }
    return hits;
}

}

TEST_CASE("The stretch of a sequence that is like another has few differences for its length",
          "[assembly_proposer][unit_path]") {
    PathHit hit{.query_from = 1'000, .query_to = 21'000};
    REQUIRE(hit.alike() == pair<size_t, size_t>(1'000, 21'000));
    // One in 100 up to 5,000 costs more than its bases.
    for (size_t at = 1'050; at < 5'000; at += 100) {
        hit.differences_at.push_back(at);
    }
    REQUIRE(hit.alike() == pair<size_t, size_t>(4'951, 21'000));
    // One in 5,000 does not, and one near the end does.
    hit.differences_at.insert(hit.differences_at.end(), {10'000, 15'000, 20'900});
    REQUIRE(hit.alike() == pair<size_t, size_t>(4'951, 20'900));

    // Bases that one of the two lacks are as many differences as would have cost as much.
    PathHit gapped{.query_from = 1'000, .query_to = 21'000, .differences_at = {14'000}, .gaps = {{.at = 14'000, .bases = 300}}};
    REQUIRE(gapped.charged(1'000, 21'000) == 1);
    REQUIRE(gapped.alike() == pair<size_t, size_t>(1'000, 21'000));
    gapped.gaps[0].bases = 8'000;
    REQUIRE(gapped.charged(1'000, 21'000) == 17);
    REQUIRE((gapped.charged(1'000, 14'000) == 0 && gapped.charged(14'001, 21'000) == 0));
    REQUIRE(gapped.alike() == pair<size_t, size_t>(1'000, 14'000));
    // Those that the query has are not like the target, and the stretch does not start among them.
    PathHit inserted{.query_from = 1'000, .query_to = 31'000, .differences_at = {11'000},
                     .gaps = {{.at = 11'000, .bases = 12'000, .on_query = true}}};
    REQUIRE(inserted.charged(1'000, 31'000) == 25);
    REQUIRE((inserted.like(1'000, 31'000) == 30'000 - 12'000 - 12'500 && inserted.like(1'000, 11'000) == 10'000));
    REQUIRE(inserted.alike() == pair<size_t, size_t>(1'000, 11'000));
    inserted.query_from = 5'000;
    REQUIRE(inserted.alike() == pair<size_t, size_t>(23'000, 31'000));
    // One of few bases is gone past.
    inserted.gaps[0].bases = 300;
    REQUIRE(inserted.alike() == pair<size_t, size_t>(5'000, 31'000));
}

TEST_CASE("A flank is not placed on a copy of the end of it where the unitig has all of it elsewhere",
          "[assembly_proposer][unit_path]") {
    Sequences sequences;
    // The flank of strand 0 differs from its unitig at 20 bases. Further on that has the last 14,000 bases
    // of the flank again, with none.
    const string before = sequences.make(40'000), after = sequences.make(40'000);
    const string first = sequences.make(30'000), second = sequences.make(20'000);
    const string called = sequences.changed(before, 2'000), copy = called.substr(26'000);
    const string other = sequences.changed(first + second, 500);
    auto trace = [&](const string& has) {
        const array<ScaffoldGuide, 2> guides{ScaffoldGuide{called, sequences.make(1'000), after},
                                             ScaffoldGuide{sequences.changed(before, 300), sequences.make(1'000),
                                                           sequences.changed(after, 300)}};
        const UnitigGraph graph{.unitigs = {{"a", has + first + copy + second + after},
                                            {"b", guides[1].before + other + guides[1].after}},
                                .links = {}, .reads = {20, 20}, .read_starts = 5e-4};
        return trace_unit(graph, {}, guides, align_by_diagonals);
    };
    SECTION("It is in one piece there") {
        const UnitPaths paths = trace(before);
        REQUIRE((paths.declined.empty() && paths.alleles[0] && paths.alleles[1]));
        REQUIRE(paths.alleles[0]->bases == first + copy + second);
        REQUIRE(paths.alleles[1]->bases == other);
    }
    SECTION("It is in two pieces there, with 4,000 others in place of 3,000 between them") {
        const UnitPaths paths = trace(before.substr(0, 25'000) + sequences.make(4'000) + before.substr(28'000));
        REQUIRE((paths.declined.empty() && paths.alleles[0] && paths.alleles[1]));
        REQUIRE(paths.alleles[0]->bases == first + copy + second);
    }
    SECTION("A unitig that starts inside the flank lacks none of it") {
        const UnitPaths paths = trace(before.substr(30'000));
        REQUIRE((paths.declined.empty() && paths.alleles[0] && paths.alleles[1]));
        REQUIRE(paths.alleles[0]->bases == first + copy + second);
    }
}

TEST_CASE("The alleles of a unit are the cheapest flow of two through its unitigs",
          "[assembly_proposer][unit_path]") {
    Sequences sequences;
    // The two strands differ by one base in 500, and strand 1 has a repeat strand 0 has not.
    const string before = sequences.make(40'000);
    const string after = sequences.make(40'000);
    const string left = sequences.make(30'000);
    const string repeat = sequences.make(20'000);
    const string right = sequences.make(30'000);
    const array<string, 2> flanks_before{before, sequences.changed(before, 500)};
    const array<string, 2> flanks_after{after, sequences.changed(after, 500)};
    const array<string, 2> alleles{left + repeat + right,
                                   sequences.changed(left + repeat, 500)
                                       + sequences.changed(repeat + right, 500)};
    array<string, 2> strands;
    array<ScaffoldGuide, 2> guides;
    for (int strand = 0; strand < 2; ++strand) {
        strands[strand] = flanks_before[strand] + alleles[strand] + flanks_after[strand];
        // What is called there says nothing of the alleles.
        guides[strand] = ScaffoldGuide{flanks_before[strand], sequences.make(1'000),
                                       flanks_after[strand]};
    }
    // Each unitig is of 20 reads where nothing else is said.
    auto trace = [&](const vector<NamedBases>& unitigs, const vector<NamedBases>& contigs = {},
                     const vector<UnitigLink>& links = {}, vector<size_t> reads = {}) {
        reads.resize(unitigs.size(), 20);
        return trace_unit(UnitigGraph{unitigs, links, reads, 5e-4}, contigs, guides, align_by_diagonals);
    };
    auto right_alleles = [&](const UnitPaths& paths) {
        return paths.alleles[0] && paths.alleles[1] && paths.alleles[0]->bases == alleles[0]
               && paths.alleles[1]->bases == alleles[1];
    };
    SECTION("Each strand has a unitig of its own, whichever way round it is") {
        const UnitPaths paths = trace({{"a", strands[1]}, {"b", reverse_complement(strands[0])}});
        REQUIRE(paths.declined.empty());
        REQUIRE((paths.proved && paths.open_phase == 0 && paths.open_order == 0 && paths.open_unitigs == 0));
        REQUIRE(std::isinf(paths.margin));
        REQUIRE(right_alleles(paths));
        REQUIRE(paths.alleles[0]->contigs == vector<string>{"b-"});
        REQUIRE(paths.alleles[0]->contig_bases == alleles[0].size());
        // All but the 31-mers across the ends of the unit.
        REQUIRE(paths.unused < 0.001);
    }
    SECTION("A unitig left out costs only the share of it that is the unit's") {
        const string other = sequences.make(50'000);
        for (const double share : {1.0, 0.5, 0.0}) {
            const UnitigGraph graph{.unitigs = {{"a", strands[0]}, {"b", strands[1]}, {"c", other}},
                                    .links = {}, .reads = {20, 20, 20}, .read_starts = 5e-4,
                                    .share = {1.0, 1.0, share}};
            const UnitPaths paths = trace_unit(graph, {}, guides, align_by_diagonals);
            REQUIRE(right_alleles(paths));
            REQUIRE(paths.left_unitigs == 1);
            REQUIRE((share == 0.0 ? paths.unused < 0.001 : paths.unused > 0.1));
            const UnitPaths alone = trace({{"a", strands[0]}, {"b", strands[1]}});
            // Its reads, and its 31-mers.
            REQUIRE(paths.cost - alone.cost == Approx(share * (20 + other.size() / 31.0)).epsilon(0.1).margin(1e-6));
        }
    }
    SECTION("Where each of two unitigs can go on to either of two others the phase is open") {
        // Both strands have the same 12 kb there, and the assembler links all four ways across it.
        const string same = alleles[0].substr(20'000, 12'000);
        array<string, 2> meeting = strands;
        for (string& strand : meeting) {
            strand.replace(60'000, same.size(), same);
        }
        const vector<NamedBases> unitigs{{"a0", meeting[0].substr(0, 71'000)}, {"a1", meeting[1].substr(0, 71'000)},
                                         {"c0", meeting[0].substr(61'000)}, {"c1", meeting[1].substr(61'000)}};
        vector<UnitigLink> links;
        for (const char* from : {"a0", "a1"}) {
            for (const char* to : {"c0", "c1"}) {
                links.push_back({from, false, to, false, 10'000});
            }
        }
        const UnitPaths open = trace(unitigs, {}, links);
        REQUIRE(open.declined.empty());
        REQUIRE((open.open_phase > 0 && open.open_order == 0 && open.open_unitigs == 0));
        REQUIRE((!open.alleles[0]->one_piece && !open.alleles[1]->one_piece));
        // What differs from the pair with the tails changed is the join of each strand.
        REQUIRE(open.open_pairs.size() == 1);
        REQUIRE(open.open_pairs[0].kind == UnitPaths::OpenPair::Kind::phase);
        REQUIRE(open.open_pairs[0].joins.size() == 2);
        for (int strand = 0; strand < 2; ++strand) {
            const UnitPaths::OpenPair::Place& at = open.open_pairs[0].joins[strand];
            REQUIRE((at.strand == strand && at.unitig == 2 && !at.after));
            const vector<string>& taken = open.alleles[strand]->contigs;
            REQUIRE(at.names == taken[0] + " " + taken[1]);
            REQUIRE(open.alleles[strand]->provenance[1].place == 2);
        }
        // The overlap is from 61,000 to 71,000 of each strand, whose first 40,000 bases are its flank.
        const string line = open_lines(open, "unit");
        REQUIRE(line.starts_with("unit: open phase, 0.000 dearer; joins strand 0 21000-31000 "));
        REQUIRE(line.find(" strand 1 21000-31000 ") != string::npos);
        // Where it links each to its own alone, it is not.
        links = {links[0], links[3]};
        const UnitPaths known = trace(unitigs, {}, links);
        REQUIRE((known.open_phase == 0 && known.open_order == 0 && known.open_unitigs == 0));
        REQUIRE((known.open_pairs.empty() && open_lines(known, "unit").empty()));
        REQUIRE((known.alleles[0]->one_piece && known.alleles[1]->one_piece));
    }
    SECTION("What is between two stretches that both strands take is open though the flanks are known") {
        // Both have the same 12 kb at two places, each a unitig of its own that both strands pass.
        array<string, 2> meeting = strands;
        const string first = strands[0].substr(50'000, 12'000), second = strands[0].substr(100'000, 12'000);
        for (string& strand : meeting) {
            strand.replace(50'000, first.size(), first);
            strand.replace(100'000, second.size(), second);
        }
        vector<NamedBases> unitigs{{"p", first}, {"q", second}};
        vector<UnitigLink> links;
        for (int strand = 0; strand < 2; ++strand) {
            const string name = std::to_string(strand);
            unitigs.insert(unitigs.end(), {{"a" + name, meeting[strand].substr(0, 56'000)},
                                           {"b" + name, meeting[strand].substr(56'000, 50'000)},
                                           {"c" + name, meeting[strand].substr(106'000)}});
            links.insert(links.end(), {{"a" + name, false, "p", false, 6'000}, {"p", false, "b" + name, false, 6'000},
                                       {"b" + name, false, "q", false, 6'000}, {"q", false, "c" + name, false, 6'000}});
        }
        const UnitPaths paths = trace(unitigs, {}, links);
        REQUIRE(paths.declined.empty());
        REQUIRE(paths.open_phase == 1);
        REQUIRE((!paths.alleles[0]->one_piece && !paths.alleles[1]->one_piece));
    }
    SECTION("Unitigs that the assembler links are one path") {
        const UnitPaths paths = trace({{"a", strands[1]}, {"b", strands[0].substr(0, 75'000)},
                                       {"c", strands[0].substr(65'000)}}, {},
                                      {{"b", false, "c", false, 10'000}});
        REQUIRE(paths.declined.empty());
        REQUIRE(right_alleles(paths));
        REQUIRE(paths.alleles[0]->contigs == vector<string>{"b+", "c+"});
        REQUIRE((paths.alleles[0]->one_piece && paths.alleles[1]->one_piece));
    }
    SECTION("Unitigs whose ends overlap are one path without a link") {
        const vector<NamedBases> unitigs{{"a", strands[1]}, {"b", strands[0].substr(0, 75'000)},
                                         {"c", strands[0].substr(65'000)}, {"d", strands[0].substr(69'000, 20'000)}};
        // With no link at either end nothing says how long an overlap of ends that are next to each
        // other is.
        const UnitPaths alone = trace(unitigs);
        REQUIRE((alone.one_path || !alone.declined.empty()));
        // Where the end of b is linked to another unitig by more, the link to c lacks the reads that
        // start in the 1 kb by which its overlap is shorter: half of one.
        const string on = strands[0].substr(64'000, 11'000) + sequences.make(20'000);
        const UnitPaths paths = trace({unitigs[0], unitigs[1], unitigs[2], {"e", on}}, {},
                                      {{"b", false, "e", false, 11'000}});
        REQUIRE(paths.alleles[0]->contigs == vector<string>{"b+", "c+"});
        REQUIRE(right_alleles(paths));
        REQUIRE(paths.worst == Approx(1.5));
        // No read is known to link the two.
        REQUIRE((!paths.alleles[0]->one_piece && paths.alleles[1]->one_piece));
        // Where by more than an alignment's ends may lack, that c is not linked says that it is not next.
        const string far = strands[0].substr(62'000, 13'000) + sequences.make(20'000);
        const UnitPaths apart = trace({unitigs[0], unitigs[1], unitigs[2], {"e", far}}, {},
                                      {{"b", false, "e", false, 13'000}});
        REQUIRE((apart.one_path || !apart.declined.empty()));
        // One may be longer than what is aligned of the two ends.
        const string longer = strands[0].substr(20'000, 55'000);
        const UnitPaths over = trace({unitigs[0], unitigs[1], {"c", strands[0].substr(20'000)},
                                      {"e", longer + sequences.make(20'000)}}, {},
                                     {{"b", false, "e", false, 55'000}});
        REQUIRE(over.alleles[0]->contigs == vector<string>{"b+", "c+"});
        REQUIRE(right_alleles(over));
        REQUIRE(over.worst == Approx(1.0));
        // It costs the differences along all of it, though none are near its ends.
        const string between = sequences.changed(strands[0].substr(70'000, 15'000), 1'000);
        const size_t differences = [&] {
            size_t count = 0;
            for (size_t i = 0; i < between.size(); ++i) {
                count += between[i] != strands[0][70'000 + i];
            }
            return count;
        }();
        REQUIRE(differences > 5);
        const UnitPaths unlike = trace({unitigs[0], {"b", strands[0].substr(0, 115'000)},
                                        {"c", strands[0].substr(45'000, 25'000) + between
                                                  + strands[0].substr(85'000)},
                                        {"e", strands[0].substr(45'000, 70'000) + sequences.make(20'000)}},
                                       {}, {{"b", false, "e", false, 70'000}});
        REQUIRE(unlike.declined.empty());
        REQUIRE(unlike.alleles[0]->contigs == vector<string>{"b+", "c+"});
        REQUIRE(unlike.worst == Approx(1.0 + (double)differences));
    }
    SECTION("Copies of a repeat are not joined where the assembler links neither end") {
        // The 6 kb at the end of b are at the start of c too, 80 kb further on.
        const string repeat = sequences.make(6'000);
        const string own = strands[0].substr(0, 60'000) + repeat + strands[0].substr(60'000, 20'000)
                           + repeat + strands[0].substr(80'000);
        const UnitPaths paths = trace({{"a", strands[1]}, {"b", own.substr(0, 66'000)},
                                       {"c", own.substr(86'000)}});
        REQUIRE((paths.one_path || !paths.declined.empty()));
    }
    SECTION("Ends that the assembler links to nothing are joined where reads go across their overlap") {
        // Reads of 15 kb, one every 1 kb, some reversed, of `strand`.
        auto reads_of = [](const vector<string>& strands) {
            return ReadSource([strands](const function<void(const string&)>& visit) {
                for (const string& strand : strands) {
                    for (size_t at = 0; at + 15'000 <= strand.size(); at += 1'000) {
                        const string read = strand.substr(at, 15'000);
                        visit(at % 2'000 == 0 ? read : reverse_complement(read));
                    }
                }
            });
        };
        auto trace_with = [&](const vector<NamedBases>& unitigs, const array<ScaffoldGuide, 2>& guides,
                              const ReadSource& reads) {
            return trace_unit(UnitigGraph{unitigs, {}, vector<size_t>(unitigs.size(), 20), 5e-4}, {}, guides,
                              align_by_diagonals, {.joining_reads = reads});
        };
        // Two copies of 6 kb, 80 kb apart.
        const string repeat = sequences.make(6'000), between = sequences.make(80'000);
        const string own = strands[0].substr(0, 60'000) + repeat + between + repeat + strands[0].substr(60'000);
        const vector<NamedBases> copies{{"a", strands[1]}, {"b", own.substr(0, 66'000)},
                                        {"c", own.substr(146'000)}};
        // What is between them is in no unitig: b and c would be joined over it as well as two ends
        // that are next to each other, but no read goes from the one to the other.
        const UnitPaths lost = trace_with(copies, guides, reads_of({own, strands[1]}));
        REQUIRE((lost.one_path || !lost.declined.empty()));
        REQUIRE(lost.unlinked.size() == 1);
        REQUIRE(lost.unlinked[0].reads.tested);
        REQUIRE(lost.unlinked[0].reads.across == 0);
        REQUIRE(lost.unlinked[0].reads.other_after >= 2);
        REQUIRE(lost.unlinked[0].reads.other_before >= 2);
        // Where it is one, the path goes through it.
        vector<NamedBases> all = copies;
        all.emplace_back("m", own.substr(60'000, 92'000));
        const UnitPaths through = trace_with(all, guides, reads_of({own, strands[1]}));
        REQUIRE(through.declined.empty());
        REQUIRE(through.alleles[0]->contigs == vector<string>{"b+", "m+", "c+"});
        REQUIRE(through.alleles[0]->bases == own.substr(40'000, own.size() - 80'000));
        REQUIRE(!through.alleles[0]->one_piece);
        REQUIRE(through.unlinked.size() == 3);
        REQUIRE(std::ranges::count_if(through.unlinked, [](const UnlinkedOverlap& overlap) {
            return overlap.reads.vouched();
        }) == 2);
        // Ends that are next to each other, whichever way round the unitigs are.
        for (const bool reversed : {false, true}) {
            const string c = strands[0].substr(69'000);
            const vector<NamedBases> next{{"a", strands[1]}, {"b", strands[0].substr(0, 75'000)},
                                          {"c", reversed ? reverse_complement(c) : c}};
            const UnitPaths joined = trace_with(next, guides, reads_of({strands[0], strands[1]}));
            REQUIRE(joined.declined.empty());
            REQUIRE(right_alleles(joined));
            REQUIRE(joined.alleles[0]->contigs == vector<string>{"b+", reversed ? "c-" : "c+"});
            REQUIRE(joined.unlinked.size() == 1);
            REQUIRE(joined.unlinked[0].bases == 6'000);
            REQUIRE(joined.unlinked[0].reads.across >= 2);
            REQUIRE(joined.unlinked[0].reads.other_after == 0);
            REQUIRE(joined.unlinked[0].reads.other_before == 0);
            // Reads too short to go across it leave it undecided.
            const UnitPaths undecided = trace_with(next, guides, [&](const function<void(const string&)>& visit) {
                for (size_t at = 0; at + 5'000 <= strands[0].size(); at += 500) {
                    visit(strands[0].substr(at, 5'000));
                }
            });
            REQUIRE((undecided.one_path || !undecided.declined.empty()));
            REQUIRE(undecided.unlinked.size() == 1);
            REQUIRE(!undecided.unlinked[0].reads.vouched());
        }
    }
    SECTION("A read goes across an overlap only where it is on both sequences, and as far apart") {
        const string before = sequences.make(40'000), repeat = sequences.make(6'000);
        const string after = sequences.make(40'000), elsewhere = sequences.make(40'000);
        vector<pair<string, string>> ends;
        for (const string& bases : {before + repeat, repeat + after}) {
            ends.emplace_back("+", bases);
            ends.emplace_back("-", reverse_complement(bases));
        }
        auto ask = [&](const vector<string>& reads) {
            return reads_across(ends, {{0, 2, repeat.size()}}, [&](const function<void(const string&)>& visit) {
                std::ranges::for_each(reads, visit);
            }).front();
        };
        // Reads of 30 kb with the overlap, or what is there instead of it, 10 kb in.
        auto read_of = [](const string& sequence, size_t at) { return sequence.substr(at, 30'000); };
        const string joined = before + repeat + after, longer = before + repeat + repeat + repeat + after;
        const vector<string> agreeing{read_of(joined, 30'000), reverse_complement(read_of(joined, 31'000))};
        const OverlapReads two = ask(agreeing);
        REQUIRE(two.across == 2);
        REQUIRE(two.vouched());
        // The sample has the repeat three times over, and most reads say so.
        vector<string> reads = agreeing;
        for (size_t at = 32'000; at < 37'000; at += 1'000) {
            reads.push_back(at % 2'000 == 0 ? read_of(longer, at) : reverse_complement(read_of(longer, at)));
        }
        const OverlapReads tandem = ask(reads);
        REQUIRE(tandem.across == 2);
        REQUIRE(tandem.other_after == 5);
        REQUIRE(tandem.other_before == 5);
        REQUIRE(!tandem.vouched());
        // Reads of another copy that by an error have one 31-mer of what is after this one.
        string other = before + repeat + elsewhere;
        other.replace(before.size() + repeat.size() + 3'000, 31, after, 3'000, 31);
        const OverlapReads stray = ask({read_of(other, 30'000), read_of(other, 31'000)});
        REQUIRE(stray.across == 0);
        REQUIRE(stray.other_after == 2);
        REQUIRE(!stray.vouched());
    }
    SECTION("A contig gives the bases between two unitigs") {
        const UnitPaths paths = trace({{"a", strands[1]}, {"b", strands[0].substr(0, 70'000)},
                                       {"c", strands[0].substr(80'000)}}, {{"h", strands[0]}});
        REQUIRE(paths.declined.empty());
        REQUIRE(right_alleles(paths));
        REQUIRE(paths.alleles[0]->contigs == vector<string>{"b+", "h+", "c+"});
        REQUIRE(!paths.alleles[0]->one_piece);
        // Each stretch of the allele is where its source has it.
        size_t at = 0;
        for (const ScaffoldInterval& stretch : paths.alleles[0]->provenance) {
            REQUIRE(stretch.from == at);
            REQUIRE(stretch.from_contig);
            at = stretch.to;
        }
        REQUIRE(at == alleles[0].size());
    }
    SECTION("A contig joins a flank to the unitig that does not hold it") {
        // Unitig b starts 10 kb inside the unit, or unitig c stops as far from its end.
        const UnitPaths start = trace({{"a", strands[1]}, {"b", strands[0].substr(50'000)}},
                                      {{"h", strands[0].substr(0, 90'000)}});
        REQUIRE(start.declined.empty());
        REQUIRE(right_alleles(start));
        REQUIRE(start.alleles[0]->contigs == vector<string>{"h+", "b+"});
        REQUIRE(!start.alleles[0]->one_piece);
        const UnitPaths stop = trace({{"a", strands[1]}, {"c", strands[0].substr(0, 110'000)}},
                                     {{"h", strands[0].substr(60'000)}});
        REQUIRE(stop.declined.empty());
        REQUIRE(right_alleles(stop));
        REQUIRE(stop.alleles[0]->contigs == vector<string>{"c+", "h+"});
        REQUIRE(stop.alleles[0]->provenance.size() == 2);
        REQUIRE(stop.alleles[0]->provenance[1].from == 70'000);
        REQUIRE(stop.alleles[0]->provenance[1].to == alleles[0].size());
    }
    SECTION("Both strands go through the unitigs that they share") {
        // They differ before what they share and after it, and either way of going on is right.
        const string shared = sequences.make(30'000);
        const array<string, 2> starts{flanks_before[0] + left, flanks_before[1] + sequences.changed(left, 500)};
        const array<string, 2> stops{right + flanks_after[0], sequences.changed(right, 500) + flanks_after[1]};
        const auto joined = [&](int start, int stop) {
            return (starts[start] + shared + stops[stop]).substr(before.size(), left.size() + shared.size() + right.size());
        };
        vector<NamedBases> unitigs{{"s", shared}};
        vector<UnitigLink> links;
        for (int strand = 0; strand < 2; ++strand) {
            const string number = std::to_string(strand);
            unitigs.emplace_back("a" + number, starts[strand] + shared.substr(0, 10'000));
            unitigs.emplace_back("b" + number, reverse_complement(shared.substr(20'000) + stops[strand]));
            links.push_back({"a" + number, false, "s", false, 10'000});
            links.push_back({"s", false, "b" + number, true, 10'000});
        }
        const UnitPaths paths = trace(unitigs, {}, links);
        REQUIRE(paths.declined.empty());
        REQUIRE(paths.alleles[0]->contigs == vector<string>{"a0+", "s+", "b0-"});
        REQUIRE(paths.alleles[0]->bases == joined(0, 0));
        REQUIRE(paths.alleles[1]->bases == joined(1, 1));
        // Either way of going on being right, no read links what is before to what is after.
        REQUIRE((!paths.alleles[0]->one_piece && !paths.alleles[1]->one_piece));
        REQUIRE(paths.unused < 0.001);
    }
    SECTION("A copy of a repeat that reads were laid out from is not passed by") {
        // The way round it is linked too, and the copy has no 31-mer of its own.
        const string& own = strands[0];
        const vector<NamedBases> unitigs{{"a", strands[1]}, {"b", own.substr(0, 75'000)},
                                         {"r", own.substr(65'000, 30'000)}, {"c", own.substr(85'000)},
                                         {"copy", own.substr(65'000, 30'000)}};
        const vector<UnitigLink> links{{"b", false, "r", false, 10'000}, {"r", false, "c", false, 10'000},
                                       {"b", false, "c", false, 9'000}};
        const UnitPaths paths = trace(unitigs, {}, links);
        REQUIRE(right_alleles(paths));
        REQUIRE(paths.alleles[0]->contigs == vector<string>{"b+", "r+", "c+"});
    }
    SECTION("Reads of the flanks draw no path into them") {
        // The unitig that goes on along the flank is linked back to the unit's end.
        const string far = strands[0].substr(130'000);
        const vector<NamedBases> unitigs{{"a", strands[1]}, {"b", strands[0]}, {"f", far}};
        const UnitPaths paths = trace(unitigs, {}, {{"b", false, "f", false, 5'000}, {"f", false, "b", false, 5'000}},
                                      {20, 20, 500});
        REQUIRE(right_alleles(paths));
        REQUIRE(paths.unused < 0.001);
    }
    SECTION("With gaps the paths from each flank go as far as the unitigs do") {
        const UnitigGraph graph{{{"a", strands[1]}, {"b", strands[0].substr(0, 70'000)},
                                 {"c", reverse_complement(strands[0].substr(80'000))}}, {}, {20, 20, 20}, 5e-4};
        REQUIRE(trace_unit(graph, {}, guides, align_by_diagonals).declined == "one-path");
        const UnitPaths paths = trace_unit(graph, {}, guides, align_by_diagonals, {.gaps = true});
        REQUIRE(paths.declined.empty());
        REQUIRE(paths.gaps[1].empty());
        REQUIRE(paths.alleles[1]->bases == alleles[1]);
        REQUIRE(paths.gaps[0] == vector<size_t>{30'000});
        REQUIRE(paths.alleles[0]->bases == alleles[0].substr(0, 30'000) + alleles[0].substr(40'000));
    }
    SECTION("At the end of a chromosome a path starts at a unitig's end, without the flank") {
        // The chromosome starts 2 kb before the unit, or ends as far after it.
        const int side = GENERATE(0, 1);
        CAPTURE(side);
        const array<string, 2> whole = strands;
        for (int strand = 0; strand < 2; ++strand) {
            if (side == 0) {
                strands[strand] = whole[strand].substr(38'000);
                guides[strand].before = flanks_before[strand].substr(38'000);
                guides[strand].path_starts = true;
            } else {
                strands[strand] = whole[strand].substr(0, whole[strand].size() - 38'000);
                guides[strand].after = flanks_after[strand].substr(0, 2'000);
                guides[strand].path_ends = true;
            }
        }
        // Of strand 0, an inner unitig is linked on to the one that the strand starts in, or ends in.
        const size_t cut = side == 0 ? 37'000 : 75'000;
        const vector<NamedBases> unitigs{{"a", strands[1]}, {"b", strands[0].substr(0, cut)},
                                         {"c", strands[0].substr(cut - 10'000)}};
        const UnitPaths paths = trace(unitigs, {}, {{"b", false, "c", false, 10'000}}, {20, 20, 20});
        REQUIRE(paths.declined.empty());
        REQUIRE(right_alleles(paths));
        REQUIRE(paths.left_out == array<size_t, 2>{});
        for (int strand = 0; strand < 2; ++strand) {
            size_t at = 0;
            for (const ScaffoldInterval& stretch : paths.alleles[strand]->provenance) {
                REQUIRE(stretch.from == at);
                REQUIRE(stretch.source_to - stretch.source_from == (int64_t)(stretch.to - stretch.from));
                at = stretch.to;
            }
            REQUIRE(at == alleles[strand].size());
            REQUIRE(paths.alleles[strand]->contig_bases == at);
        }
        // A flank that is all repeat, which the unitig has more of, says no more than its own length.
        string telomere;
        while (telomere.size() < 3'000) {
            telomere += "CCCTAA";
        }
        array<ScaffoldGuide, 2> repeated = guides;
        vector<NamedBases> longer;
        for (int strand = 0; strand < 2; ++strand) {
            (side == 0 ? repeated[strand].before : repeated[strand].after) = telomere.substr(0, 1'200);
            longer.emplace_back(std::to_string(strand),
                                side == 0 ? telomere + strands[strand].substr(2'000)
                                          : strands[strand].substr(0, strands[strand].size() - 2'000) + telomere);
        }
        const UnitPaths ends = trace_unit(UnitigGraph{longer, {}, {20, 20}, 5e-4}, {}, repeated, align_by_diagonals);
        REQUIRE(ends.declined.empty());
        for (int strand = 0; strand < 2; ++strand) {
            REQUIRE(ends.alleles[strand]->bases.size() == alleles[strand].size() + telomere.size() - 1'200);
        }
        // A path has to end in the telomere, where that is known, and what the call fills in is not one.
        const UnitPathOptions known{.telomere = "TTAGGG"};
        const string inwards = side == 0 ? string("CCCTAA") : string("TTAGGG");
        REQUIRE(ends_in_telomere(side == 0 ? reverse_complement(telomere) : telomere, "TTAGGG") == (side == 0));
        auto ending = [&](int strand, const string& end) {
            const string& whole_one = strands[strand];
            return side == 0 ? end + whole_one.substr(2'000) : whole_one.substr(0, whole_one.size() - 2'000) + end;
        };
        string right, wrong_way;
        while (right.size() < 3'000) {
            right += inwards;
            wrong_way += side == 0 ? "TTAGGG" : "CCCTAA";
        }
        auto with_ends = [&](const string& first, const string& second, const UnitPathOptions& options) {
            return trace_unit(UnitigGraph{{{"0", ending(0, first)}, {"1", ending(1, second)}}, {}, {20, 20}, 5e-4},
                              {}, repeated, align_by_diagonals, options);
        };
        REQUIRE(with_ends(right, right, known).declined.empty());
        // Up to 5 kb of other bases may follow it.
        const string after = sequences.make(4'000), long_after = sequences.make(7'000);
        const string followed = side == 0 ? after + right : right + after;
        REQUIRE(with_ends(right, followed, known).declined.empty());
        const string too_far = side == 0 ? long_after + right : right + long_after;
        for (const string& bare : {string(), wrong_way, right.substr(0, 480), too_far}) {
            const UnitPaths refused = with_ends(right, bare, known);
            REQUIRE(refused.declined == "no-telomere");
            REQUIRE((!refused.alleles[0] && !refused.alleles[1]));
            REQUIRE(refused.bare_ends.size() == 1);
            REQUIRE(refused.bare_ends[0].strand == 1);
            REQUIRE(refused.bare_ends[0].side == side);
            REQUIRE(!refused.bare_ends[0].to_telomere);
            REQUIRE(refused.bare_ends[0].telomeres >= 1);
            // With the rule off it is taken.
            REQUIRE(with_ends(right, bare, {}).declined.empty());
        }
        // How far on the nearest unitig is that ends in one: t, which the path of strand 1 does not go on
        // to, since the overlap is short for t and t's other end is linked on to u, and round again.
        const string end = ending(0, right);
        const string tail = side == 0 ? end.substr(0, 30'000) : end.substr(end.size() - 30'000);
        vector<UnitigLink> onwards{{"1", false, "t", false, 5'000}, {"t", false, "u", false, 20'000},
                                   {"u", false, "t", false, 25'000}};
        if (side == 0) {
            for (UnitigLink& link : onwards) {
                std::swap(link.from, link.to);
            }
        }
        const UnitPaths short_of = trace_unit(
            UnitigGraph{{{"0", end}, {"1", ending(1, "")}, {"t", tail}, {"u", tail}}, onwards, {20, 20, 0, 0}, 5e-4},
            {}, repeated, align_by_diagonals, known);
        REQUIRE(short_of.declined == "no-telomere");
        REQUIRE(short_of.bare_ends.size() == 1);
        REQUIRE(short_of.bare_ends[0].to_telomere == 25'000);
        // Short flanks alone, as where a site has no call, are not the end of a chromosome.
        array<ScaffoldGuide, 2> broken = guides;
        for (ScaffoldGuide& guide : broken) {
            guide.path_starts = guide.path_ends = false;
        }
        const UnitigGraph both{{{"a", strands[1]}, {"b", strands[0]}}, {}, {20, 20}, 5e-4};
        REQUIRE(trace_unit(both, {}, broken, align_by_diagonals).declined == "nopath");
        // Nor is one strand alone that ends.
        broken = guides;
        (side == 0 ? broken[1].before : broken[1].after) = side == 0 ? flanks_before[1] : flanks_after[1];
        REQUIRE(trace_unit(both, {}, broken, align_by_diagonals).declined == "nopath");
        // Strand 0's unitig stops 12 kb inside the unit. What is called from there on is filled in.
        const string& own = strands[0];
        guides[0].called = alleles[0];
        const UnitPaths late = trace({{"a", strands[1]},
                                      {"b", side == 0 ? own.substr(14'000) : own.substr(0, own.size() - 14'000)}});
        REQUIRE(late.declined.empty());
        REQUIRE(right_alleles(late));
        REQUIRE(late.alleles[0]->fill_bases == 12'000);
        const vector<ScaffoldInterval>& stretches = late.alleles[0]->provenance;
        const ScaffoldInterval& fill = side == 0 ? stretches.front() : stretches.back();
        REQUIRE(!fill.from_contig);
        REQUIRE(fill.to - fill.from == 12'000);
        REQUIRE(late.alleles[1]->fill_bases == 0);
        // Called of it is far more than the unitigs hold. That is said, whether or not the allele's end is
        // on what is called.
        const string more = sequences.make(500'000);
        guides[0].called = side == 0 ? more + alleles[0] : alleles[0] + more;
        UnitPaths far = trace_unit(both, {}, guides, align_by_diagonals);
        REQUIRE(far.declined.empty());
        REQUIRE(far.left_out == array<size_t, 2>{500'000, 0});
        guides[0].called = more;
        far = trace_unit(both, {}, guides, align_by_diagonals);
        REQUIRE(far.declined.empty());
        REQUIRE(far.left_out == array<size_t, 2>{500'000 - alleles[0].size(), 0});
        REQUIRE(trace_unit(both, {}, guides, align_by_diagonals, {.short_arms = false}).declined == "short-arm");
    }
    SECTION("A circle of unitigs is no part of a path that does not reach it") {
        const string circle = sequences.make(30'000);
        const UnitPaths paths = trace({{"a", strands[1]}, {"b", strands[0]}, {"o", circle}, {"p", circle.substr(20'000) + circle.substr(0, 10'000)}},
                                      {}, {{"o", false, "p", false, 10'000}, {"p", false, "o", false, 10'000}});
        REQUIRE(right_alleles(paths));
        // They are listed, as no overlap joins them to the rest.
        REQUIRE(paths.apart == vector<pair<string, size_t>>{{"o", 30'000}, {"p", 20'000}});
        REQUIRE((paths.left_unitigs == 2 && paths.left_bases == 50'000));
        REQUIRE(paths.unused > 0.0);
    }
    SECTION("A flank that differs from its unitig right at the unit ends where the unit starts") {
        string unlike = strands[0];
        for (const size_t at : {39'980, 39'990, 39'999}) {
            unlike[at] = unlike[at] == 'A' ? 'C' : 'A';
        }
        const size_t stop = before.size() + alleles[0].size();
        unlike[stop + 5] = unlike[stop + 5] == 'A' ? 'C' : 'A';
        const UnitPaths paths = trace({{"a", strands[1]}, {"b", unlike}});
        REQUIRE(paths.declined.empty());
        REQUIRE(right_alleles(paths));
        // Also where the unitig has not all of its bases there.
        const string shorter = before.substr(0, 39'985) + before.substr(39'987) + alleles[0]
                               + after.substr(0, 9) + after.substr(12);
        REQUIRE(right_alleles(trace({{"a", strands[1]}, {"b", shorter}})));
    }
    SECTION("Without it a strand has no path of its own") {
        const UnitPaths paths = trace({{"a", strands[1]}, {"b", strands[0].substr(0, 70'000)},
                                       {"c", strands[0].substr(80'000)}});
        // Strand 0 can still take the unitig of strand 1, as the best there is.
        REQUIRE(paths.one_path);
        REQUIRE(trace({{"b", strands[0].substr(0, 70'000)}}).declined == "nopath");
        REQUIRE(trace({}).declined == "nopath");
    }
    SECTION("One path is declined where there is no other") {
        REQUIRE(trace({{"a", strands[0]}}).declined == "one-path");
        // Where a second haplotype is, each strand has its own, though both strands' flanks are nearer the first.
        const string second = flanks_before[0] + alleles[1] + flanks_after[0];
        REQUIRE(!trace({{"a", strands[0]}, {"b", second}}).one_path);
    }
    SECTION("Of two unitigs that would do about as well one is taken") {
        string rival = strands[0];
        rival[80'000] = rival[80'000] == 'A' ? 'C' : 'A';
        const UnitPaths paths = trace({{"a", strands[1]}, {"b", strands[0]}, {"c", rival}});
        REQUIRE(paths.declined.empty());
        REQUIRE(paths.alleles[1]->bases == alleles[1]);
        REQUIRE(paths.alleles[0]->bases.size() == alleles[0].size());
        REQUIRE(paths.unused > 0.0);
        // It is said that the other would do. Strand 0's path is one unitig, with a fit at each end.
        REQUIRE(paths.margin < 1.0);
        REQUIRE((paths.joins == 4 && paths.open_phase == 0 && paths.open_unitigs == 2));
        // Once with one less of the unitig that is taken, and once with one more of the other.
        using Kind = UnitPaths::OpenPair::Kind;
        const string taken = paths.alleles[0]->contigs[0] == "b+" ? "b" : "c";
        const string other = taken == "b" ? "c" : "b";
        for (const Kind kind : {Kind::fewer, Kind::more}) {
            const auto open = std::ranges::find_if(paths.open_pairs, [&](const UnitPaths::OpenPair& one) {
                return one.kind == kind && one.unitig == (kind == Kind::fewer ? taken : other);
            });
            REQUIRE(open != paths.open_pairs.end());
            REQUIRE(open->copies.size() == (kind == Kind::fewer ? 1 : 0));
            // Both ends of strand 0's path are other ones then.
            REQUIRE(open->joins.size() == 2);
            REQUIRE((open->joins[0].strand == 0 && !open->joins[0].after && open->joins[1].after));
        }
        REQUIRE((paths.proved && paths.least == paths.cost));
    }
    SECTION("A unitig unlike the flank it has to hold is taken, at a dear step") {
        const string unlike = sequences.changed(before, 100) + alleles[0] + after;
        const UnitPaths paths = trace({{"a", strands[1]}, {"b", unlike}});
        REQUIRE(paths.declined.empty());
        REQUIRE(right_alleles(paths));
        REQUIRE(paths.worst > 50.0);
    }
}

TEST_CASE("Paths cost the same wherever in good flanks the unit's bounds are", "[assembly_proposer][unit_path]") {
    Sequences sequences;
    // At its longest the unit still has the 100 kb of flank after it that a fit is over.
    const string base = sequences.make(470'000);
    const array<string, 2> strands{base, sequences.changed(base, 500)};
    // A copy of 30 kb that no path takes, from 60 to 90 kb after the first unit.
    const string copy = sequences.changed(strands[0].substr(290'000, 30'000), 200);
    // The unit is what is from 200 kb to 230 kb, and as much more after it.
    auto cost = [&](size_t more, bool with_copy) {
        array<ScaffoldGuide, 2> guides;
        for (int strand = 0; strand < 2; ++strand) {
            guides[strand] = ScaffoldGuide{strands[strand].substr(0, 200'000), sequences.make(1'000),
                                           strands[strand].substr(230'000 + more)};
        }
        vector<NamedBases> unitigs{{"a", strands[0]}, {"b", strands[1]}};
        vector<size_t> reads{400, 400};
        if (with_copy) {
            unitigs.push_back({"c", copy});
            reads.push_back(30);
        }
        const UnitPaths paths = trace_unit(UnitigGraph{unitigs, {}, reads, 5e-4}, {}, guides, align_by_diagonals);
        REQUIRE(paths.declined.empty());
        for (int strand = 0; strand < 2; ++strand) {
            REQUIRE(paths.alleles[strand]->bases == strands[strand].substr(200'000, 30'000 + more));
        }
        return paths.cost;
    };
    for (const size_t more : {10'000, 60'000, 120'000}) {
        INFO("more " << more << ": " << cost(more, false) << " from " << cost(0, false));
        REQUIRE(std::abs(cost(more, false) - cost(0, false)) < 0.01);
    }
    // What the longer unit leaves out is only ever charged to it.
    INFO("with the copy " << cost(0, true) << ", " << cost(120'000, true));
    REQUIRE(cost(120'000, true) >= cost(0, true) - 0.01);
}

TEST_CASE("Units assembled together have the cheapest paths of all of them together",
          "[assembly_proposer][unit_path]") {
    Sequences sequences;
    // Each unit has two strands that differ by one base in 500, between flanks of its own.
    struct Unit {
        array<string, 2> strands;
        array<string, 2> alleles;
        array<ScaffoldGuide, 2> guides;
    };
    auto unit_of = [&](const string& allele) {
        Unit unit;
        const string before = sequences.make(30'000), after = sequences.make(30'000);
        const array<string, 2> befores{before, sequences.changed(before, 500)};
        const array<string, 2> afters{after, sequences.changed(after, 500)};
        unit.alleles = {allele, sequences.changed(allele, 500)};
        for (int strand = 0; strand < 2; ++strand) {
            unit.strands[strand] = befores[strand] + unit.alleles[strand] + afters[strand];
            unit.guides[strand] = ScaffoldGuide{befores[strand], sequences.make(1'000), afters[strand]};
        }
        return unit;
    };
    auto right = [](const UnitPaths& paths, const Unit& unit) {
        return paths.declined.empty() && paths.alleles[0] && paths.alleles[1]
               && paths.alleles[0]->bases == unit.alleles[0] && paths.alleles[1]->bases == unit.alleles[1];
    };
    auto graph_of = [](const vector<NamedBases>& unitigs, const vector<UnitigLink>& links) {
        return UnitigGraph{unitigs, links, vector<size_t>(unitigs.size(), 20), 5e-4};
    };
    // The first strands of two units have the same 14 kb at two places, and each its own between.
    const string same = sequences.make(14'000);
    auto with_same = [&]() {
        return sequences.make(15'000) + same + sequences.make(25'000) + same + sequences.make(15'000);
    };
    const vector<Unit> units{unit_of(with_same()), unit_of(with_same()), unit_of(sequences.make(50'000))};
    // The pieces of each such strand, which overlap by the last 12 kb of the first copy and the first 12
    // of the second.
    auto pieces = [&](const Unit& unit, const string& name) {
        const string& strand = unit.strands[0];
        return vector<NamedBases>{{name + "0", strand.substr(0, 59'000)}, {name + "1", strand.substr(47'000, 49'000)},
                                  {name + "2", strand.substr(84'000)}};
    };
    vector<NamedBases> unitigs{{"a", units[0].strands[1]}, {"b", reverse_complement(units[1].strands[1])},
                               {"c0", units[2].strands[0]}, {"c1", units[2].strands[1]}};
    for (const auto& [unit, name] : {pair(0, "x"), pair(1, "y")}) {
        const vector<NamedBases> of_unit = pieces(units[unit], name);
        unitigs.insert(unitigs.end(), of_unit.begin(), of_unit.end());
    }
    const vector<UnitigLink> own{{"x0", false, "x1", false, 12'000}, {"x1", false, "x2", false, 12'000},
                                 {"y0", false, "y1", false, 12'000}, {"y1", false, "y2", false, 12'000}};
    // From one middle to the other, at 2 kb less than its own steps, which is a read.
    vector<UnitigLink> links = own;
    links.insert(links.end(), {{"x1", false, "y1", false, 10'000}, {"y1", false, "x1", false, 10'000},
                               {"x0", false, "y1", false, 10'000}, {"y1", false, "x2", false, 10'000},
                               {"y0", false, "x1", false, 10'000}, {"x1", false, "y2", false, 10'000}});
    const vector<array<ScaffoldGuide, 2>> two{units[0].guides, units[1].guides};
    SECTION("A unit does not go through another's unitig because it would be left out") {
        const vector<NamedBases> some = {unitigs[0], unitigs[1], unitigs[4], unitigs[5], unitigs[6],
                                         unitigs[7], unitigs[8], unitigs[9]};
        const UnitigGraph graph = graph_of(some, links);
        // Alone it does.
        const UnitPaths alone = trace_unit(graph, {}, units[0].guides, align_by_diagonals);
        REQUIRE((alone.alleles[0] && alone.alleles[0]->contigs.size() == 4));
        const PoolPaths pool = trace_units(graph, {}, two, align_by_diagonals);
        REQUIRE((pool.proved && pool.declined.empty() && pool.units.size() == 2));
        REQUIRE((right(pool.units[0], units[0]) && right(pool.units[1], units[1])));
        REQUIRE((pool.shared_unitigs == 0 && pool.open_unitigs == 0 && std::isinf(pool.margin)));
        for (const UnitPaths& paths : pool.units) {
            REQUIRE((paths.proved && paths.open_phase + paths.open_order + paths.open_unitigs + paths.open_shared == 0));
            REQUIRE((paths.unused < 0.001 && paths.left_unitigs == 0));
            REQUIRE((paths.alleles[0]->one_piece && paths.alleles[1]->one_piece));
        }
        double costs = 0.0;
        for (const UnitPaths& paths : pool.units) {
            REQUIRE(paths.cost == Approx(paths.least));
            costs += paths.cost;
        }
        REQUIRE(pool.cost == Approx(costs));
    }
    SECTION("Where the overlaps do not say which unit has which middle it is open for both") {
        for (UnitigLink& link : links) {
            link.overlap = 12'000;
        }
        const PoolPaths pool = trace_units(graph_of(unitigs, links), {}, {two[0], two[1], units[2].guides},
                                           align_by_diagonals);
        REQUIRE((pool.proved && pool.margin < 0.001));
        REQUIRE((pool.units[0].open_order > 0 && pool.units[1].open_order > 0));
        for (int unit = 0; unit < 2; ++unit) {
            const auto open = std::ranges::find(pool.units[unit].open_pairs, UnitPaths::OpenPair::Kind::order,
                                                &UnitPaths::OpenPair::kind);
            REQUIRE(open != pool.units[unit].open_pairs.end());
            REQUIRE(open->dearer == Approx(0.0).margin(0.001));
            // The strand goes into another middle and out of it.
            REQUIRE(open->joins.size() == 2);
        }
        // This is nothing to the third unit.
        REQUIRE(right(pool.units[2], units[2]));
        REQUIRE((pool.units[2].open_order == 0 && std::isinf(pool.units[2].margin)));
        REQUIRE((pool.units[2].alleles[0]->one_piece && pool.units[2].alleles[1]->one_piece));
    }
    SECTION("Where two units' paths pass the same two unitigs what is between is open") {
        // What they have the same is a unitig of its own at each place.
        vector<NamedBases> some = {unitigs[0], unitigs[1], {"p", same}, {"q", same.substr(0, 13'900)}};
        vector<UnitigLink> through;
        for (const auto& [unit, name] : {pair(0, string("x")), pair(1, string("y"))}) {
            const string& strand = units[unit].strands[0];
            some.insert(some.end(), {{name + "0", strand.substr(0, 50'000)}, {name + "1", strand.substr(54'000, 35'000)},
                                     {name + "2", strand.substr(92'900)}});
            through.insert(through.end(), {{name + "0", false, "p", false, 5'000}, {"p", false, name + "1", false, 5'000},
                                           {name + "1", false, "q", false, 5'000}, {"q", false, name + "2", false, 5'000}});
        }
        const PoolPaths pool = trace_units(graph_of(some, through), {}, two, align_by_diagonals);
        REQUIRE((pool.proved && pool.declined.empty() && pool.shared_unitigs == 2));
        for (int unit = 0; unit < 2; ++unit) {
            const UnitPaths& paths = pool.units[unit];
            REQUIRE((paths.open_shared == 1 && paths.open_shared_bases == 35'000));
            REQUIRE(paths.alleles[1]->bases == units[unit].alleles[1]);
            REQUIRE(paths.alleles[0]->bases.size() == units[unit].alleles[0].size());
            REQUIRE(!paths.alleles[0]->one_piece);
        }
    }
    SECTION("Three units have six paths, and one without any does not take the others'") {
        const UnitigGraph graph = graph_of(unitigs, links);
        vector<array<ScaffoldGuide, 2>> guides{two[0], units[2].guides, two[1]};
        const PoolPaths three = trace_units(graph, {}, guides, align_by_diagonals);
        REQUIRE((three.proved && three.declined.empty()));
        REQUIRE((right(three.units[0], units[0]) && right(three.units[1], units[2])
                 && right(three.units[2], units[1])));
        guides.insert(guides.begin() + 1, unit_of(sequences.make(5'000)).guides);
        const PoolPaths lacking = trace_units(graph, {}, guides, align_by_diagonals);
        REQUIRE((lacking.proved && lacking.declined.empty() && lacking.units.size() == 4));
        REQUIRE((lacking.units[1].declined == "nopath" && lacking.units[1].proved && !lacking.units[1].alleles[0]));
        REQUIRE((right(lacking.units[0], units[0]) && right(lacking.units[2], units[2])
                 && right(lacking.units[3], units[1])));
    }
    SECTION("Ends that the assembler links to nothing are joined by the reads of the units together") {
        const Unit other = unit_of(sequences.make(50'000));
        const vector<NamedBases> next{{"c0", units[2].strands[0].substr(0, 58'000)}, {"c1", units[2].strands[1]},
                                      {"c2", units[2].strands[0].substr(52'000)},
                                      {"d0", other.strands[0]}, {"d1", other.strands[1]}};
        const vector<array<ScaffoldGuide, 2>> guides{units[2].guides, other.guides};
        const PoolPaths without = trace_units(graph_of(next, {}), {}, guides, align_by_diagonals);
        REQUIRE(without.unlinked.empty());
        REQUIRE(!(without.declined.empty() && right(without.units[0], units[2])));
        const ReadSource reads = [&](const function<void(const string&)>& visit) {
            for (const Unit* unit : {&units[2], &other}) {
                for (const string& strand : unit->strands) {
                    for (size_t at = 0; at + 15'000 <= strand.size(); at += 1'000) {
                        visit(strand.substr(at, 15'000));
                    }
                }
            }
        };
        const PoolPaths pool = trace_units(graph_of(next, {}), {}, guides, align_by_diagonals,
                                           {.joining_reads = reads});
        REQUIRE((pool.proved && pool.declined.empty()));
        REQUIRE((right(pool.units[0], units[2]) && right(pool.units[1], other)));
        REQUIRE(pool.unlinked.size() == 1);
        REQUIRE(pool.unlinked[0].reads.vouched());
    }
    SECTION("A unitig that no path takes costs only the share of it that is the units'") {
        vector<NamedBases> more = unitigs;
        more.emplace_back("elsewhere", sequences.make(40'000));
        UnitigGraph graph = graph_of(more, links);
        const vector<array<ScaffoldGuide, 2>> guides{two[0], two[1], units[2].guides};
        const double all = trace_units(graph, {}, guides, align_by_diagonals).cost;
        graph.share = vector<double>(more.size(), 1.0);
        graph.share.back() = 0.25;
        const double some = trace_units(graph, {}, guides, align_by_diagonals).cost;
        graph.share.back() = 0.0;
        const double none = trace_units(graph, {}, guides, align_by_diagonals).cost;
        REQUIRE(all - none > 20.0);
        REQUIRE(some - none == Approx((all - none) / 4.0));
    }
    SECTION("One unit has the paths that it has alone") {
        const UnitigGraph graph = graph_of(unitigs, links);
        for (const Unit& unit : units) {
            const UnitPaths alone = trace_unit(graph, {}, unit.guides, align_by_diagonals);
            const PoolPaths pool = trace_units(graph, {}, {unit.guides}, align_by_diagonals);
            REQUIRE(pool.units.size() == 1);
            const UnitPaths& paths = pool.units[0];
            REQUIRE((paths.declined == alone.declined && paths.cost == alone.cost && paths.margin == alone.margin
                     && paths.unused == alone.unused && paths.left_unitigs == alone.left_unitigs));
            for (int strand = 0; strand < 2; ++strand) {
                REQUIRE(paths.alleles[strand]->bases == alone.alleles[strand]->bases);
            }
        }
    }
    SECTION("Units that would need a unitig more than twice have paths alone and not together") {
        const UnitigGraph graph = graph_of({{"one", units[2].strands[0]}}, {});
        REQUIRE(trace_unit(graph, {}, units[2].guides, align_by_diagonals).one_path);
        const PoolPaths pool = trace_units(graph, {}, {units[2].guides, units[2].guides}, align_by_diagonals);
        REQUIRE((pool.proved && pool.declined == "crowded"));
        for (const UnitPaths& paths : pool.units) {
            REQUIRE((paths.declined == "crowded" && !paths.alleles[0] && !paths.alleles[1]));
        }
        REQUIRE(trace_units(graph_of({}, {}), {}, two, align_by_diagonals).declined == "nopath");
    }
}

TEST_CASE("Long runs of one base take the length called on the strand the allele is of there",
          "[assembly_proposer][unit_path]") {
    // The called strands differ in a base before the run and in one after it.
    auto spelled = [](const string& first, size_t length, const string& last) {
        return "GCT" + first + "CGTC" + string(length, 'A') + "GTCG" + last + "TCGC";
    };
    auto aligned = [](size_t called, size_t assembled, bool first, bool last) {
        // Gaps in the run are at its start.
        vector<AlignmentRun> runs{{AlignmentOp::Match, 3},
                                  {first ? AlignmentOp::Match : AlignmentOp::Mismatch, 1},
                                  {AlignmentOp::Match, 4}};
        if (called != assembled) {
            runs.push_back({called > assembled ? AlignmentOp::Deletion : AlignmentOp::Insertion,
                            called > assembled ? called - assembled : assembled - called});
        }
        runs.push_back({AlignmentOp::Match, std::min(called, assembled) + 4});
        runs.push_back({last ? AlignmentOp::Match : AlignmentOp::Mismatch, 1});
        runs.push_back({AlignmentOp::Match, 4});
        return runs;
    };
    RunLengthCounts counts;
    SECTION("Where the two agree, theirs") {
        REQUIRE(keep_called_run_lengths(spelled("C", 10, "G"), {spelled("C", 12, "T"), spelled("G", 12, "G")},
                                        {aligned(12, 10, true, false), aligned(12, 10, false, true)}, 9, counts)
                == spelled("C", 12, "G"));
        REQUIRE(counts.taken == 1);
        // Places in the allele before the run, in it, right after it, and at the end move with it.
        const string allele = spelled("C", 10, "G");
        const size_t run = allele.find(string(10, 'A'));
        vector<size_t> places{0, run, run + 4, run + 10, allele.size()};
        const string kept = keep_called_run_lengths(allele, {spelled("C", 12, "T"), spelled("G", 12, "G")},
                                                    {aligned(12, 10, true, false), aligned(12, 10, false, true)}, 9,
                                                    counts, &places);
        REQUIRE(places == vector<size_t>{0, run, run + 4, run + 12, kept.size()});
    }
    SECTION("Where they do not, that of the one the allele is of on both sides") {
        const array<string, 2> called{spelled("C", 12, "T"), spelled("G", 9, "G")};
        REQUIRE(keep_called_run_lengths(spelled("G", 10, "G"), called,
                                        {aligned(12, 10, false, false), aligned(9, 10, true, true)}, 9, counts)
                == spelled("G", 9, "G"));
        REQUIRE(counts.taken == 1);
        REQUIRE(keep_called_run_lengths(spelled("C", 12, "T"), called,
                                        {aligned(12, 12, true, true), aligned(9, 12, false, false)}, 9, counts)
                == spelled("C", 12, "T"));
        REQUIRE(counts.same == 1);
    }
    SECTION("As assembled where the sides do not agree, or nothing is called there") {
        const array<string, 2> called{spelled("C", 12, "T"), spelled("G", 9, "G")};
        const string crossed = spelled("C", 10, "G");
        REQUIRE(keep_called_run_lengths(crossed, called, {aligned(12, 10, true, false), aligned(9, 10, false, true)},
                                        9, counts) == crossed);
        const string none(crossed.size(), 'N');
        const vector<AlignmentRun> unlike{{AlignmentOp::Mismatch, crossed.size()}};
        REQUIRE(keep_called_run_lengths(crossed, {none, none}, {unlike, unlike}, 9, counts) == crossed);
        REQUIRE(counts.left == 2);
    }
    SECTION("A shorter run stays as assembled") {
        REQUIRE(keep_called_run_lengths(spelled("C", 6, "G"), {spelled("C", 8, "G"), spelled("C", 8, "G")},
                                        {aligned(8, 6, true, true), aligned(8, 6, true, true)}, 9, counts)
                == spelled("C", 6, "G"));
        REQUIRE(counts.same + counts.taken + counts.left == 0);
    }
}

TEST_CASE("A unitig's tail of one read alone is left off where reads join what is before it to another",
          "[assembly_proposer][unit_path][unit_tails]") {
    Sequences sequences;
    // The strands differ before 60,000 and are the same after it, where they have one unitig, `y`. That of
    // strand 1 is linked to it. That of strand 0 goes on past 72,000 for 8,000 bases of a chimeric read.
    const string before = sequences.make(60'000), y = sequences.make(60'000), junk = sequences.make(8'000);
    const array<string, 2> strands{before + y, sequences.changed(before, 100) + y};
    const string x = strands[0].substr(0, 72'000) + junk, z = strands[1].substr(0, 68'000);
    array<ScaffoldGuide, 2> guides;
    for (int strand = 0; strand < 2; ++strand) {
        guides[strand] = ScaffoldGuide{strands[strand].substr(0, 40'000), sequences.make(1'000),
                                       strands[strand].substr(80'000)};
    }
    auto graph_of = [&](bool x_reversed, bool y_reversed) {
        UnitigGraph graph{.unitigs = {{"x", x_reversed ? reverse_complement(x) : x},
                                      {"y", y_reversed ? reverse_complement(y) : y}, {"z", z}},
                          .links = {{.from = "z", .to = "y", .to_reverse = y_reversed, .overlap = 8'000}},
                          .reads = {20, 20, 20}, .read_starts = 5e-4, .lone = {{0, 9'000}, {0, 0}, {0, 0}}};
        if (x_reversed) {
            graph.lone[0] = {9'000, 0};
        }
        return graph;
    };
    // Reads of 15,000 bases, so many bases apart on each strand, every other one reversed, and one that the
    // tail is of. With `held`, another read has all but the last 500 bases of it.
    auto reads_of = [&](array<size_t, 2> apart, bool held) {
        vector<string> reads{x.substr(65'000)};
        if (held) {
            reads.push_back(x.substr(64'500, 15'000));
        }
        for (int strand = 0; strand < 2; ++strand) {
            for (size_t at = 0; at + 15'000 <= strands[strand].size(); at += apart[strand]) {
                const string read = strands[strand].substr(at, 15'000);
                reads.push_back(reads.size() % 2 == 0 ? read : reverse_complement(read));
            }
        }
        return ReadSource([reads](const function<void(const string&)>& visit) {
            for (const string& read : reads) {
                visit(read);
            }
        });
    };
    auto without = [&](const UnitigGraph& graph, const ReadSource& reads) {
        return without_tails(graph, align_by_diagonals, align_by_diagonals, {.joining_reads = reads});
    };
    auto right = [&](const UnitigGraph& graph, const ReadSource& reads) {
        const UnitPaths paths = trace_unit(graph, {}, guides, align_by_diagonals, {.joining_reads = reads});
        return paths.declined.empty() && paths.alleles[0] && paths.alleles[1]
               && paths.alleles[0]->bases == strands[0].substr(40'000, 40'000)
               && paths.alleles[1]->bases == strands[1].substr(40'000, 40'000);
    };
    // Whether nothing of the graph has changed.
    auto as_it_was = [&](const WithoutTails& found) {
        return found.graph.unitigs == graph_of(false, false).unitigs && found.graph.tail_joins.empty();
    };

    SECTION("It is left off, whichever way round the unitigs are, and the strand's path goes on") {
        const ReadSource reads = reads_of({1'000, 3'000}, false);
        for (const auto& [x_reversed, y_reversed] : {pair(false, false), pair(true, false), pair(false, true),
                                                     pair(true, true)}) {
            const UnitigGraph graph = graph_of(x_reversed, y_reversed);
            INFO("x reversed " << x_reversed << ", y reversed " << y_reversed);
            REQUIRE(!right(graph, reads));
            const WithoutTails found = without(graph, reads);
            INFO(tail_lines(found, "unit"));
            REQUIRE((found.looked_at == 1 && found.tails == 1 && found.alone == 0 && found.stopped.empty()));
            REQUIRE(found.overlaps.size() == 1);
            const TailOverlap& overlap = found.overlaps[0];
            REQUIRE(overlap.from == (x_reversed ? "x-" : "x+"));
            REQUIRE(overlap.to == (y_reversed ? "y-" : "y+"));
            // A base or two of the tail can be the strand's by chance.
            REQUIRE((overlap.bases >= 12'000 && overlap.bases < 12'020));
            REQUIRE((overlap.differences == 0 && overlap.to_tail == 0 && overlap.other_lengths == 0));
            REQUIRE(overlap.rivals.size() == 1);
            REQUIRE(overlap.rivals[0].join >= TAIL_READS);
            REQUIRE(overlap.taken());
            REQUIRE(found.graph.tail_joins.size() == 1);
            REQUIRE(found.graph.unitigs[0].second.size() == x.size() - overlap.from_tail);
            REQUIRE(found.graph.cut[0] == array<size_t, 2>{x_reversed ? overlap.from_tail : 0,
                                                           x_reversed ? 0 : overlap.from_tail});
            REQUIRE((found.graph.unitigs[1] == graph.unitigs[1] && found.graph.unitigs[2] == graph.unitigs[2]));
            REQUIRE(right(found.graph, reads));
        }
    }
    SECTION("It is left off only in a graph of its own where reads do not say that they go across the overlap") {
        // Here the other strand has more reads, and those come to the same unitig.
        const WithoutTails found = without(graph_of(false, false), reads_of({2'000, 1'000}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 1);
        REQUIRE(found.overlaps[0].rivals[0].join < found.overlaps[0].rivals[0].link);
        REQUIRE((!found.overlaps[0].taken() && found.overlaps[0].open() && found.open == 1));
        REQUIRE((as_it_was(found) && found.with_open.size() == 1));
        REQUIRE(!right(found.graph, reads_of({2'000, 1'000}, false)));
        REQUIRE(right(without_tails(graph_of(false, false), found.with_open[0]), reads_of({2'000, 1'000}, false)));
    }
    SECTION("Nothing changes where the ends overlap by another length as well") {
        TailOverlap overlap{.bases = 12'000, .across = {9, 9}, .rivals = {{.join = 9}}};
        for (const bool spanned : {false, true}) {
            overlap.reads = {.tested = spanned, .across = spanned ? size_t(2) : 0};
            overlap.other_lengths = 0;
            overlap.partners = 2;
            REQUIRE((overlap.taken() == spanned && overlap.open() == !spanned));
            overlap.other_lengths = 1;
            REQUIRE((!overlap.taken() && !overlap.open()));
            overlap.other_lengths = 0;
            overlap.partners = 3;
            REQUIRE((!overlap.taken() && !overlap.open()));
        }
        // From 60,000 to 76,000 there are only copies of 2,000 bases. One unitig has them to 74,000, and the
        // other from 62,000.
        const string copy = sequences.make(2'000);
        string copies;
        for (int i = 0; i < 10; ++i) {
            copies += copy;
        }
        UnitigGraph graph = graph_of(false, false);
        graph.links.clear();
        graph.unitigs[0].second = before + copies.substr(0, 14'000) + junk;
        graph.unitigs[1].second = copies.substr(0, 14'000) + y;
        const string strand = before + copies.substr(0, 16'000) + y;
        const ReadSource reads = [&](const function<void(const string&)>& visit) {
            visit(graph.unitigs[0].second.substr(67'000));
            for (size_t at = 0; at + 15'000 <= strand.size(); at += 1'000) {
                visit(strand.substr(at, 15'000));
            }
        };
        const WithoutTails found = without(graph, reads);
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 1);
        REQUIRE(found.overlaps[0].other_lengths > 0);
        REQUIRE((found.graph.tail_joins.empty() && found.graph.unitigs == graph.unitigs));
        REQUIRE(tail_lines(found, "unit").find(": left, ambiguous\n") != string::npos);
    }
    SECTION("Nothing changes where an end overlaps more unitigs than there are strands") {
        // Two more unitigs start as `y` does and then go on otherwise.
        UnitigGraph graph = graph_of(false, false);
        for (const string name : {"y2", "y3"}) {
            graph.unitigs.emplace_back(name, y.substr(0, 20'000) + sequences.make(40'000));
            graph.reads.push_back(20);
            graph.lone.push_back({0, 0});
        }
        const WithoutTails found = without(graph, reads_of({1'000, 3'000}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 3);
        for (const TailOverlap& overlap : found.overlaps) {
            REQUIRE((overlap.partners == 3 && overlap.other_lengths == 0 && !overlap.taken()));
        }
        REQUIRE((found.graph.unitigs == graph.unitigs && found.graph.tail_joins.empty()));
    }
    SECTION("Nor where the other unitig's end does, whichever of them have tails or links") {
        // Two more unitigs end as `x` does without its tail, and the assembler does not link them.
        UnitigGraph graph = graph_of(false, false);
        for (const string name : {"x2", "x3"}) {
            graph.unitigs.emplace_back(name, sequences.make(40'000) + y.substr(0, 9'000));
            graph.reads.push_back(20);
            graph.lone.push_back({0, 0});
        }
        const WithoutTails found = without(graph, reads_of({1'000, 3'000}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 1);
        REQUIRE((found.overlaps[0].partners == 4 && !found.overlaps[0].taken()));
        REQUIRE((found.graph.unitigs == graph.unitigs && found.graph.tail_joins.empty()));
    }
    SECTION("A unitig that another at the same end goes on with is not one more way on") {
        // It is of the same strand, from before the end of `x` to after the start of `y`.
        UnitigGraph graph = graph_of(false, false);
        graph.unitigs.emplace_back("w", strands[0].substr(50'000, 40'000));
        graph.reads.push_back(20);
        graph.lone.push_back({0, 0});
        const WithoutTails found = without(graph, reads_of({1'000, 3'000}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 2);
        for (const TailOverlap& overlap : found.overlaps) {
            REQUIRE(overlap.partners <= 2);
            REQUIRE((overlap.to != "y+" || overlap.borne_out()));
        }
    }
    SECTION("Joins that reads leave open are made together, but for those at one end") {
        // The start of another unitig is like that of `y`, and elsewhere another end has a tail.
        UnitigGraph graph = graph_of(false, false);
        const string far = sequences.make(120'000), far_junk = sequences.make(8'000);
        graph.links.clear();
        graph.unitigs[2].second = y.substr(0, 20'000) + sequences.make(40'000);
        graph.unitigs.emplace_back("far1", far.substr(0, 78'000) + far_junk);
        graph.unitigs.emplace_back("far2", far.substr(60'000));
        graph.reads.insert(graph.reads.end(), {20, 20});
        graph.lone.insert(graph.lone.end(), {{0, 9'000}, {0, 0}});
        const ReadSource reads = [&](const function<void(const string&)>& visit) {
            reads_of({1'000, 3'000}, false)(visit);
            visit(graph.unitigs[3].second.substr(71'000));
            for (size_t at = 0; at + 15'000 <= far.size(); at += 1'000) {
                visit(far.substr(at, 15'000));
            }
        };
        const WithoutTails found = without(graph, reads);
        INFO(tail_lines(found, "unit"));
        REQUIRE((found.overlaps.size() == 3 && found.open == 3 && found.graph.tail_joins.empty()));
        REQUIRE(found.with_open.size() == 2);
        set<string> after_x;
        for (const TailJoins& joins : found.with_open) {
            const UnitigGraph with = without_tails(graph, joins);
            REQUIRE(with.tail_joins.size() == 2);
            REQUIRE(with.unitigs[0].second.size() < graph.unitigs[0].second.size());
            REQUIRE(with.unitigs[3].second.size() < graph.unitigs[3].second.size());
            for (const UnitigGraph::TailJoin& join : with.tail_joins) {
                REQUIRE((join.link.from == "x" || (join.link.from == "far1" && join.link.to == "far2")));
                if (join.link.from == "x") {
                    after_x.insert(join.link.to);
                }
            }
        }
        REQUIRE(after_x == set<string>{"y", "z"});
    }
    SECTION("A join that reads leave open is not tried where one that they go across is at the same end") {
        // `z` starts as `y` does, and then goes on otherwise.
        UnitigGraph graph = graph_of(false, false);
        graph.links.clear();
        const string tip = y.substr(0, 12'000), other = sequences.make(48'000);
        graph.unitigs[2].second = tip + other;
        // Reads go on along both, and most along `y`.
        const ReadSource reads = [&](const function<void(const string&)>& visit) {
            reads_of({500, 500}, false)(visit);
            const string strand = before + graph.unitigs[2].second;
            for (size_t at = 46'000; at <= 70'000; at += 1'000) {
                visit(strand.substr(at, 15'000));
            }
        };
        const WithoutTails found = without(graph, reads);
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 2);
        const auto to_z = std::ranges::find(found.overlaps, string("z+"), &TailOverlap::to);
        REQUIRE(to_z != found.overlaps.end());
        REQUIRE((to_z->open() && to_z->kept_out && to_z->reads.across >= 2));
        REQUIRE((found.open == 0 && found.with_open.empty() && found.graph.tail_joins.size() == 1));
        REQUIRE(found.graph.tail_joins[0].link.to == "y");
        REQUIRE(tail_lines(found, "unit").find(": not tried, as a join that is taken is at the same end\n") != string::npos);
    }
    SECTION("A read is not charged for where it goes on past a unitig's end") {
        // `x` starts at 40,000, and most of the reads, of 50,000 bases, before that, where `z` goes on.
        UnitigGraph graph = graph_of(false, false);
        graph.unitigs[0].second = x.substr(40'000);
        graph.lone[0][1] = 9'000;
        const ReadSource reads = [&](const function<void(const string&)>& visit) {
            visit(x.substr(65'000));
            for (const string& strand : strands) {
                for (size_t at = 10'000; at < 38'000; at += 4'000) {
                    visit(strand.substr(at, 50'000));
                }
            }
        };
        const WithoutTails found = without(graph, reads);
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 1);
        REQUIRE((found.overlaps[0].across[0] >= TAIL_READS && found.overlaps[0].across[1] >= TAIL_READS));
        REQUIRE(found.overlaps[0].borne_out());
    }
    SECTION("Nothing changes where hardly any reads fit the two joined better than the link that is there") {
        const WithoutTails found = without(graph_of(false, false), reads_of({3'000, 1'000}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 1);
        REQUIRE((found.overlaps[0].across[0] >= TAIL_READS && found.overlaps[0].across[1] >= TAIL_READS));
        REQUIRE(found.overlaps[0].rivals[0].join < TAIL_READS);
        REQUIRE(!found.overlaps[0].taken());
        REQUIRE(as_it_was(found));
        REQUIRE(tail_lines(found, "unit").find(": left\n") != string::npos);
    }
    SECTION("The other strand's reads are not for the join where they start before its unitig does") {
        // That one starts at 55,000, and the strand's reads go on past the join's other unitig as well.
        UnitigGraph graph = graph_of(false, false);
        graph.unitigs[2].second = z.substr(55'000);
        const WithoutTails found = without(graph, reads_of({7'000, 250}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 1);
        REQUIRE(found.overlaps[0].rivals.size() == 1);
        REQUIRE(found.overlaps[0].rivals[0].join < TAIL_READS);
        REQUIRE(found.overlaps[0].rivals[0].link > TAIL_READS);
        REQUIRE((found.graph.unitigs == graph.unitigs && found.graph.tail_joins.empty()));
    }
    SECTION("Where no link is at the other unitig, reads have to go across all of the overlap") {
        UnitigGraph graph = graph_of(false, false);
        graph.links.clear();
        WithoutTails found = without(graph, reads_of({500, 500}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 1);
        REQUIRE((found.overlaps[0].rivals.empty() && found.overlaps[0].reads.across >= 2));
        REQUIRE(found.overlaps[0].taken());
        // Two copies of a repeat, each with reads of its own beside it: what one read holds after the first is
        // right, and the second is elsewhere.
        const string second = sequences.make(40'000) + y;
        graph.unitigs.pop_back();
        graph.reads.pop_back();
        graph.lone.pop_back();
        const ReadSource reads = [&](const function<void(const string&)>& visit) {
            visit(x.substr(65'000));
            for (const string& strand : {x.substr(0, 72'000), second}) {
                for (size_t at = 0; at + 15'000 <= strand.size(); at += 500) {
                    visit(strand.substr(at, 15'000));
                }
            }
        };
        found = without(graph, reads);
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 1);
        REQUIRE((found.overlaps[0].across[0] >= TAIL_READS && found.overlaps[0].across[1] >= TAIL_READS));
        // Reads that are long enough to go across all go another way.
        REQUIRE((found.overlaps[0].reads.across == 0 && found.overlaps[0].reads.refuted()));
        REQUIRE((found.overlaps[0].borne_out() && !found.overlaps[0].open() && found.with_open.empty() && found.open == 0));
        REQUIRE(tail_lines(found, "unit").find(": left, as reads go another way\n") != string::npos);
        REQUIRE((found.graph.unitigs == graph.unitigs && found.graph.tail_joins.empty()));
    }
    SECTION("Nothing changes where too few reads are at an end of the overlap") {
        const WithoutTails found = without(graph_of(false, false), reads_of({7'000, 7'000}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE(found.overlaps.size() == 1);
        REQUIRE(found.overlaps[0].across[0] < TAIL_READS);
        REQUIRE(as_it_was(found));
    }
    SECTION("An end is looked at where the tail is longer than the layout says, or the overlap longer than a tip") {
        // The layout has the second read to 2,000 bases from the end, and it aligns to 8,000 from it.
        UnitigGraph graph = graph_of(false, false);
        graph.lone[0][1] = 2'000;
        WithoutTails found = without(graph, reads_of({1'000, 3'000}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE((found.near == 1 && found.tails == 1 && found.overlaps.size() == 1 && found.overlaps[0].taken()));
        // `y` overlaps it from 27,000 on, and lacks 3 bases that are there at 50,000. The tip without the tail,
        // from 52,000 on, is like it, and that with what the layout has one read at, from 48,000 on, is not.
        graph.lone[0][1] = 12'000;
        graph.links.clear();
        graph.unitigs[1].second = before.substr(27'000, 23'000) + before.substr(50'003) + y;
        found = without(graph, reads_of({1'000, 3'000}, false));
        INFO(tail_lines(found, "unit"));
        REQUIRE((found.near == 1 && found.tails == 1 && found.overlaps.size() == 1));
    }
    SECTION("An end that a second read holds has no tail") {
        const WithoutTails found = without(graph_of(false, false), reads_of({1'000, 3'000}, true));
        REQUIRE((found.looked_at == 1 && found.tails == 0 && found.overlaps.empty()));
        REQUIRE(as_it_was(found));
    }
    SECTION("A tail that is like the inside of another unitig is one, and an overlap that it is a part of is not") {
        // The chimeric read goes on for 30,000 bases that are of the inside of an unrelated unitig, either way
        // round. Were 30,000 before them of it too, they would be no tail.
        const string other = sequences.make(90'000), piece = other.substr(40'000, 30'000);
        for (const bool reversed : {false, true}) {
            const string tail = reversed ? reverse_complement(piece) : piece;
            UnitigGraph graph = graph_of(false, false);
            graph.unitigs[0].second = strands[0].substr(0, 72'000) + tail;
            graph.lone[0][1] = 31'000;
            graph.unitigs.emplace_back("other", other);
            graph.reads.push_back(20);
            graph.lone.push_back({0, 0});
            const ReadSource reads = [&](const function<void(const string&)>& visit) {
                visit(graph.unitigs[0].second.substr(65'000));
                reads_of({1'000, 3'000}, false)([&, at = 0](const string& read) mutable {
                    if (at++ > 0) {
                        visit(read);
                    }
                });
            };
            WithoutTails found = without(graph, reads);
            INFO(tail_lines(found, "unit"));
            REQUIRE((found.near == 1 && found.tails == 1 && found.overlaps.size() == 1));
            REQUIRE((found.overlaps[0].to == "y+" && found.overlaps[0].taken()));
            REQUIRE(found.graph.unitigs[0].second.size() <= 72'020);
            graph.unitigs[3].second = other.substr(0, 20'000) + graph.unitigs[0].second.substr(42'000) + other.substr(70'000);
            found = without(graph, reads);
            INFO(tail_lines(found, "unit"));
            REQUIRE((found.tails == 0 && found.overlaps.empty() && found.graph.unitigs == graph.unitigs));
        }
    }
    SECTION("The reads are not looked at where the end overlaps nothing without a tail, or something with any") {
        size_t looked = 0;
        const ReadSource reads = [&](const function<void(const string&)>&) { ++looked; };
        UnitigGraph nothing = graph_of(false, false);
        nothing.unitigs[1].second = nothing.unitigs[2].second = sequences.make(60'000);
        UnitigGraph something = graph_of(false, false);
        something.unitigs[1].second = x.substr(18'000) + sequences.make(40'000);
        for (const UnitigGraph& graph : {nothing, something}) {
            const WithoutTails found = without(graph, reads);
            INFO(tail_lines(found, "unit"));
            REQUIRE((found.looked_at == 1 && found.near == 0 && found.tails == 0 && looked == 0));
            REQUIRE((found.graph.unitigs == graph.unitigs && found.graph.tail_joins.empty()));
        }
        REQUIRE(without(graph_of(false, false), reads).near == 1);
        REQUIRE(looked > 0);
    }
    SECTION("The reads can be aligned a few at a time, and it is looked for once for all that have paths there") {
        size_t most = 0, times = 0;
        const PathAligner align = [&](const vector<NamedBases>& queries, const vector<NamedBases>& targets) {
            size_t bases = 0;
            for (const auto& [_, query] : queries) {
                bases += query.size();
            }
            most = std::max(most, bases);
            ++times;
            return align_by_diagonals(queries, targets);
        };
        const ReadSource reads = reads_of({1'000, 3'000}, false);
        const WithoutTails all = without_tails(graph_of(false, false), align_by_diagonals, align, {.joining_reads = reads});
        REQUIRE((times == 2 && most > 200'000));
        most = times = 0;
        const WithoutTails few = without_tails(graph_of(false, false), align_by_diagonals, align,
                                               {.joining_reads = reads, .reads_at_once = 50'000});
        // Each is there both ways round.
        REQUIRE((times > 4 && most <= 100'000));
        REQUIRE(tail_lines(few, "unit") == tail_lines(all, "unit"));
        REQUIRE((few.overlaps[0].taken() && few.graph.unitigs == all.graph.unitigs));
        // The first that looks fails, and has the graph as it is. The next looks again, and the others do not.
        TrimmedGraph trimmed;
        UnitigGraph whole = graph_of(false, false);
        size_t made = 0;
        const auto make = [&]() { return ++made == 1 ? optional<TailGraphs>() : optional<TailGraphs>(all); };
        whole.share = {1.0, 0.5, 0.0};
        UnitigGraph one = trimmed.of(whole, make).graph;
        REQUIRE((made == 1 && one.unitigs == whole.unitigs && one.share == whole.share));
        one = trimmed.of(whole, make).graph;
        REQUIRE((made == 2 && one.unitigs == all.graph.unitigs && one.share == whole.share));
        whole.share = {0.0, 1.0, 1.0};
        one = trimmed.of(whole, make).graph;
        REQUIRE((made == 2 && one.unitigs == all.graph.unitigs && one.share == whole.share));
    }
    SECTION("Nothing is looked at without reads, or without what the layout says") {
        const ReadSource reads = reads_of({1'000, 3'000}, false);
        REQUIRE(without(graph_of(false, false), ReadSource()).looked_at == 0);
        UnitigGraph unknown = graph_of(false, false);
        unknown.lone.clear();
        const WithoutTails found = without(unknown, reads);
        REQUIRE((found.looked_at == 0 && tail_lines(found, "unit").empty()));
        REQUIRE(as_it_was(found));
    }
}

TEST_CASE("The sets of joins that go together are the largest ones, unless they are too many",
          "[assembly_proposer][unit_path][unit_tails]") {
    using Sets = vector<vector<size_t>>;
    const auto sets = [](size_t joins, size_t at_an_end) {
        return sets_of_joins(joins, [=](size_t i, size_t j) { return i / at_an_end == j / at_an_end; });
    };
    REQUIRE(sets(0, 2) == Sets{});
    REQUIRE(sets(3, 1) == Sets{{0, 1, 2}});
    REQUIRE(sets(3, 2) == Sets{{0, 2}, {1, 2}});
    // Four ends with two ways on each are as many sets as are looked at, and five are too many.
    REQUIRE(sets(8, 2)->size() == MOST_OPEN_SETS);
    REQUIRE(!sets(10, 2));
    REQUIRE(sets(40, 1)->size() == 1);
}

TEST_CASE("The units of a pool keep the paths they chose unless they then take a unitig more than twice",
          "[assembly_proposer][unit_path][unit_tails]") {
    using Times = map<string, size_t>;
    string lines;
    const auto keeping = [&](const vector<Times>& without, const vector<optional<Times>>& chosen) {
        lines.clear();
        return keeping_choices(without, chosen, [&](const string& name, const vector<size_t>& back) {
            lines += name + ':';
            for (const size_t u : back) {
                lines += ' ' + std::to_string(u);
            }
            lines += ';';
        });
    };
    const vector<Times> without{{{"a", 2}}, {{"b", 1}, {"c", 1}}, {{"d", 2}}};
    REQUIRE(keeping(without, {nullopt, nullopt, nullopt}) == vector<char>{0, 0, 0});
    REQUIRE(keeping(without, {Times{{"a", 1}, {"b", 1}}, nullopt, Times{{"d", 1}}}) == vector<char>{1, 0, 1});
    REQUIRE(lines.empty());
    // The first takes twice what the second has once without choosing, and the third has nothing to do with it.
    REQUIRE(keeping(without, {Times{{"b", 2}}, nullopt, Times{{"d", 1}}}) == vector<char>{0, 0, 1});
    REQUIRE(lines == "b: 0;");
    REQUIRE(keeping(without, {Times{{"b", 2}}, Times{{"b", 1}}, Times{{"e", 2}}}) == vector<char>{0, 0, 1});
    REQUIRE(lines == "b: 0 1;");
    // Where one goes back to what another has now chosen, that goes back too.
    REQUIRE(keeping(without, {Times{{"b", 2}}, nullopt, Times{{"a", 1}}}) == vector<char>{0, 0, 0});
    REQUIRE(lines == "b: 0;a: 2;");
}

TEST_CASE("The strands could cross where an end without its tail goes on to the unitigs that another is linked to",
          "[assembly_proposer][unit_path][unit_tails]") {
    Sequences sequences;
    // The strands are the same from 60,000 to 72,000, where the unitigs before it end and those after it start.
    const string before = sequences.make(60'000), same = sequences.make(12'000), after = sequences.make(60'000);
    const array<string, 2> strands{before + same + after, sequences.changed(before, 100) + same + sequences.changed(after, 100)};
    array<ScaffoldGuide, 2> guides;
    UnitigGraph graph{.reads = {20, 20, 20, 20}, .read_starts = 5e-4};
    for (int strand = 0; strand < 2; ++strand) {
        guides[strand] = ScaffoldGuide{strands[strand].substr(0, 40'000), sequences.make(1'000),
                                       strands[strand].substr(92'000)};
        graph.unitigs.emplace_back("x" + std::to_string(strand), strands[strand].substr(0, 72'000));
        graph.unitigs.emplace_back("y" + std::to_string(strand), strands[strand].substr(60'000));
    }
    vector<UnitigLink> ways;
    for (const string from : {"x0", "x1"}) {
        for (const string to : {"y0", "y1"}) {
            ways.push_back({.from = from, .to = to, .overlap = 12'000});
        }
    }
    auto crossings = [&]() {
        const UnitPaths paths = trace_unit(graph, {}, guides, align_by_diagonals, {});
        REQUIRE((paths.declined.empty() && paths.alleles[0] && paths.alleles[1]));
        REQUIRE(paths.alleles[0]->bases == strands[0].substr(40'000, 52'000));
        REQUIRE(paths.alleles[1]->bases == strands[1].substr(40'000, 52'000));
        return std::ranges::count_if(paths.alleles[0]->provenance, [](const ScaffoldInterval& one) { return one.crossing > 0; });
    };
    graph.links = ways;
    REQUIRE(crossings() == 1);
    // The first two are of an end that had a tail.
    graph.links = {ways[2], ways[3]};
    graph.tail_joins = {{.link = ways[0]}, {.link = ways[1]}};
    REQUIRE(crossings() == 1);
}

TEST_CASE("The reads that share enough with some sequences are found, either way round, unless they are too many",
          "[assembly_proposer][unit_path][unit_tails]") {
    Sequences sequences;
    const string window = sequences.make(4'000);
    const string on = sequences.make(5'000) + window, reversed = reverse_complement(on), off = sequences.make(9'000);
    // About 4 of the places looked at are in 100 bases.
    const string hardly = sequences.make(5'000) + window.substr(0, 100);
    const ReadSource reads = [&](const function<void(const string&)>& visit) {
        for (const string* read : {&off, &on, &hardly, &reversed}) {
            visit(*read);
        }
    };
    const auto found = reads_sharing({window}, reads, 50, 18'000);
    REQUIRE(found.has_value());
    REQUIRE(*found == vector<string>{on, reversed});
    REQUIRE(!reads_sharing({window}, reads, 50, 17'999).has_value());
}

}

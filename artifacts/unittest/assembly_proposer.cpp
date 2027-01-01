/// \file assembly_proposer.cpp
///
/// Unit tests for the assembly proposer's selection signal and its test of a placed allele.

#include "../../src/unittest/catch.hpp"
#include "../../src/utility.hpp"
#include "../assembly_proposer.hpp"
#include "../assembly_report.hpp"
#include "../assembly_selection.hpp"
#include "../read_assembler.hpp"
#include "../strand_window.hpp"
#include "../unit_pooling.hpp"
#include "../walk_alignment.hpp"
#include "../phase_table.hpp"
#include "../site_run.hpp"
#include "../read_phaser.hpp"
#include "../read_strands.hpp"
#include "support/staged_nested_sites.hpp"
#include "../in_memory_read_source.hpp"

#include <sys/stat.h>

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>

#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>

namespace vg {
namespace unittest {

using namespace vg::multipass;

TEST_CASE("The local share counts reads with a large indel in one stretch", "[assembly_proposer]") {
    // Ten steps of 500 bases: stretches of 1 kb hold two steps each.
    const vector<size_t> lengths(10, 500);
    vector<ReadMarks> reads;
    // Ten reads over steps 0 to 5, three of them with a large indel at step 2 or 3, in the
    // second stretch.
    for (size_t r = 0; r < 10; ++r) {
        ReadMarks read;
        for (size_t step = 0; step < 6; ++step) {
            read.visited.push_back(step);
        }
        if (r < 3) {
            read.events.push_back(r < 2 ? 2 : 3);
        }
        reads.push_back(read);
    }
    REQUIRE(local_share(lengths, reads, 1000) == Approx(0.3));
    SECTION("Indels spread over stretches count where most of them are") {
        reads[2].events = {8};
        reads[2].visited.push_back(8);
        REQUIRE(local_share(lengths, reads, 1000) == Approx(0.2));
    }
    SECTION("A read with two indels in a stretch counts once") {
        reads[0].events = {2, 3};
        REQUIRE(local_share(lengths, reads, 1000) == Approx(0.3));
    }
    SECTION("No read with an indel gives 0") {
        for (ReadMarks& read : reads) {
            read.events.clear();
        }
        REQUIRE(local_share(lengths, reads, 1000) == 0.0);
    }
}

TEST_CASE("A large indel or unaligned end is found in a read's path", "[assembly_proposer]") {
    Alignment aln;
    auto add = [&](nid_t node, int from, int to) {
        Mapping* mapping = aln.mutable_path()->add_mapping();
        mapping->mutable_position()->set_node_id(node);
        Edit* edit = mapping->add_edit();
        edit->set_from_length(from);
        edit->set_to_length(to);
    };
    add(1, 0, (int)LARGE_INDEL_MIN_LENGTH);          // an unaligned start
    add(2, 100, 100);
    add(3, 100, 100 - (int)LARGE_INDEL_MIN_LENGTH + 1);  // one base short of large
    add(4, 100 + (int)LARGE_INDEL_MIN_LENGTH, 100);  // a large deletion
    REQUIRE(large_indel_mappings(aln) == vector<size_t>{0, 3});
}

TEST_CASE("A read departs from both called walks along an inverted stretch or another path",
          "[assembly_proposer]") {
    // The walks take nodes 1 to 10 forwards, and node 5 both ways.
    WalkOrientations walks;
    for (nid_t node = 1; node <= 10; ++node) {
        walks[node] = 1;
    }
    walks[5] = 3;
    auto read = [](const vector<std::tuple<nid_t, bool, int>>& steps) {
        Alignment aln;
        for (const auto& [node, reverse, bases] : steps) {
            Mapping* mapping = aln.mutable_path()->add_mapping();
            mapping->mutable_position()->set_node_id(node);
            mapping->mutable_position()->set_is_reverse(reverse);
            Edit* edit = mapping->add_edit();
            edit->set_from_length(bases);
            edit->set_to_length(bases);
        }
        return aln;
    };
    const size_t min = LARGE_INDEL_MIN_LENGTH;
    SECTION("A read along the walks, either way, does not depart") {
        REQUIRE(departure_mappings(read({{1, false, 100}, {2, false, 100}, {3, false, 100}}),
                                   walks, min).empty());
        REQUIRE(departure_mappings(read({{3, true, 100}, {2, true, 100}, {1, true, 100}}),
                                   walks, min).empty());
    }
    SECTION("An inverted stretch departs, marked with the mappings beside it") {
        // Along nodes 1 and 2, then 7 and 6 backwards, then on along 8: the read's way is
        // forwards, which more of its bases take.
        const Alignment aln = read({{1, false, 100}, {2, false, 100}, {7, true, 30},
                                    {6, true, 30}, {8, false, 100}});
        REQUIRE(departure_mappings(aln, walks, min) == vector<size_t>{1, 2, 3, 4});
        SECTION("unless it is shorter than the length") {
            REQUIRE(departure_mappings(aln, walks, 61).empty());
        }
    }
    SECTION("A read read backwards departs where it turns forwards") {
        const Alignment aln = read({{9, true, 100}, {8, true, 100}, {3, false, 60},
                                    {2, true, 100}});
        REQUIRE(departure_mappings(aln, walks, min) == vector<size_t>{1, 2, 3});
    }
    SECTION("A node a walk takes either way does not depart") {
        REQUIRE(departure_mappings(read({{4, false, 100}, {5, true, 100}, {6, false, 100}}),
                                   walks, min).empty());
    }
    SECTION("A detour through nodes neither walk takes departs between two walk nodes") {
        const Alignment aln = read({{1, false, 100}, {2, false, 100}, {20, false, 40},
                                    {21, false, 40}, {4, false, 100}});
        REQUIRE(departure_mappings(aln, walks, min) == vector<size_t>{1, 4});
        SECTION("but not where it is short") {
            REQUIRE(departure_mappings(aln, walks, 81).empty());
        }
        SECTION("nor where the read leaves the site there") {
            const Alignment leaves = read({{1, false, 100}, {2, false, 100}, {20, false, 400}});
            REQUIRE(departure_mappings(leaves, walks, min).empty());
        }
    }
    SECTION("A read with no mapping on the walks, or none at all, does not depart") {
        REQUIRE(departure_mappings(read({{20, false, 400}, {21, true, 400}}), walks, min).empty());
        REQUIRE(departure_mappings(read({}), walks, min).empty());
        REQUIRE(departure_mappings(read({{1, false, 100}}), {}, min).empty());
    }
    SECTION("Where as many of a read's bases take the walks' way as the other, the walks' way is "
            "the read's") {
        const Alignment aln = read({{1, false, 100}, {3, true, 100}});
        REQUIRE(departure_mappings(aln, walks, min) == vector<size_t>{0, 1});
    }
    SECTION("A read that enters the site across a bound against the walks departs") {
        // The bounds are 31 and 40; 30 and 41 lie beyond them, on nodes of no walk's inside.
        const WalkOrientations bounds{{31, 1}, {40, 1}};
        // From beyond the start bound over the far breakpoint into the site backwards.
        const Alignment enters = read({{30, false, 40}, {31, false, 20}, {10, true, 100},
                                       {9, true, 100}});
        // Inside the site alone it reads one way.
        REQUIRE(departure_mappings(enters, walks, min).empty());
        REQUIRE(departure_mappings(enters, walks, min, bounds) == vector<size_t>{1, 2});
        SECTION("whichever strand it is from") {
            const Alignment leaves = read({{9, false, 100}, {10, false, 100}, {31, true, 20},
                                           {30, true, 40}});
            REQUIRE(departure_mappings(leaves, walks, min, bounds) == vector<size_t>{1, 2});
        }
        SECTION("across the end bound too") {
            const Alignment leaves = read({{2, true, 100}, {1, true, 100}, {40, false, 20},
                                           {41, false, 400}});
            REQUIRE(departure_mappings(leaves, walks, min, bounds) == vector<size_t>{0, 1, 2});
        }
        SECTION("but not where either side of the turn is shorter than the length") {
            REQUIRE(departure_mappings(read({{30, false, 29}, {31, false, 20}, {10, true, 100}}),
                                       walks, min, bounds).empty());
            REQUIRE(departure_mappings(read({{30, false, 400}, {31, false, 20}, {10, true, 49}}),
                                       walks, min, bounds).empty());
        }
        SECTION("nor where the whole read is reversed") {
            REQUIRE(departure_mappings(read({{41, true, 90}, {40, true, 20}, {10, true, 100}}),
                                       walks, min, bounds).empty());
            REQUIRE(departure_mappings(read({{1, true, 100}, {31, true, 20}, {30, true, 100}}),
                                       walks, min, bounds).empty());
        }
        SECTION("nor where it lies inside the site, whichever way it reads") {
            REQUIRE(departure_mappings(read({{10, true, 100}, {9, true, 100}, {8, true, 100}}),
                                       walks, min, bounds).empty());
        }
        SECTION("nor where it lies beside the site") {
            REQUIRE(departure_mappings(read({{30, false, 100}, {31, true, 100}}), walks, min,
                                       bounds).empty());
        }
    }
    SECTION("Where a walk is called inverted, reads that agree with either walk do not depart") {
        // One walk takes 1, 2 and 3 forwards. The other takes them backwards, with node 4 where
        // the first has 2.
        const WalkOrientations called{{1, 3}, {2, 1}, {3, 3}, {4, 2}};
        const WalkOrientations bounds{{31, 1}, {40, 1}};
        REQUIRE(departure_mappings(read({{31, false, 100}, {3, true, 100}, {4, true, 100},
                                         {1, true, 100}, {40, false, 100}}),
                                   called, min, bounds).empty());
        REQUIRE(departure_mappings(read({{40, true, 100}, {1, false, 100}, {4, false, 100}}),
                                   called, min, bounds).empty());
        REQUIRE(departure_mappings(read({{31, false, 100}, {1, false, 100}, {2, false, 100},
                                         {3, false, 100}, {40, false, 100}}),
                                   called, min, bounds).empty());
    }
}

TEST_CASE("The local share counts departures from the walks as events", "[assembly_proposer]") {
    const vector<size_t> lengths(10, 500);
    vector<ReadMarks> reads(10);
    for (size_t r = 0; r < 10; ++r) {
        for (size_t step = 0; step < 6; ++step) {
            reads[r].visited.push_back(step);
        }
    }
    // Two reads with a large indel at step 2, and two others that depart at step 3: four of the
    // ten reads in the second stretch disagree with the call.
    reads[0].events = {2};
    reads[1].events = {2};
    reads[2].departures = {3};
    reads[3].departures = {2, 3};
    REQUIRE(local_share(lengths, reads, 1000) == Approx(0.4));
    REQUIRE(local_share(lengths, reads, 1000, false) == Approx(0.2));
    SECTION("A read with both counts once") {
        reads[0].departures = {3};
        REQUIRE(local_share(lengths, reads, 1000) == Approx(0.4));
    }
}

TEST_CASE("Both strands' alleles are proposed where either has a large insertion or deletion",
          "[assembly_proposer]") {
    Placement small;
    small.runs = {{AlignmentOp::Match, 1000}, {AlignmentOp::Mismatch, 5},
                  {AlignmentOp::Insertion, LARGE_INDEL_MIN_LENGTH - 1}};
    small.edits = {AlleleEdit{0, 10, 1, "A"}};
    REQUIRE(!has_large_change(small));
    Placement large = small;
    large.runs.push_back({AlignmentOp::Deletion, LARGE_INDEL_MIN_LENGTH});
    REQUIRE(has_large_change(large));
    Placement same;
    same.runs = {{AlignmentOp::Match, 1000}};

    SECTION("a strand with a small change is proposed beside one with a large change") {
        REQUIRE(strands_to_propose({small, large}, {true, true}) == array<bool, 2>{true, true});
    }
    SECTION("a strand whose allele is the bases it is called as is not") {
        REQUIRE(strands_to_propose({large, same}, {true, false}) == array<bool, 2>{true, false});
    }
    SECTION("a strand whose allele differs from its called bases, though not from its walk's "
            "nodes, is") {
        REQUIRE(strands_to_propose({large, same}, {true, true}) == array<bool, 2>{true, true});
    }
    SECTION("without a large change on either strand, neither is") {
        REQUIRE(strands_to_propose({small, small}, {true, true}) == array<bool, 2>{false, false});
        REQUIRE(strands_to_propose({small, std::nullopt}, {true, false}) == array<bool, 2>{false, false});
        // Unless any change counts, as in a unit made for its divergent reads.
        REQUIRE(strands_to_propose({small, same}, {true, false}, true) == array<bool, 2>{true, false});
        REQUIRE(strands_to_propose({small, std::nullopt}, {true, false}, true) == array<bool, 2>{true, false});
    }
    SECTION("a strand with no allele is not") {
        REQUIRE(strands_to_propose({std::nullopt, large}, {false, true}) == array<bool, 2>{false, true});
    }
}

TEST_CASE("Selected sites are one unit where they are of one run or their windows share a node",
          "[assembly_proposer][divergent_units]") {
    const optional<size_t> none;
    using Ranges = vector<vector<pair<nid_t, nid_t>>>;
    using Units = vector<size_t>;
    SECTION("Sites of no run are joined by their windows alone, whatever their order") {
        REQUIRE(join_sites({none, none, none}, {0, 0, 0}, Ranges{{{50, 60}}, {{1, 10}}, {{8, 50}}}) == Units{0, 0, 0});
        REQUIRE(join_sites({none, none}, {0, 0}, Ranges{{{1, 10}}, {{11, 20}}}) == Units{0, 1});
    }
    SECTION("The sites of a run are one unit though their windows are apart") {
        REQUIRE(join_sites({0, none, 0}, {0, 0, 0}, Ranges{{{1, 10}}, {{20, 30}}, {{40, 50}}}) == Units{0, 1, 0});
    }
    SECTION("A run made for its divergent reads joins the neighbour its window reaches") {
        REQUIRE(join_sites({0, 0, none}, {0, 0, 0}, Ranges{{{1, 10}}, {{20, 30}}, {{30, 90}}}) == Units{0, 0, 0});
    }
    SECTION("One inside a selected site that is not of it joins that site's unit, and does not cut it") {
        REQUIRE(join_sites({none, 0, 0, none}, {0, 0, 0, 0},
                           Ranges{{{1, 50}}, {{40, 60}}, {{80, 90}}, {{85, 200}}}) == Units{0, 0, 0, 0});
    }
    SECTION("A repeat run beside one, or beside a site, keeps its ends") {
        REQUIRE(join_sites({0, 0, 1, none}, {0, 0, 1, 0},
                           Ranges{{{1, 10}}, {{20, 30}}, {{25, 60}}, {{55, 70}}}) == Units{0, 0, 2, 3});
    }
}

TEST_CASE("A strand walks the one way on between sites and its walk across a site it enters",
          "[assembly_proposer]") {
    StagedNestedSites fixture;
    VG& graph = fixture.nested.graph;
    fixture.phase(fixture.top_key, 0, 0);
    fixture.phase(fixture.middle_key, 0, 1);
    fixture.phase(fixture.inner_key, 1, -1, 1, 0);
    fixture.index();
    const StagedSite* top = &fixture.site(fixture.top_key);
    const handle_t start = fixture.nested.handle(1);
    const handle_t end = fixture.nested.handle(8);
    const unordered_map<handle_t, pair<const StagedSite*, bool>> entered{
        {start, {top, false}}, {graph.flip(end), {top, true}}};
    const unordered_map<nid_t, vector<const StagedSite*>> no_edits;
    // The nodes visited, each signed by the way it is read, and their bases.
    auto walked = [&](handle_t from, int strand, const StagedSite* left, size_t most) {
        vector<nid_t> ids;
        string bases;
        walk_on(graph, fixture.splicer, entered, no_edits, from, strand, left,
                [&](handle_t node, const string& seq) {
                    ids.push_back(graph.get_is_reverse(node) ? -graph.get_id(node)
                                                             : graph.get_id(node));
                    bases += seq;
                    return ids.size() < most;
                });
        return make_pair(ids, bases);
    };
    SECTION("Each strand crosses the site it enters by its own walk, and stops where the sequence ends") {
        REQUIRE(walked(start, 0, nullptr, 100)
                == make_pair(vector<nid_t>{2, 3, 5, 7, 8}, string("TGGCAGCTGA")));
        REQUIRE(walked(start, 1, nullptr, 100)
                == make_pair(vector<nid_t>{2, 6, 7, 8}, string("TTGCTGA")));
    }
    SECTION("A strand entering at the end bound reads its walk backwards") {
        REQUIRE(walked(graph.flip(end), 0, nullptr, 100)
                == make_pair(vector<nid_t>{-7, -5, -3, -2, -1}, string("CTGCCATGC")));
    }
    SECTION("The site it is leaving is not entered again, so it stops where there is more than one way on") {
        REQUIRE(walked(start, 0, top, 100).first.empty());
    }
    SECTION("The walk stops where the visitor says") {
        REQUIRE(walked(start, 0, nullptr, 2).first == vector<nid_t>{2, 3});
    }
    SECTION("It says why it ended") {
        auto ends = [&](handle_t from, size_t most) {
            size_t steps = 0;
            return walk_on(graph, fixture.splicer, entered, no_edits, from, 0, nullptr,
                           [&](handle_t, const string&) { return ++steps < most; });
        };
        REQUIRE(ends(start, 100) == WalkEnd::sequence);
        REQUIRE(ends(graph.flip(end), 100) == WalkEnd::sequence);
        REQUIRE(ends(start, 2) == WalkEnd::visitor);
        // Two nodes come after node 2.
        REQUIRE(ends(fixture.nested.handle(2), 100) == WalkEnd::no_walk);
    }
}

TEST_CASE("A strand with no walk across a site goes on along the other's, and where neither has one it stops",
          "[assembly_proposer]") {
    for (const bool other : {true, false}) {
        StagedNestedSites fixture;
        if (other) {
            // Strand 0 alone has a walk.
            fixture.phase(fixture.top_key, 0, -1, 1, 0);
            fixture.phase(fixture.middle_key, 0, -1, 1, 0);
        }
        fixture.index();
        const StagedSite* top = &fixture.site(fixture.top_key);
        const unordered_map<handle_t, pair<const StagedSite*, bool>> entered{
            {fixture.nested.handle(1), {top, false}}};
        for (const int strand : {0, 1}) {
            vector<nid_t> ids;
            bool off_walk = false;
            const WalkEnd ends = walk_on(fixture.nested.graph, fixture.splicer, entered, {},
                                         fixture.nested.handle(1), strand, nullptr,
                                         [&](handle_t node, const string&) {
                                             ids.push_back(fixture.nested.graph.get_id(node));
                                             return true;
                                         }, &off_walk);
            CAPTURE(other, strand);
            REQUIRE(ends == (other ? WalkEnd::sequence : WalkEnd::no_walk));
            REQUIRE(ids.empty() == !other);
            REQUIRE((ids.empty() || ids.back() == 8));
            REQUIRE(off_walk == (!other || strand == 1));
        }
    }
}

TEST_CASE("A site with no call is crossed by its shortest walk, the same one either way, and all its nodes are given",
          "[assembly_proposer]") {
    // 1 to 6 by 2 (8 bases), by 3 (4 bases) or by 4 and 5 (4 bases together).
    for (const bool turned : {false, true}) {
        bdsg::HashGraph graph;
        for (const auto& [id, bases] : vector<pair<nid_t, string>>{
                 {1, "ACG"}, {2, "ACGTACGT"}, {3, "GGGG"}, {4, "TT"}, {5, "TT"}, {6, "ACG"}, {7, "A"}}) {
            graph.create_handle(bases, id);
        }
        vector<pair<nid_t, nid_t>> edges{{1, 2}, {1, 3}, {1, 4}, {4, 5}, {2, 6}, {3, 6}, {5, 6}, {6, 7}};
        if (turned) {
            std::ranges::reverse(edges);
        }
        for (const auto& [from, to] : edges) {
            graph.create_edge(graph.get_handle(from), graph.get_handle(to));
        }
        const handle_t start = graph.get_handle(1), end = graph.get_handle(6);
        optional<UncalledCrossing> crossing = cross_shortest(graph, start, end, 100);
        REQUIRE(crossing);
        REQUIRE(crossing->nodes == vector<handle_t>{start, graph.get_handle(3), end});
        std::ranges::sort(crossing->inside);
        REQUIRE(crossing->inside == vector<nid_t>{1, 2, 3, 4, 5, 6});
        // Seven bases come before the end by the shortest walk.
        REQUIRE(cross_shortest(graph, start, end, 7));
        REQUIRE(!cross_shortest(graph, start, end, 6));

        // A strand goes on across it, and stops there where nothing crosses it.
        const CrossUncalled cross = [&](const handle_t& node) -> optional<UncalledCrossing> {
            return node == start ? cross_shortest(graph, start, end, 100) : std::nullopt;
        };
        StagedNestedSites fixture;
        fixture.index();
        for (const bool crossed : {true, false}) {
            vector<nid_t> ids;
            bool off_walk = false;
            const WalkEnd ends = walk_on(graph, fixture.splicer, {}, {}, start, 0, nullptr,
                                         [&](handle_t node, const string&) {
                                             ids.push_back(graph.get_id(node));
                                             return true;
                                         }, &off_walk, crossed ? cross : CrossUncalled());
            REQUIRE(ends == (crossed ? WalkEnd::sequence : WalkEnd::no_walk));
            REQUIRE(ids == (crossed ? vector<nid_t>{3, 6, 7} : vector<nid_t>{}));
            REQUIRE(!off_walk);
        }
        // The visitor may stop inside it.
        REQUIRE(walk_on(graph, fixture.splicer, {}, {}, start, 0, nullptr,
                        [](handle_t, const string&) { return false; }, nullptr, cross) == WalkEnd::visitor);
    }
}

TEST_CASE("The reference's nodes between two sites are its own, whichever way the sites are read",
          "[assembly_proposer]") {
    // The path takes the longer way, by 2, and the shortest walk is by 3. It is on 1 again after 4.
    bdsg::HashGraph graph;
    for (const auto& [id, bases] : vector<pair<nid_t, string>>{{1, "ACG"}, {2, "ACGTACGT"}, {3, "G"}, {4, "TT"}}) {
        graph.create_handle(bases, id);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{{1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 1}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
    const path_handle_t made = graph.create_path_handle("ref");
    for (const nid_t id : {1, 2, 4, 1}) {
        graph.append_step(made, graph.get_handle(id));
    }
    const bdsg::PositionOverlay positioned(&graph);
    const path_handle_t ref = positioned.get_path_handle("ref");
    const auto on = [&](nid_t id, bool turned = false) { return positioned.get_handle(id, turned); };

    REQUIRE(cross_shortest(positioned, on(1), on(4), 100)->nodes == vector<handle_t>{on(1), on(3), on(4)});
    REQUIRE(*path_between(positioned, ref, on(1), on(4)) == vector<handle_t>{on(1), on(2), on(4)});
    REQUIRE(*path_between(positioned, ref, on(4, true), on(1, true))
            == vector<handle_t>{on(4, true), on(2, true), on(1, true)});
    REQUIRE(*path_between(positioned, ref, on(4), on(4)) == vector<handle_t>{on(4)});
    // It does not go on the way asked, or does not visit the node.
    REQUIRE(!path_between(positioned, ref, on(4), on(2)));
    REQUIRE(!path_between(positioned, ref, on(1), on(4, true)));
    REQUIRE(!path_between(positioned, ref, on(1), on(3)));

    // A site with no call is crossed as the reference does, whatever its walks' lengths, and by the shortest
    // walk only without it. The nodes of the site are those of all its walks either way.
    for (const bool with : {true, false}) {
        const optional<path_handle_t> path = with ? optional<path_handle_t>(ref) : std::nullopt;
        optional<UncalledCrossing> crossing = cross_uncalled(positioned, path, on(1), on(4), 100);
        REQUIRE(crossing);
        REQUIRE(crossing->nodes == vector<handle_t>{on(1), on(with ? 2 : 3), on(4)});
        REQUIRE(crossing->by_reference == with);
        REQUIRE(crossing->bases == (with ? 8 : 1));
        std::ranges::sort(crossing->inside);
        REQUIRE(crossing->inside == vector<nid_t>{1, 2, 3, 4});
    }
    // The reference is not taken where it does not go that way, and a site it has too many bases in is not
    // crossed, though there is a shorter walk.
    REQUIRE(!cross_uncalled(positioned, ref, on(1), on(3), 100)->by_reference);
    REQUIRE(cross_uncalled(positioned, ref, on(1), on(4), 8)->by_reference);
    REQUIRE(!cross_uncalled(positioned, ref, on(1), on(4), 7));
    REQUIRE(cross_uncalled(positioned, std::nullopt, on(1), on(4), 7));
    for (const bool turned : {false, true}) {
        const handle_t from = turned ? on(4, true) : on(1), to = turned ? on(1, true) : on(4);
        bool too_long = false;
        REQUIRE(path_between(positioned, ref, from, to, 8, &too_long));
        REQUIRE(!too_long);
        REQUIRE(!path_between(positioned, ref, from, to, 7, &too_long));
        REQUIRE(too_long);
    }

    // The reference allele of a run is joined by the reference's junctions, and a strand by its own.
    StagedSite first, last;
    first.alleles.walks = {{on(4), on(1)}};
    last.alleles.walks = {{on(4), on(1)}};
    const SiteRun run{.members = {0, 1}, .junctions = {{on(1), on(3), on(4)}},
                      .reference_junctions = {{on(1), on(2), on(4)}}};
    const auto only = [](const StagedSite&) { return optional<int>(0); };
    REQUIRE(*join_walks({&first, &last}, run, only) == Traversal{on(4), on(1), on(3), on(4), on(1)});
    REQUIRE(*join_walks({&first, &last}, run, only, true) == Traversal{on(4), on(1), on(2), on(4), on(1)});
}

TEST_CASE("A strand's bases on a node carry its edits whichever way the node is reached",
          "[assembly_proposer]") {
    StagedNestedSites fixture;
    VG& graph = fixture.nested.graph;
    fixture.phase(fixture.top_key, 0, 0);
    fixture.phase(fixture.middle_key, 0, 1);
    fixture.phase(fixture.inner_key, 1, -1, 1, 0);
    // Two top-level edit sites that strand 0 carries: one on node 1, the site's start bound,
    // and one whose walk starts at node 2 and changes node 3.
    const size_t bound_key = 5;
    const size_t across_key = 6;
    fixture.phase(bound_key, 1, 0);
    fixture.phase(across_key, 1, 0);
    fixture.index();
    StagedSite on_bound;
    on_bound.record_key = bound_key;
    on_bound.net = fixture.overlay.add_edit(fixture.nested.handle(1), 1, fixture.nested.handle(1), 2);
    on_bound.alleles.walks = {{fixture.nested.handle(1)}, {fixture.nested.handle(1)}};
    on_bound.alleles.ref_allele = 0;
    on_bound.alleles.edits = {{}, {AlleleEdit{0, 1, 1, "T"}}};
    StagedSite across;
    across.record_key = across_key;
    across.net = fixture.overlay.add_edit(fixture.nested.handle(2), 1, fixture.nested.handle(3), 1);
    across.alleles.walks = {{fixture.nested.handle(2), fixture.nested.handle(3)},
                            {fixture.nested.handle(2), fixture.nested.handle(3)}};
    across.alleles.ref_allele = 0;
    across.alleles.edits = {{}, {AlleleEdit{1, 0, 1, "A"}}};
    const StagedSite* top = &fixture.site(fixture.top_key);
    const handle_t start = fixture.nested.handle(1);
    const handle_t end = fixture.nested.handle(8);
    const unordered_map<handle_t, pair<const StagedSite*, bool>> entered{
        {start, {top, false}}, {graph.flip(end), {top, true}}};
    const unordered_map<nid_t, vector<const StagedSite*>> edits_on{
        {1, {&on_bound}}, {2, {&across}}, {3, {&across}}};
    // The bases given each node visited, read forwards.
    auto walked = [&](handle_t from, int strand, const StagedSite* left) {
        map<nid_t, string> bases;
        walk_on(graph, fixture.splicer, entered, edits_on, from, strand, left,
                [&](handle_t node, const string& seq) {
                    bases[graph.get_id(node)] =
                        graph.get_is_reverse(node) ? reverse_complement(seq) : seq;
                    return true;
                });
        return bases;
    };
    SECTION("An edit on a site's bound node is in the bases of the site's walk and of the step between sites") {
        REQUIRE(walked(graph.flip(end), 0, nullptr).at(1) == "GTA");
        REQUIRE(walked(graph.flip(fixture.nested.handle(2)), 0, nullptr).at(1) == "GTA");
        REQUIRE(walked(graph.flip(fixture.nested.handle(2)), 1, nullptr).at(1) == "GCA");
    }
    SECTION("An edit across two nodes is in the bases either way") {
        const map<nid_t, string> rightwards = walked(start, 0, nullptr);
        const map<nid_t, string> leftwards = walked(graph.flip(end), 0, nullptr);
        REQUIRE(rightwards.at(3) == "A");
        for (const auto& [id, bases] : rightwards) {
            if (leftwards.contains(id)) {
                REQUIRE(leftwards.at(id) == bases);
            }
        }
    }
}

TEST_CASE("A unit's reads are taken on every node of its sites, not only its called walks",
          "[assembly_proposer]") {
    // A site from 1 to 4 with two branches, 2 and 3; the called walk takes 2. A branch off the
    // walk, 6, leaves 2 and rejoins at the end bound; a tip, 5, has no edge in and runs into 3,
    // as a haplotype that starts inside the site does. Node 7 is outside the site, past 4.
    bdsg::HashGraph graph;
    std::map<nid_t, handle_t> node;
    for (nid_t id = 1; id <= 7; ++id) {
        node[id] = graph.create_handle("ACGT", id);
    }
    graph.create_edge(node[1], node[2]);
    graph.create_edge(node[1], node[3]);
    graph.create_edge(node[2], node[4]);
    graph.create_edge(node[3], node[4]);
    graph.create_edge(node[2], node[6]);
    graph.create_edge(node[6], node[4]);
    graph.create_edge(node[5], graph.flip(node[3]));
    graph.create_edge(node[4], node[7]);
    const unordered_set<nid_t> window{1, 2, 4, 7};
    SECTION("The site's branches, its tips and its bounds are all taken, with the window") {
        const unordered_set<nid_t> nodes = unit_read_nodes(graph, {{node[1], node[4]}}, window);
        REQUIRE(nodes == unordered_set<nid_t>{1, 2, 3, 4, 5, 6, 7});
    }
    SECTION("A site read the other way round has the same nodes") {
        const unordered_set<nid_t> nodes = unit_read_nodes(
            graph, {{graph.flip(node[4]), graph.flip(node[1])}}, unordered_set<nid_t>{});
        REQUIRE(nodes == unordered_set<nid_t>{1, 2, 3, 4, 5, 6});
    }
    SECTION("With no site, the window is the nodes") {
        REQUIRE(unit_read_nodes(graph, {}, window) == window);
    }
}

TEST_CASE("A read goes to the read set of its strand, or to both", "[assembly_proposer]") {
    const array<bool, 2> diploid{true, true};
    SECTION("A read placed in the unit's phase set goes to its strand's set") {
        REQUIRE(read_sets_of(make_pair(0, (size_t)7), 7, diploid) == array<bool, 2>{true, false});
        REQUIRE(read_sets_of(make_pair(1, (size_t)7), 7, diploid) == array<bool, 2>{false, true});
    }
    SECTION("A read the table cannot place goes to both") {
        REQUIRE(read_sets_of(std::nullopt, 7, diploid) == array<bool, 2>{true, true});
    }
    SECTION("A read placed in another phase set, or a unit in none, goes to both") {
        REQUIRE(read_sets_of(make_pair(0, (size_t)3), 7, diploid) == array<bool, 2>{true, true});
        REQUIRE(read_sets_of(make_pair(0, NO_PHASE_SET), NO_PHASE_SET, diploid)
                == array<bool, 2>{true, true});
    }
    SECTION("In a haploid region every read goes to the one strand's set") {
        REQUIRE(read_sets_of(make_pair(1, (size_t)7), 7, {true, false}) == array<bool, 2>{true, false});
        REQUIRE(read_sets_of(std::nullopt, 7, {true, false}) == array<bool, 2>{true, false});
    }
}

TEST_CASE("Each strand's reads are assembled apart only where they can be told apart",
          "[assembly_proposer]") {
    const array<bool, 2> diploid{true, true};
    SECTION("A unit in one phase set is assembled per strand, its contigs fixed to their strands") {
        REQUIRE(assembled_apart(true, 7, diploid));
    }
    SECTION("A unit with both strands and no phase set is assembled together") {
        REQUIRE(!assembled_apart(true, NO_PHASE_SET, diploid));
    }
    SECTION("A haploid unit's one strand has all its reads, so it is assembled apart") {
        REQUIRE(assembled_apart(true, NO_PHASE_SET, {true, false}));
    }
    SECTION("Without per-strand assembly every unit is assembled together") {
        REQUIRE(!assembled_apart(false, 7, diploid));
    }
}

TEST_CASE("The selected sites of a unit make one run along their chain, with the sites between",
          "[assembly_proposer]") {
    // Three sites in a chain, 1-4, 4-7 and 7-10, each a choice of two single bases.
    bdsg::HashGraph graph;
    const vector<string> sequences{"GATTACA", "A", "T", "CCGGA", "C", "G", "TTGCA", "A", "C",
                                   "GGCAT"};
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
    auto handle = [&](nid_t id) { return graph.get_handle(id); };
    const vector<handle_t> ends{handle(4), handle(7), handle(10)};
    unordered_map<handle_t, size_t> starts{{handle(1), 0}, {handle(4), 1}, {handle(7), 2}};
    const unordered_set<handle_t> none;
    unordered_set<nid_t> window;
    for (nid_t id = 1; id <= 10; ++id) {
        window.insert(id);
    }
    SpanRefusal why = SpanRefusal::walk;
    SECTION("The run holds the site between the selected ones, whatever order they are given in") {
        for (const vector<size_t>& selected : {vector<size_t>{0, 2}, vector<size_t>{2, 0}}) {
            const optional<SiteRun> run = chain_run(graph, ends, starts, none, selected, window,
                                                    1000, why);
            REQUIRE(run);
            REQUIRE(run->members == vector<size_t>{0, 1, 2});
            REQUIRE(run->junctions
                    == vector<vector<handle_t>>{{handle(4)}, {handle(7)}});
        }
    }
    SECTION("Neighbouring selected sites are a run of two") {
        const optional<SiteRun> run = chain_run(graph, ends, starts, none, {1, 2}, window, 1000,
                                                why);
        REQUIRE(run);
        REQUIRE(run->members == vector<size_t>{1, 2});
    }
    SECTION("A site with no call between them keeps them apart") {
        starts.erase(handle(4));
        const unordered_set<handle_t> uncalled{handle(4)};
        REQUIRE(!chain_run(graph, ends, starts, uncalled, {0, 2}, window, 1000, why));
        REQUIRE(why == SpanRefusal::uncalled);
        // Where it can be crossed, it is part of the junction, and is removed with the run.
        const CrossUncalled cross = [&](const handle_t& start) -> optional<UncalledCrossing> {
            REQUIRE(start == handle(4));
            return UncalledCrossing{.nodes = {handle(4), handle(5), handle(7)}, .inside = {4, 5, 6, 7},
                                    .record_key = 17};
        };
        const optional<SiteRun> run =
            chain_run(graph, ends, starts, uncalled, {0, 2}, window, 1000, why, cross);
        REQUIRE(run);
        REQUIRE(run->members == vector<size_t>{0, 2});
        REQUIRE(run->junctions == vector<vector<handle_t>>{{handle(4), handle(5), handle(7)}});
        REQUIRE(run->crossed == vector<size_t>{17});
        REQUIRE(run->crossed_nodes == vector<nid_t>{4, 5, 6, 7});
        // A crossing of more bases than a junction may have does not join them, and neither does
        // a site with no crossing.
        REQUIRE(!chain_run(graph, ends, starts, uncalled, {0, 2}, window, 8, why, cross));
        const CrossUncalled no_crossing = [](const handle_t&) { return std::nullopt; };
        REQUIRE(!chain_run(graph, ends, starts, uncalled, {0, 2}, window, 1000, why, no_crossing));
        REQUIRE(why == SpanRefusal::uncalled);
    }
    SECTION("The junction to the next site holds every node of the chain between them") {
        // Two sites, 1-4 and 6-9, with two nodes of chain between them.
        bdsg::HashGraph apart;
        for (nid_t id = 1; id <= 9; ++id) {
            apart.create_handle("ACGT", id);
        }
        for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
                 {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {5, 6}, {6, 7}, {6, 8}, {7, 9}, {8, 9}}) {
            apart.create_edge(apart.get_handle(from), apart.get_handle(to));
        }
        const unordered_map<handle_t, size_t> at{{apart.get_handle(1), 0}, {apart.get_handle(6), 1}};
        const ChainStep step = next_on_chain(apart, apart.get_handle(4), 0, at, none, 1000);
        REQUIRE(step.next == 1);
        REQUIRE(step.junction == vector<handle_t>{apart.get_handle(4), apart.get_handle(5),
                                                  apart.get_handle(6)});
        REQUIRE(!next_on_chain(apart, apart.get_handle(9), 1, at, none, 1000).next);
        REQUIRE(!next_on_chain(apart, apart.get_handle(4), 0, at, none, 5).next);
    }
    SECTION("A site whose start bound is outside the unit's window keeps them apart") {
        window.erase(7);
        REQUIRE(!chain_run(graph, ends, starts, none, {0, 2}, window, 1000, why));
        REQUIRE(why == SpanRefusal::chain);
    }
    SECTION("A junction of more bases than allowed keeps them apart") {
        REQUIRE(!chain_run(graph, ends, starts, none, {0, 2}, window, 3, why));
        REQUIRE(why == SpanRefusal::chain);
    }
}

TEST_CASE("A bound of a site may move to the outer bound of a site of its chain, up to another "
          "assembled site", "[assembly_proposer]") {
    // Four sites in a chain, 1-4, 4-7, 7-10 and 10-13, each a choice of two single bases; the
    // site 4-7 is scaffolded.
    bdsg::HashGraph graph;
    const vector<string> sequences{"GATTACA", "A", "T", "CCGGA", "C", "G", "TTGCA", "A", "C",
                                   "GGCAT", "G", "T", "ACCTA"};
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}, {10, 11}, {10, 12}, {11, 13}, {12, 13}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
    auto handle = [&](nid_t id) { return graph.get_handle(id); };
    const vector<handle_t> starts_of{handle(1), handle(4), handle(7), handle(10)};
    const vector<handle_t> ends_of{handle(4), handle(7), handle(10), handle(13)};
    unordered_map<handle_t, size_t> starts;
    unordered_map<handle_t, size_t> flipped_ends;
    for (size_t t = 0; t < starts_of.size(); ++t) {
        starts[starts_of[t]] = t;
        flipped_ends[graph.flip(ends_of[t])] = t;
    }
    // Strand 0's guide spells the reference bases, strand 1's has one more base before each
    // node: each bound node's end before the site, and its start after it.
    map<nid_t, ScaffoldBoundPair> before{{1, {7, 8}}};
    map<nid_t, ScaffoldBoundPair> after{{10, {20, 22}}, {13, {26, 29}}};
    auto position = [&](int side, const handle_t& node) -> optional<ScaffoldBoundPair> {
        const map<nid_t, ScaffoldBoundPair>& on = side == 0 ? before : after;
        const auto found = on.find(graph.get_id(node));
        return found == on.end() ? std::nullopt : optional<ScaffoldBoundPair>(found->second);
    };
    unordered_set<nid_t> assembled;
    auto stops = [&](const handle_t& node) { return assembled.contains(graph.get_id(node)); };
    size_t stopped = 0;
    size_t max_bases = 1000;
    auto candidates = [&](bool pass_over = false) {
        return bound_candidates(graph, starts_of, ends_of, starts, flipped_ends, 1, 1, max_bases,
                                stops, position, stopped, pass_over);
    };
    SECTION("Each site of the chain beyond a bound offers its outer bound, nearest first") {
        const array<vector<BoundCandidate>, 2> found = candidates();
        REQUIRE(found[0].size() == 1);
        REQUIRE(found[0][0].site == 0);
        REQUIRE(found[0][0].pair == ScaffoldBoundPair{7, 8});
        REQUIRE(found[1].size() == 2);
        REQUIRE(found[1][0].site == 2);
        REQUIRE(found[1][0].pair == ScaffoldBoundPair{20, 22});
        REQUIRE(found[1][1].site == 3);
        REQUIRE(stopped == 0);
    }
    SECTION("The list stops at the bound of another assembled site, and counts it") {
        assembled.insert(13);
        const array<vector<BoundCandidate>, 2> found = candidates();
        REQUIRE(found[1].size() == 1);
        REQUIRE(found[1][0].site == 2);
        REQUIRE(stopped == 1);
    }
    SECTION("The list stops where a guide does not reach the bound node") {
        before.clear();
        after.erase(10);
        const array<vector<BoundCandidate>, 2> found = candidates();
        REQUIRE(found[0].empty());
        REQUIRE(found[1].empty());
        REQUIRE(stopped == 0);
    }
    SECTION("A bound node with a called substitution on one strand is passed over only where asked") {
        // The guide of that strand does not spell the node 10, so it has no place; 13 has one.
        after.erase(10);
        REQUIRE(candidates()[1].empty());
        const array<vector<BoundCandidate>, 2> found = candidates(true);
        REQUIRE(found[0].size() == 1);
        REQUIRE(found[1].size() == 1);
        REQUIRE(found[1][0].site == 3);
        REQUIRE(found[1][0].pair == ScaffoldBoundPair{26, 29});
        REQUIRE(stopped == 0);
        // Not beyond another assembled site, passed over or not.
        assembled.insert(10);
        REQUIRE(candidates(true)[1].empty());
        REQUIRE(stopped == 1);
    }
    SECTION("Places are looked for no further than the bases allowed after the last one") {
        // Each junction is one node of 5 bases.
        after.erase(10);
        max_bases = 5;
        REQUIRE(candidates(true)[1].size() == 1);
        after.erase(13);
        REQUIRE(candidates(true)[1].empty());
    }
}

TEST_CASE("A run grows to the sites its moved bounds are at where it can be one site",
          "[assembly_proposer]") {
    // Three sites in a chain, 1-4, 4-7 and 7-10, each a choice of two single bases, phased
    // alike; the site 4-7 has a bound moved to each side.
    bdsg::HashGraph graph;
    const vector<string> sequences{"GATTACA", "A", "T", "CCGGA", "C", "G", "TTGCA", "A", "C",
                                   "GGCAT"};
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
    auto handle = [&](nid_t id) { return graph.get_handle(id); };
    const vector<handle_t> ends{handle(4), handle(7), handle(10)};
    const unordered_map<handle_t, size_t> starts{{handle(1), 0}, {handle(4), 1}, {handle(7), 2}};
    const unordered_set<handle_t> none;
    unordered_set<nid_t> window;
    for (nid_t id = 1; id <= 10; ++id) {
        window.insert(id);
    }
    vector<StagedSite> staged(3);
    vector<StagedSite*> top_level;
    PhaseTable phases;
    for (size_t t = 0; t < staged.size(); ++t) {
        staged[t].record_key = t + 1;
        staged[t].reference.path_name = "ref";
        staged[t].alleles.ref_allele = 0;
        staged[t].ploidy = 2;
        top_level.push_back(&staged[t]);
        PhaseCall call;
        call.record_key = t + 1;
        call.contig = "ref";
        call.phase_set = t == 2 ? 9 : 5;
        phases.calls().push_back(call);
    }
    phases.freeze_for_render(true);
    unordered_set<size_t> claimed;
    SpanRefusal why = SpanRefusal::chain;
    SECTION("The site and those its moved bounds are at are one run") {
        const optional<SiteRun> run = run_of(graph, phases, top_level, ends, starts, none,
                                             {0, 1}, window, 1000, claimed, why);
        REQUIRE(run);
        REQUIRE(run->members == vector<size_t>{0, 1});
        REQUIRE(run->junctions == vector<vector<handle_t>>{{handle(4)}});
    }
    SECTION("A site in another phase set refuses the growth") {
        REQUIRE(!run_of(graph, phases, top_level, ends, starts, none, {0, 1, 2}, window, 1000,
                        claimed, why));
        REQUIRE(why == SpanRefusal::phase);
    }
    SECTION("A site already in a site made with an assembled allele refuses the growth") {
        claimed.insert(0);
        REQUIRE(!run_of(graph, phases, top_level, ends, starts, none, {0, 1}, window, 1000,
                        claimed, why));
        REQUIRE(why == SpanRefusal::claimed);
    }
}

TEST_CASE("An unphased change between two snarls of a run is counted, and does not keep them apart",
          "[assembly_proposer]") {
    // Two snarls share node 1, the junction between them, which holds three edit sites: one with
    // a phase, one with no phase and its change called on both strands, and one with no phase
    // called as its reference.
    bdsg::HashGraph graph;
    const handle_t junction = graph.create_handle("ACGTACGT", 1);
    auto edit_site = [&](size_t key, vector<int> genotype) {
        StagedSite site;
        site.record_key = key;
        site.genotype = std::move(genotype);
        site.alleles.walks = {{junction}, {junction}};
        site.alleles.ref_allele = 0;
        return site;
    };
    const StagedSite phased = edit_site(1, {0, 1});
    const StagedSite unphased = edit_site(2, {1, 1});
    const StagedSite reference = edit_site(3, {0, 0});
    unordered_map<nid_t, vector<const StagedSite*>> edits_on{{1, {&phased, &unphased, &reference}}};
    PhaseTable phases;
    PhaseCall call;
    call.record_key = 1;
    call.ploidy = 2;
    call.trav_first = 0;
    call.trav_second = 1;
    phases.calls().push_back(call);
    phases.freeze_for_render(true);
    const SiteRun run{{0, 1}, {{junction}}};
    vector<size_t> found;
    size_t count = 0;
    // A change is called between them, and all three sites are removed with the run; only the
    // unphased one with a change is counted.
    REQUIRE(edits_between(graph, phases, edits_on, run, found, &count));
    REQUIRE(found == vector<size_t>{1, 2, 3});
    REQUIRE(count == 1);
    // Each site is counted once, however many junction nodes it is on.
    const SiteRun twice{{0, 1, 2}, {{junction}, {junction}}};
    found.clear();
    count = 0;
    edits_between(graph, phases, edits_on, twice, found, &count);
    REQUIRE(count == 1);
}

TEST_CASE("Each junction of an assembled site is reported with the reads that link it, and nothing "
          "is changed",
          "[assembly_proposer]") {
    // Site 7 has the reference and two assembled alleles, between sites 3 and 9 of one phase set.
    StagedSiteTable table;
    table.start(1);
    auto site = [](size_t key) {
        StagedSite made;
        made.record_key = key;
        made.id = ">" + std::to_string(key) + ">" + std::to_string(key + 1);
        made.alleles.walks.resize(3);
        return made;
    };
    StagedSite rebuilt = site(7);
    rebuilt.first_assembled_allele = 1;
    table.add_top_level(site(3));
    table.add_top_level(std::move(rebuilt));
    table.add_top_level(site(9));
    auto call = [](size_t key, size_t position, int first, int second) {
        PhaseCall pc;
        pc.record_key = key;
        pc.contig = "chr";
        pc.position = position;
        pc.ploidy = 2;
        pc.phase_set = 1;
        pc.trav_first = first;
        pc.trav_second = second;
        return pc;
    };
    PhaseTable phases;
    phases.calls() = {call(3, 100, 1, 0), call(7, 200, 1, 2), call(9, 300, 1, 0)};
    ReadStrandTable strands;
    std::ostringstream out;

    SECTION("with no read evidence at the site, neither junction is linked by reads") {
        const AssembledJunctions counts = report_assembled_junctions(table, phases, strands, out);
        REQUIRE(counts.linked == 0);
        REQUIRE(counts.unlinked == 2);
        REQUIRE(out.str()
                == "[vg call] assembly unit site >7>8 left junction: reads: none, the site has no"
                   " read phasing evidence; no read links this junction; the phase across it is"
                   " not from reads\n"
                   "[vg call] assembly unit site >7>8 right junction: reads: none, the site has no"
                   " read phasing evidence; no read links this junction; the phase across it is"
                   " not from reads\n");
    }
    SECTION("a read at the site and at the site after it links the right junction only") {
        auto evidence = [](size_t key, size_t position) {
            PhaseSite made;
            made.record_key = key;
            made.phase_set = 1;
            made.position = position;
            made.read_key = {1};
            made.q0 = {1.0f};
            made.c = {1.0f};
            return made;
        };
        strands.sites() = {evidence(7, 200), evidence(9, 300)};
        const AssembledJunctions counts = report_assembled_junctions(table, phases, strands, out);
        REQUIRE(counts.linked == 1);
        REQUIRE(counts.unlinked == 1);
        const string text = out.str();
        const size_t right = text.find("right junction");
        REQUIRE(right != string::npos);
        REQUIRE(text.substr(0, right).find("0 with, 0 against the passes' phase") != string::npos);
        REQUIRE(text.substr(0, right).find("no read links this junction") != string::npos);
        REQUIRE(text.substr(right).find("1 with, 0 against the passes' phase") != string::npos);
        REQUIRE(text.substr(right).find("no read links") == string::npos);
        // The phase and the reads' strands are as they were.
        REQUIRE(phases.calls()[0].trav_first == 1);
        REQUIRE(phases.calls()[1].trav_first == 1);
        REQUIRE(phases.calls()[2].trav_first == 1);
        REQUIRE(strands.flips().empty());
    }
}

TEST_CASE("A contig no allele of its unit uses is logged with its bases not in either allele",
          "[assembly_proposer]") {
    // 78 bases in which no 31-mer repeats.
    const string shared = "ACGTTGCAAGGCTTACCGATGCATTGACCTAGGTCAACGGTATCCGATTGGCAAGTCCATGAGCTTCAGGATCCTAAC";
    ScaffoldedAllele allele;
    allele.bases = shared;
    allele.contigs = {"u:used+"};
    allele.junctions = {ScaffoldJunction::bound, ScaffoldJunction::abut, ScaffoldJunction::fill};
    allele.fill_bases = 12;
    // The left-out contig has the allele's first 50 bases, then 40 of its own: the 31-mers that
    // reach past base 50 are new, and they cover bases 20 to 89.
    const string own = "TTTTTTTTTTGGGGGGGGGGTTTTTTTTTTGGGGGGGGGG";
    const vector<ScaffoldContig> contigs{{"u:used", shared, std::nullopt},
                                         {"u:spare", shared.substr(0, 50) + own, std::nullopt},
                                         {"u:copy", reverse_complement(shared), std::nullopt}};
    AssemblyCounts counts;
    note_left_out(">1>2", contigs, {allele}, counts);
    REQUIRE(counts.contigs_left_out == 2);
    REQUIRE(counts.unit_lines
            == vector<string>{">1>2 contig u:spare left out: 90 bases, 70 bases not in either allele",
                              ">1>2 contig u:copy left out: 78 bases, 0 bases not in either allele"});
    REQUIRE(counts.left_out_bases == 70);

    SECTION("the summary counts the abut and fill joins and the contigs left out") {
        count_joins(allele, counts);
        REQUIRE(counts.abut_joins == 1);
        REQUIRE(counts.fill_joins == 1);
        REQUIRE(join_summary(counts)
                == "[vg call] assembly: joins: 1 abut, 1 fill with 12 fill bases; 2 contigs left"
                   " out, with 70 bases not in either allele; 0 sites scaffolded again without"
                   " contigs given to another site");
    }
}

TEST_CASE("Read phasing joins both flanks of an assembled site through it", "[assembly_proposer]") {
    // Site 3 spans far more than a read: its reads at its two ends are decisive, and the many
    // between them lie where its alleles are equal, so its reliability is below the floor. The
    // reads at its left end link it to sites 1 and 2, and those at its right end to sites 4 and 5,
    // which were collected the other way round.
    auto site = [](size_t key, size_t position, const vector<pair<uint64_t, int>>& reads) {
        PhaseSite made;
        made.record_key = key;
        made.phase_set = 1;
        made.position = position;
        made.reliability = 12.0;
        for (const auto& [read, which] : reads) {
            made.read_key.push_back(read);
            // Half the reads on each strand; `which` says which strand slot 0 names.
            const float q = read % 20 < 10 ? 0.0f : 1.0f;
            made.q0.push_back(which == 0 ? q : 1.0f - q);
            made.c.push_back(0.95f);
        }
        return made;
    };
    auto reads = [](uint64_t first, int which) {
        vector<pair<uint64_t, int>> out;
        for (uint64_t r = first; r < first + 20; ++r) {
            out.emplace_back(r, which);
        }
        return out;
    };
    vector<pair<uint64_t, int>> at_site = reads(0, 0);
    for (const auto& read : reads(100, 0)) {
        at_site.push_back(read);
    }
    PhaseSite rebuilt = site(3, 300, at_site);
    for (uint64_t r = 1000; r < 1200; ++r) {
        rebuilt.read_key.push_back(r);
        rebuilt.q0.push_back(0.5f);
        rebuilt.c.push_back(0.95f);
    }
    rebuilt.reliability = 5.0;
    auto run = [&](bool assembled) {
        rebuilt.assembled = assembled;
        vector<PhaseSite> sites{site(1, 100, reads(0, 0)), site(2, 200, reads(0, 0)), rebuilt,
                                site(4, 400, reads(100, 1)), site(5, 500, reads(100, 1))};
        ReadPhasingParams params;
        ReadPhasingCounters counters;
        const unordered_set<size_t> flips = read_phase_flips(sites, params, counters);
        const auto found = std::ranges::find(sites, (size_t)3, &PhaseSite::record_key);
        return make_pair(flips, found->chain_state);
    };
    SECTION("an assembled site joins the chain, and its right flank is turned to its left") {
        const auto [flips, state] = run(true);
        REQUIRE(state == PhaseSite::ON_CHAIN);
        REQUIRE(flips == unordered_set<size_t>{4, 5});
    }
    SECTION("any other site that unreliable joins them too where its reads place it surely") {
        const auto [flips, state] = run(false);
        REQUIRE(state == PhaseSite::ON_CHAIN);
        REQUIRE(flips == unordered_set<size_t>{4, 5});
    }
    SECTION("the flanks are not joined through a site with too few reads at one end") {
        std::erase_if(at_site, [](const auto& read) { return read.first >= 105; });
        const double reliability = rebuilt.reliability;
        rebuilt = site(3, 300, at_site);
        rebuilt.reliability = reliability;
        const auto [flips, state] = run(false);
        REQUIRE(state == PhaseSite::OFF_CHAIN);
        REQUIRE(flips.empty());
    }
}

TEST_CASE("A stretch of reference is the path's bases from the first of some nodes to the last",
          "[assembly_proposer]") {
    // A path through nodes 1 to 5, of 1 to 5 bases, and node 6 beside it, from node 2 to node 4.
    bdsg::HashGraph graph;
    vector<handle_t> on_path;
    for (const string bases : {"A", "CC", "GGG", "TTTT", "AAAAA"}) {
        on_path.push_back(graph.create_handle(bases));
    }
    const handle_t beside = graph.create_handle("CCCCCC");
    const path_handle_t path = graph.create_path_handle("ref");
    for (size_t i = 0; i < on_path.size(); ++i) {
        if (i > 0) {
            graph.create_edge(on_path[i - 1], on_path[i]);
        }
        graph.append_step(path, on_path[i]);
    }
    graph.create_edge(on_path[1], beside);
    graph.create_edge(beside, on_path[3]);
    const bdsg::PositionOverlay positioned(&graph);
    const path_handle_t ref = positioned.get_path_handle("ref");
    auto stretch = [&](const unordered_set<nid_t>& nodes) {
        return multipass::reference_stretch(positioned, ref, nodes);
    };

    SECTION("the path's nodes between the first and the last count, and a node off the path adds nothing") {
        REQUIRE(stretch({2, 4, 6}) == "CCGGGTTTT");
    }
    SECTION("one node of the path is its own bases") {
        REQUIRE(stretch({3}) == "GGG");
    }
    SECTION("nodes the path does not visit make no stretch") {
        REQUIRE(stretch({6}).empty());
        REQUIRE(stretch({}).empty());
    }
}

namespace {

/// A top-level site of snarl `net`, called at two copies, with `reads` reads in its genotyping
/// matrix.
StagedSite called_site(const net_handle_t& net, size_t reads) {
    StagedSite site;
    site.net = net;
    site.genotype = {0, 1};
    site.ploidy = 2;
    auto score = make_unique<SiteScore>();
    score->n_reads = reads;
    site.score = std::move(score);
    return site;
}

/// A table of staged sites, and the overlay that has their snarls and edit sites, for the tests
/// of `two_copy_read_depth`.
struct DepthSites {
    StagedNestedSites fixture;
    /// The snarl from node 1 to node 8, which the sites are staged at.
    net_handle_t snarl;
    StagedSiteTable table;

    DepthSites() : snarl(find_snarl(fixture.overlay, fixture.nested.graph, 1, 8)) {
        table.start(1);
    }

    /// Stage `site` as a top-level site.
    void add(StagedSite&& site) {
        table.add_top_level(std::move(site));
    }

    /// Stage `site` as a nested site, and gather the nested sites into the list that the table's
    /// walk visits (`gather_nested`).
    void add_nested(StagedSite&& site) {
        table.add_nested(std::move(site));
        table.gather_nested();
    }

    /// Return the read depth of the staged sites.
    ReadDepth depth() {
        return two_copy_read_depth(table, fixture.overlay);
    }
};

}

TEST_CASE("A sample's read depth is the median read count of its top-level sites called at two "
          "copies",
          "[assembly_proposer]") {
    DepthSites staged;

    SECTION("an odd number of sites gives the middle read count") {
        for (const size_t reads : {50, 40, 44}) {
            staged.add(called_site(staged.snarl, reads));
        }
        const ReadDepth depth = staged.depth();
        REQUIRE(depth.sites == 3);
        REQUIRE(depth.median == 44.0);
    }
    SECTION("sites with the same read count each count") {
        // Of 40, 40 and 50 the median is 40; of the read counts each taken once, it would be 45.
        for (const size_t reads : {50, 40, 40}) {
            staged.add(called_site(staged.snarl, reads));
        }
        const ReadDepth depth = staged.depth();
        REQUIRE(depth.sites == 3);
        REQUIRE(depth.median == 40.0);
    }
    SECTION("an even number of sites gives the mean of the two middle read counts") {
        for (const size_t reads : {50, 40, 44, 47}) {
            staged.add(called_site(staged.snarl, reads));
        }
        const ReadDepth depth = staged.depth();
        REQUIRE(depth.sites == 4);
        REQUIRE(depth.median == 45.5);
    }
    SECTION("no site gives a read depth of 0") {
        const ReadDepth depth = staged.depth();
        REQUIRE(depth.sites == 0);
        REQUIRE(depth.median == 0.0);
    }
}

TEST_CASE("A sample's read depth counts only top-level sites called at two copies with reads and "
          "leaves out edit sites",
          "[assembly_proposer]") {
    // Each section stages one site to leave out beside one site that counts, with 40 reads. A
    // left-out site that has reads has 90, so counting it would also move the median.
    DepthSites staged;
    staged.add(called_site(staged.snarl, 40));
    StagedSite left_out = called_site(staged.snarl, 90);

    SECTION("a site called at one copy") {
        left_out.genotype = {1};
        left_out.ploidy = 1;
        staged.add(std::move(left_out));
    }
    SECTION("a nested site") {
        left_out.placement.level = 1;
        staged.add_nested(std::move(left_out));
    }
    SECTION("an edit site") {
        left_out.net = staged.fixture.overlay.add_edit(staged.fixture.nested.handle(1), 1,
                                                       staged.fixture.nested.handle(1), 2);
        staged.add(std::move(left_out));
    }
    SECTION("a site with no genotype") {
        left_out.genotype.clear();
        staged.add(std::move(left_out));
    }
    SECTION("a site with no read-likelihood score") {
        StagedSite unscored;
        unscored.net = staged.snarl;
        unscored.genotype = {0, 1};
        unscored.ploidy = 2;
        staged.add(std::move(unscored));
    }
    SECTION("a site with no reads") {
        left_out.score->n_reads = 0;
        staged.add(std::move(left_out));
    }
    const ReadDepth depth = staged.depth();
    REQUIRE(depth.sites == 1);
    REQUIRE(depth.median == 40.0);
}

TEST_CASE("The coverage of a call's assemblies is the one given, even 0, or else the read depth "
          "measured at its sites",
          "[assembly_proposer]") {
    // The read depth measured here: 44 from 3 sites.
    size_t measured = 0;
    auto measure = [&measured]() {
        ++measured;
        return ReadDepth{.median = 44.0, .sites = 3};
    };

    SECTION("a coverage of 0 gives no genome size, and nothing is measured") {
        const AssemblyCoverage none = assembly_coverage(0.0, measure, 3);
        REQUIRE(none.coverage == 0.0);
        REQUIRE(!none.measured.has_value());
        REQUIRE(measured == 0);
    }
    SECTION("a given coverage is taken, and nothing is measured") {
        const AssemblyCoverage given = assembly_coverage(30.0, measure, 3);
        REQUIRE(given.coverage == 30.0);
        REQUIRE(!given.measured.has_value());
        REQUIRE(measured == 0);
    }
    SECTION("with no coverage given, the read depth is measured and taken") {
        const AssemblyCoverage taken = assembly_coverage(std::nullopt, measure, 3);
        REQUIRE(measured == 1);
        REQUIRE(taken.coverage == 44.0);
        REQUIRE(taken.measured.has_value());
        REQUIRE(taken.measured->sites == 3);
    }
}

TEST_CASE("A read depth measured at too few sites gives no genome size", "[assembly_proposer]") {
    const AssemblyCoverage too_few = assembly_coverage(
        std::nullopt, []() { return ReadDepth{.median = 44.0, .sites = 3}; }, 4);
    REQUIRE(too_few.coverage == 0.0);
    // The read depth is kept, so that it can be reported.
    REQUIRE(too_few.measured.has_value());
    REQUIRE(too_few.measured->sites == 3);
}

TEST_CASE("An assembly's genome size is its bases over the coverage of the copies its reads cover",
          "[assembly_proposer]") {
    // 44x over both copies: a diploid region's 4.4 Mb of reads cover 100 kb.
    REQUIRE(multipass::assembly_genome_size(4400000, 44.0, 2) == 100000);
    // Reads of one copy get none: the assembler finds their coverage itself.
    REQUIRE(multipass::assembly_genome_size(2200000, 44.0, 1) == 0);
    // No coverage given, or none that makes sense: the assembler finds it.
    REQUIRE(multipass::assembly_genome_size(4400000, 0.0, 2) == 0);
    REQUIRE(multipass::assembly_genome_size(4400000, -44.0, 2) == 0);
    REQUIRE(multipass::assembly_genome_size(4400000, std::numeric_limits<double>::quiet_NaN(), 2) == 0);
}

/// Puts a directory first on PATH, and puts PATH back however the test ends.
struct FirstOnPath {
    string path = getenv("PATH") != nullptr ? getenv("PATH") : "";

    explicit FirstOnPath(const string& directory) {
        setenv("PATH", (directory + ":" + path).c_str(), 1);
    }
    FirstOnPath(const FirstOnPath&) = delete;
    FirstOnPath& operator=(const FirstOnPath&) = delete;
    ~FirstOnPath() { setenv("PATH", path.c_str(), 1); }
};

TEST_CASE("Paths are looked for with the reads that their assembly was made from", "[assembly_proposer][unit_path]") {
    const string directory = temp_file::create_directory();
    {
        ofstream written(directory + "/reads.fq");
        written << "@one\nGATTACA\n+\nIIIIIII\n@two\nCAT\n+\nIII\n";
    }
    AssemblyOptions options;
    options.telomere = "TTAGGG";
    vector<string> visited;
    const UnitPathOptions given = path_options(options, directory);
    REQUIRE(given.telomere == "TTAGGG");
    REQUIRE((bool)given.joining_reads);
    given.joining_reads([&](const string& bases) { visited.push_back(bases); });
    REQUIRE(visited == vector<string>{"GATTACA", "CAT"});
    options.read_joins = false;
    REQUIRE(!path_options(options, directory).joining_reads);
    temp_file::remove(directory);
}

TEST_CASE("hifiasm is given a genome size in kilobases, and none where it is 0", "[assembly_proposer]") {
    // A stand-in hifiasm on PATH writes its arguments, one to a line.
    const string bin = temp_file::create_directory();
    {
        ofstream script(bin + "/hifiasm");
        script << "#!/bin/sh\nprintf '%s\\n' \"$@\" > arguments.txt\n";
    }
    chmod((bin + "/hifiasm").c_str(), 0700);
    const FirstOnPath stand_in(bin);
    const string directory = temp_file::create_directory();
    auto arguments = [&directory](size_t genome_size, bool hifi = false) {
        multipass::HifiasmAssembler(hifi).assemble(directory, "reads.fq", 4, true, genome_size, nullptr);
        ifstream written(directory + "/arguments.txt");
        vector<string> lines;
        for (string line; getline(written, line);) {
            lines.push_back(line);
        }
        return lines;
    };
    REQUIRE(arguments(100000)
            == vector<string>{"--ont", "-t", "4", "-f0", "--hg-size", "100.000k", "-o", "asm", "reads.fq"});
    REQUIRE(arguments(0) == vector<string>{"--ont", "-t", "4", "-f0", "-o", "asm", "reads.fq"});
    // HiFi reads are what it takes them for where nothing is said.
    REQUIRE(arguments(0, true) == vector<string>{"-t", "4", "-f0", "-o", "asm", "reads.fq"});
    temp_file::remove(directory);
    temp_file::remove(bin);
}

TEST_CASE("A hifiasm run is well under way once its log says its first round of read correction "
          "ended", "[assembly_proposer]") {
    const string directory = temp_file::create_directory();
    const multipass::HifiasmAssembler hifiasm;
    SECTION("A run with no log yet is not") {
        REQUIRE(!hifiasm.well_under_way(directory));
    }
    SECTION("A run still in its first round is not") {
        ofstream(directory + "/hifiasm.log")
            << "[M::ha_analyze_count] lowest: count[5] = 0\n"
            << "[M::ha_pt_gen::12.564*3.28] ==> counted 1234 distinct minimizer k-mers\n";
        REQUIRE(!hifiasm.well_under_way(directory));
    }
    SECTION("A run whose first round ended is") {
        ofstream(directory + "/hifiasm.log")
            << "[M::ha_analyze_count] lowest: count[5] = 0\n"
            << "[M::ha_assemble::12.564*3.28@0.216GB] ==> corrected reads for round 1\n"
            << "[M::ha_assemble] # bases: 29682035; # corrected bases: 130244\n";
        REQUIRE(hifiasm.well_under_way(directory));
    }
    temp_file::remove(directory);
}


TEST_CASE("By the flank partition each stretch of a contig serves the one site of its unit it gives the most bases at",
          "[assembly_proposer][partition]") {
    auto use = [](size_t bases, vector<pair<int64_t, int64_t>> pieces) {
        return ContigUse{bases, std::move(pieces)};
    };
    SECTION("The bases and stretches a site takes from each contig are read from its alleles' pieces") {
        ScaffoldResult result;
        ScaffoldedAllele first;
        first.provenance = {{0, 100, true, "c+", 0, 100}, {100, 150, false, "called", 0, 50},
                            {150, 170, true, "d-", 5, 25}};
        ScaffoldedAllele second;
        second.provenance = {{0, 30, true, "c-", 0, 30}};
        result.alleles = {first, second};
        const map<string, ContigUse> taken = contig_uses(result, {{"c", 1000}, {"d", 100}});
        REQUIRE(taken.size() == 2);
        REQUIRE(taken.at("c").bases == 130);
        // Stretches of a contig read the other way are given on the contig as given.
        REQUIRE(taken.at("c").pieces == vector<pair<int64_t, int64_t>>{{0, 100}, {970, 1000}});
        REQUIRE(taken.at("d").bases == 20);
        REQUIRE(taken.at("d").pieces == vector<pair<int64_t, int64_t>>{{75, 95}});
    }
    SECTION("A contig whose same stretch two sites take stays at the one with more of its bases") {
        const vector<vector<string>> elsewhere = contigs_given_elsewhere(
            {{{"a", use(1000, {{0, 1000}})}, {"b", use(500, {{0, 500}})}},
             {{"a", use(2000, {{0, 2000}})}, {"c", use(100, {{0, 100}})}},
             {{"b", use(400, {{100, 500}})}}});
        REQUIRE(elsewhere == vector<vector<string>>{{"a"}, {}, {"b"}});
    }
    SECTION("On a tie the later site gives it up") {
        REQUIRE(contigs_given_elsewhere({{{"x", use(500, {{0, 500}})}}, {{"x", use(500, {{0, 500}})}}})
                == vector<vector<string>>{{}, {"x"}});
    }
    SECTION("A contig across two sites, each taking its own stretch, serves both") {
        REQUIRE(contigs_given_elsewhere({{{"x", use(5000, {{0, 5000}})}},
                                         {{"x", use(9000, {{4990, 14000}})}}})
                == vector<vector<string>>{{}, {}});
    }
}

TEST_CASE("The reads realigned at a site are all those with a record on its nodes",
          "[assembly_proposer]") {
    // The site has the nodes 2 and 3, of which the strands' walks take 2 only. Node 1 is near it.
    struct WithFloor : InMemorySiteReadSource {
        InMemorySiteReadSource below;
        void for_each_read_below_floor(const vector<pair<nid_t, nid_t>>& ranges,
                                       const function<void(const SiteRead&)>& iteratee) const override {
            below.for_each_read(ranges, iteratee);
        }
    } source;
    auto add = [&](const string& name, const vector<nid_t>& nodes, bool below = false) {
        Alignment aln;
        aln.set_name(name);
        aln.set_sequence(string(nodes.size() * 10, 'A'));
        aln.set_mapping_quality(below ? 0 : 60);
        for (const nid_t node : nodes) {
            Mapping* mapping = aln.mutable_path()->add_mapping();
            mapping->mutable_position()->set_node_id(node);
            Edit* edit = mapping->add_edit();
            edit->set_from_length(10);
            edit->set_to_length(10);
        }
        (below ? source.below : source).add(aln);
    };
    add("on_walk", {1, 2});
    add("off_walk", {3});
    add("near_only", {1});
    add("split", {3});
    add("split", {1});
    add("elsewhere", {9});
    multiset<string> names;
    for (const ReadRecord& record : records_near(source, {2, 3}, {1, 2})) {
        names.insert(record.name);
    }
    REQUIRE(names == multiset<string>{"off_walk", "on_walk", "split", "split"});
    // The reads below the floor are too, but where the read has a record there that passes.
    add("low", {2}, true);
    add("low_near_only", {1}, true);
    add("on_walk", {3}, true);
    add("near_only", {2}, true);
    multiset<pair<string, int32_t>> all;
    for (const ReadRecord& record : records_near(source, {2, 3}, {1, 2})) {
        all.emplace(record.name, record.mapping_quality);
    }
    REQUIRE(all == multiset<pair<string, int32_t>>{{"low", 0}, {"near_only", 0}, {"off_walk", 60}, {"on_walk", 60},
                                                   {"split", 60}, {"split", 60}});
    // A unit's own reads are of both, so that a unitig that only reads below the floor make is its own.
    unordered_set<string> own;
    map<string, bool> passes;
    for_each_unit_read(source, {{2, 2}}, [&](const SiteRead& read, bool passing) {
        own.insert(read.aln->name());
        passes[read.aln->name()] = passing;
    });
    REQUIRE(passes == map<string, bool>{{"low", false}, {"near_only", false}, {"on_walk", true}});
    REQUIRE(own_shares({{"low", "near_only"}, {"low", "elsewhere"}, {"on_walk"}}, own) == vector<double>{1.0, 0.5, 1.0});
}

TEST_CASE("A pool with more bases of reads than there can be is taken out whole", "[assembly_proposer]") {
    vector<PoolUnit> units(5);
    for (size_t u = 0; u < units.size(); ++u) {
        units[u].bases = 100 * (u + 1);
    }
    // 300 bases, the most there can be, and 700.
    vector<vector<size_t>> pools{{0, 1}, {2, 3}};
    const vector<vector<size_t>> oversized = take_oversized(pools, units, 300);
    REQUIRE(pools == vector<vector<size_t>>{{0, 1}});
    REQUIRE(oversized == vector<vector<size_t>>{{2, 3}});
}

TEST_CASE("Units are pooled where their reads' secondary records link them both ways, near each other",
          "[assembly_proposer][pool_links]") {
    // Units of 1,000 reads, on one path unless said otherwise, 1 Mb apart.
    auto unit = [](const string& name, int64_t start, const string& path = "chr") {
        return PoolUnit{.name = name, .reads = 1000, .path = path, .start = start, .end = start + 500'000};
    };
    vector<PoolLink> found;
    SECTION("Each way at the share or more, and near: pooled") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        const auto pools = pool_units(units, {{{0, 1}, 50}, {{1, 0}, 80}}, 0.05, 5'000'000, found);
        REQUIRE(pools == vector<vector<size_t>>{{0, 1}});
        REQUIRE(found.size() == 1);
        REQUIRE(found[0].linked);
        REQUIRE(found[0].distance == optional<int64_t>(1'000'000));
        REQUIRE(found[0].a_share == Approx(0.05));
        REQUIRE(found[0].b_share == Approx(0.08));
    }
    SECTION("The share is of the smaller unit's reads") {
        vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        units[1].reads = 400;
        const auto pools = pool_units(units, {{{0, 1}, 20}, {{1, 0}, 20}}, 0.05, 5'000'000, found);
        REQUIRE(pools.size() == 1);
        REQUIRE(found[0].a_share == Approx(0.05));
    }
    SECTION("One way only, a sink of another unit's reads: not pooled") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        const auto pools = pool_units(units, {{{0, 1}, 300}, {{1, 0}, 49}}, 0.05, 5'000'000, found);
        REQUIRE(pools.empty());
        REQUIRE(!found[0].linked);
        REQUIRE(found[0].why_not == "links below the share one way");
    }
    SECTION("Below the share both ways: not pooled") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        REQUIRE(pool_units(units, {{{0, 1}, 10}, {{1, 0}, 10}}, 0.05, 5'000'000, found).empty());
        REQUIRE(found[0].why_not == "links below the share both ways");
    }
    SECTION("Too far apart, or on another path: not pooled") {
        const vector<PoolUnit> far{unit("a", 0), unit("b", 5'500'001)};
        REQUIRE(pool_units(far, {{{0, 1}, 100}, {{1, 0}, 100}}, 0.05, 5'000'000, found).empty());
        REQUIRE(found[0].distance == optional<int64_t>(5'000'001));
        REQUIRE(found[0].why_not == "too far apart");
        const vector<PoolUnit> at_limit{unit("a", 0), unit("b", 5'500'000)};
        REQUIRE(pool_units(at_limit, {{{0, 1}, 100}, {{1, 0}, 100}}, 0.05, 5'000'000, found).size() == 1);
        const vector<PoolUnit> other{unit("a", 0), unit("b", 0, "chrX")};
        REQUIRE(pool_units(other, {{{0, 1}, 100}, {{1, 0}, 100}}, 0.05, 5'000'000, found).empty());
        REQUIRE(!found[0].distance);
        REQUIRE(found[0].why_not == "not on one reference path");
    }
    SECTION("Overlapping stretches are 0 apart") {
        REQUIRE(pool_distance_of(unit("a", 0), unit("b", 100)) == optional<int64_t>(0));
    }
    SECTION("No secondary records, no links: nothing pooled and nothing reported") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        REQUIRE(pool_units(units, {}, 0.05, 5'000'000, found).empty());
        REQUIRE(found.empty());
    }
    SECTION("Linked pairs pool as connected components; an unlinked pair in a chain does not split it") {
        // a-b and b-c are linked, a-c is not, d is linked to nothing it is near.
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000), unit("c", 3'000'000),
                                     unit("d", 60'000'000)};
        const auto pools = pool_units(units,
                                      {{{0, 1}, 100}, {{1, 0}, 100}, {{1, 2}, 100}, {{2, 1}, 100},
                                       {{0, 3}, 100}, {{3, 0}, 100}},
                                      0.05, 5'000'000, found);
        REQUIRE(pools == vector<vector<size_t>>{{0, 1, 2}});
        REQUIRE(found.size() == 3);
        // Pairs come in order: (a, b), (a, d), (b, c).
        REQUIRE(found[1].a == 0);
        REQUIRE(found[1].b == 3);
        REQUIRE(found[1].why_not == "too far apart");
        REQUIRE(found[2].linked);
    }
    SECTION("The audit line gives both ways, the distance and the outcome") {
        const vector<PoolUnit> units{unit("a", 0), unit("b", 1'500'000)};
        pool_units(units, {{{0, 1}, 50}, {{1, 0}, 80}}, 0.05, 5'000'000, found);
        REQUIRE(pool_link_line(units, found[0])
                == "[vg call] assembly: pool links a (1000 reads) and b (1000 reads): 50 reads of b with a "
                   "secondary on a (0.050 of the smaller unit's reads), 80 the other way (0.080); distance "
                   "1000000 bp on chr: pooled");
    }
}

TEST_CASE("Units are pooled by their reads' links both ways alone, wherever they are",
          "[assembly_proposer][pool_links]") {
    auto unit = [](const string& name, const string& path, int64_t start, size_t reads = 1000) {
        return PoolUnit{.name = name, .reads = reads, .path = path, .start = start, .end = start + 500'000};
    };
    vector<PoolLink> found;
    SECTION("On one path far apart, on two paths, and off every path: pooled") {
        const vector<PoolUnit> units{unit("a", "chr9", 0), unit("b", "chr9", 38'000'000),
                                     unit("c", "chr1", 0), unit("d", "chr14", 0),
                                     unit("e", "", 0), unit("f", "", 0)};
        const auto pools = pool_units(units,
                                      {{{0, 1}, 50}, {{1, 0}, 50}, {{2, 3}, 50}, {{3, 2}, 50},
                                       {{4, 5}, 50}, {{5, 4}, 50}},
                                      0.05, nullopt, found);
        REQUIRE(pools == vector<vector<size_t>>{{0, 1}, {2, 3}, {4, 5}});
        REQUIRE(pool_link_line(units, found[1])
                == "[vg call] assembly: pool links c (1000 reads) and d (1000 reads): 50 reads of d with a "
                   "secondary on c (0.050 of the smaller unit's reads), 50 the other way (0.050); distance "
                   "none, on chr1 and chr14: pooled");
    }
    SECTION("Links one way alone do not pool, however many") {
        const vector<PoolUnit> units{unit("a", "chr3", 0), unit("b", "chr13", 0)};
        REQUIRE(pool_units(units, {{{0, 1}, 1000}}, 0.05, nullopt, found).empty());
        REQUIRE(found[0].why_not == "links below the share one way");
        REQUIRE(pool_units(units, {{{0, 1}, 1000}, {{1, 0}, 49}}, 0.05, nullopt, found).empty());
    }
    SECTION("Units chain where each pair is at the share, and one link below it breaks the chain") {
        const vector<PoolUnit> units{unit("a", "chr1", 0), unit("b", "chr14", 0),
                                     unit("c", "chr22", 0, 400), unit("d", "chr21", 0)};
        map<pair<size_t, size_t>, size_t> links{{{0, 1}, 50}, {{1, 0}, 50}, {{1, 2}, 20},
                                                {{2, 1}, 20}, {{2, 3}, 20}, {{3, 2}, 20}};
        REQUIRE(pool_units(units, links, 0.05, nullopt, found) == vector<vector<size_t>>{{0, 1, 2, 3}});
        links[{1, 2}] = 19;
        REQUIRE(pool_units(units, links, 0.05, nullopt, found)
                == vector<vector<size_t>>{{0, 1}, {2, 3}});
    }
    SECTION("A unit with no reads is pooled with none") {
        const vector<PoolUnit> units{unit("a", "chr1", 0, 0), unit("b", "chr14", 0)};
        REQUIRE(pool_units(units, {{{1, 0}, 0}, {{0, 1}, 3}}, 0.05, nullopt, found).empty());
    }
}

TEST_CASE("A unit grows to where its assembly has what is called next to it", "[assembly_proposer][grown_units]") {
    std::minstd_rand random(5);
    auto bases = [&](size_t length) {
        string made;
        while (made.size() < length) {
            made += "ACGT"[random() / 7 % 4];
        }
        return made;
    };
    // Each query's longest stretches that a target has too, of those that a 50-mer of it at every
    // 50th base finds, made one where 200 bases or fewer are between them in both.
    const PathAligner align = [](const vector<NamedBases>& queries, const vector<NamedBases>& targets) {
        vector<PathHit> hits;
        for (const auto& [query, q] : queries) {
            for (const auto& [target, t] : targets) {
                for (size_t from = 0; from + 50 <= q.size();) {
                    const size_t at = t.find(q.substr(from, 50));
                    if (at == string::npos) {
                        from += 50;
                        continue;
                    }
                    size_t before = 0, after = 50;
                    while (before < std::min(from, at) && q[from - before - 1] == t[at - before - 1]) {
                        ++before;
                    }
                    while (from + after < q.size() && at + after < t.size() && q[from + after] == t[at + after]) {
                        ++after;
                    }
                    PathHit* last = hits.empty() ? nullptr : &hits.back();
                    if (last != nullptr && last->query == query && last->target == target
                        && last->target_from + from == last->query_from + at
                        && from - before <= last->query_to + 200) {
                        for (size_t i = last->query_to; i < from - before; ++i) {
                            if (q[i] != t[i - from + at]) {
                                last->differences_at.push_back(i);
                            }
                        }
                        last->differences = last->differences_at.size();
                        last->query_to = from + after;
                        last->target_to = at + after;
                        from += after;
                        continue;
                    }
                    hits.push_back(PathHit{.query = query, .query_length = q.size(), .query_from = from - before,
                                           .query_to = from + after, .target = target, .target_length = t.size(),
                                           .target_from = at - before, .target_to = at + after});
                    from += after;
                }
            }
        }
        return hits;
    };
    const string left = bases(20'000), right = bases(20'000);
    // Two strands of 300 and 400 called bases, whose flanks the assembly has all of.
    array<ScaffoldGuide, 2> guides{ScaffoldGuide{left, bases(300), right}, ScaffoldGuide{left, bases(400), right}};
    // It has them on a unitig that is read backwards.
    UnitigGraph graph;
    graph.unitigs = {{"utg1", reverse_complement(left + bases(350) + right)}};
    // Places 1,500, 4,200 and 9,000 bases from the bounds of both strands.
    array<vector<BoundCandidate>, 2> candidates;
    for (const size_t out : {1'500, 4'200, 9'000}) {
        candidates[0].push_back({out, {20'000 - out, 20'000 - out}});
        candidates[1].push_back({out, {20'300 + out, 20'400 + out}});
    }
    auto grown = [&](const vector<NamedBases>& contigs = {}) {
        return grown_to_assembly(graph, contigs, guides, candidates, align);
    };

    SECTION("It is left as it is where the flanks are the assembly's") {
        REQUIRE(!grown());
    }
    SECTION("It is left as it is where what is unlike the assembly is less than a path may end from the flank") {
        guides[0].after.replace(0, 900, bases(900));
        REQUIRE(!grown());
    }
    SECTION("Its end moves past what is unlike the assembly on either strand") {
        guides[0].after.replace(0, 2'100, bases(2'100));
        guides[1].after.replace(0, 4'000, bases(4'000));
        const array<string, 2> all{guides[0].before + guides[0].called + guides[0].after,
                                   guides[1].before + guides[1].called + guides[1].after};
        const auto made = grown();
        REQUIRE(made);
        REQUIRE(!made->moves[0]);
        REQUIRE(made->moves[1] == ScaffoldBoundPair{24'500, 24'600});
        for (int strand = 0; strand < 2; ++strand) {
            const ScaffoldGuide& guide = made->guides[strand];
            REQUIRE(guide.before + guide.called + guide.after == all[strand]);
            REQUIRE(guide.before.size() + guide.called.size() == (*made->moves[1])[strand]);
        }
        // One strand's flank is enough for a haplotype contig that has it, but not for the other.
        REQUIRE(grown({{"hap1", guides[0].after}}));
        REQUIRE(!grown({{"hap1", guides[0].after}, {"hap2", guides[1].after}}));
    }
    SECTION("So does its start, and both do") {
        guides[1].before.replace(20'000 - 1'200, 1'200, bases(1'200));
        guides[1].after.replace(0, 4'500, bases(4'500));
        const auto made = grown();
        REQUIRE(made);
        REQUIRE(made->moves[0] == ScaffoldBoundPair{18'500, 18'500});
        REQUIRE(made->moves[1] == ScaffoldBoundPair{29'300, 29'400});
        REQUIRE(made->guides[1].before == guides[1].before.substr(0, 18'500));
        REQUIRE(made->guides[1].called.size() == 1'500 + 400 + 9'000);
    }
    SECTION("It moves to where a flank is most like the assembly") {
        // A repeat of 5,600 bases next to 1,400 and before 1,500 that the assembly has not. There are more
        // bases alike beyond.
        guides[0].after.replace(0, 1'400, bases(1'400));
        guides[0].after.replace(7'000, 1'500, bases(1'500));
        REQUIRE(grown()->moves[1] == ScaffoldBoundPair{29'300, 29'400});
        // There are fewer where the assembly ends sooner.
        graph.unitigs[0].second = reverse_complement(left + bases(350) + right.substr(0, 13'000));
        REQUIRE(grown()->moves[1] == ScaffoldBoundPair{21'800, 21'900});
    }
    SECTION("It moves past bases that the assembly has and a flank lacks, though one alignment goes over them") {
        // They are 2,500 bases before the unit.
        graph.unitigs[0].second = reverse_complement(left.substr(0, 17'500) + bases(6'000) + left.substr(17'500)
                                                     + bases(350) + right);
        const PathAligner over_gaps = [&](const vector<NamedBases>& queries, const vector<NamedBases>& targets) {
            vector<PathHit> hits;
            for (const PathHit& hit : align(queries, targets)) {
                if (!hits.empty() && hits.back().query == hit.query && hits.back().target == hit.target
                    && hit.query_from <= hits.back().query_to + 20 && hit.target_from > hits.back().target_to) {
                    PathHit& last = hits.back();
                    last.differences_at.push_back(hit.query_from);
                    last.gaps.push_back({.at = hit.query_from, .bases = hit.target_from - last.target_to});
                    last.differences = last.differences_at.size();
                    last.query_to = hit.query_to;
                    last.target_to = hit.target_to;
                } else {
                    hits.push_back(hit);
                }
            }
            return hits;
        };
        const auto made = grown_to_assembly(graph, {}, guides, candidates, over_gaps);
        REQUIRE(made);
        REQUIRE(made->moves[0] == ScaffoldBoundPair{15'800, 15'800});
        REQUIRE(!made->moves[1]);
    }
    SECTION("It is not held by the unitig of the other strand") {
        // The second strand's flank is like the first's but for one base in 100 of 3,500 and one in 1,000
        // from there on. Its own unitig has none of these, and is unlike what is called next to the unit.
        string own = right;
        for (size_t at = 50; at < own.size(); at += at < 3'500 ? 100 : 1'000) {
            own[at] = own[at] == 'A' ? 'C' : 'A';
        }
        guides[1].after = own;
        graph.unitigs.emplace_back("utg2", left + bases(350) + bases(3'500) + own.substr(3'500));
        const auto made = grown();
        REQUIRE(made);
        REQUIRE(made->moves[1] == ScaffoldBoundPair{24'500, 24'600});
    }
    SECTION("It cannot where the assembly has nothing of a flank, or no place is far enough") {
        guides[0].after = bases(20'000);
        REQUIRE(!grown());
        guides[0].after = right;
        guides[0].after.replace(0, 10'000, bases(10'000));
        REQUIRE(!grown());
    }
    SECTION("The end of a chromosome is none") {
        for (ScaffoldGuide& guide : guides) {
            guide.after = bases(3'000);
            guide.path_ends = true;
        }
        REQUIRE(!grown());
        guides[1].before.replace(20'000 - 1'200, 1'200, bases(1'200));
        REQUIRE(grown()->moves[0] == ScaffoldBoundPair{18'500, 18'500});
    }
}

TEST_CASE("Units are grown where more of them have paths then, or cheaper ones", "[assembly_proposer][grown_units]") {
    auto paths = [](const vector<string>& declined, double cost, const string& all = "") {
        PoolPaths made{.cost = cost, .declined = all};
        for (const string& why : declined) {
            made.units.push_back(UnitPaths{.declined = why});
        }
        return made;
    };
    REQUIRE(better_paths(paths({""}, 1'400.0), paths({""}, 1'900.0)));
    REQUIRE(!better_paths(paths({""}, 1'900.0), paths({""}, 1'900.0)));
    REQUIRE(!better_paths(paths({""}, 1'900.1), paths({""}, 1'900.0)));
    REQUIRE(better_paths(paths({""}, 20.0), paths({"nopath"}, 0.0)));
    REQUIRE(better_paths(paths({"", ""}, 90.0), paths({"", "one-path"}, 40.0)));
    // A pair is not given up, and none is no better than none.
    REQUIRE(!better_paths(paths({"nopath"}, 0.0), paths({""}, 1'900.0)));
    REQUIRE(!better_paths(paths({"nopath"}, 0.0), paths({"one-path"}, 1'900.0)));
    REQUIRE(better_paths(paths({"", ""}, 90.0), paths({}, 0.0, "undecided")));
    REQUIRE(!better_paths(paths({}, 0.0, "undecided"), paths({"", ""}, 90.0)));
}

TEST_CASE("Groups that share a unit are one pool", "[assembly_proposer][pool_links]") {
    REQUIRE(united({}, 3).empty());
    REQUIRE(united({{1}, {}}, 3).empty());
    REQUIRE(united({{3, 1}, {4, 2}, {5, 3}}, 6) == vector<vector<size_t>>{{1, 3, 5}, {2, 4}});
}

TEST_CASE("A unit accounts for the share of each unitig that its own reads are",
          "[assembly_proposer][pool_links]") {
    REQUIRE(own_shares({{"a", "b"}, {"c", "d", "a", "e"}, {"c"}, {}}, {"a", "b"})
            == vector<double>{1.0, 0.25, 0.0, 0.0});
}

TEST_CASE("What both paths of a pair take is found on each allele, whichever way round", "[assembly_proposer]") {
    auto taken = [](size_t from, size_t to, const string& source, int64_t source_from) {
        return ScaffoldInterval{.from = from, .to = to, .from_contig = true, .source = source,
                                .source_from = source_from, .source_to = source_from + (int64_t)(to - from)};
    };
    const ScaffoldInterval called{.from = 900, .to = 950, .source = "called"};
    const vector<ScaffoldInterval> first{taken(0, 100, "a+", 0), taken(100, 300, "s+", 0), taken(300, 400, "t+", 0),
                                         taken(400, 900, "b+", 0), called, taken(950, 990, "h+", 0)};
    REQUIRE(shared_stretches({first, {taken(0, 500, "c+", 0), taken(500, 700, "d-", 0), called}}).empty());
    // Two of them one after the other on both are one stretch. Of a contig, other parts are not the same.
    vector<PhaseBreak> shared = shared_stretches({first, {taken(0, 50, "c+", 0), taken(50, 250, "s+", 0),
                                                          taken(250, 350, "t+", 0), taken(350, 390, "h+", 1'000)}});
    REQUIRE(shared.size() == 1);
    REQUIRE((shared[0].stretch[0] == pair<size_t, size_t>(100, 400) && shared[0].stretch[1] == pair<size_t, size_t>(50, 350)));
    shared = shared_stretches({first, {taken(0, 50, "c+", 0), taken(50, 250, "s-", 0)}});
    REQUIRE(shared.size() == 1);
    REQUIRE((shared[0].stretch[0] == pair<size_t, size_t>(100, 300) && shared[0].stretch[1] == pair<size_t, size_t>(50, 250)));
}

TEST_CASE("Two unitigs that each could go on to either of two others are a place the strands could cross",
          "[assembly_proposer][unit_path]") {
    auto path = [](const string& before, const string& after, size_t length, int64_t overlap) {
        ScaffoldedAllele allele;
        allele.provenance = {ScaffoldInterval{.from = 0, .to = length, .from_contig = true, .source = before,
                                              .source_from = 0, .source_to = (int64_t)length},
                             ScaffoldInterval{.from = length, .to = 2 * length, .from_contig = true, .source = after,
                                              .source_from = overlap, .source_to = overlap + (int64_t)length}};
        return allele;
    };
    auto crossings = [&](const vector<UnitigLink>& links) {
        array<optional<ScaffoldedAllele>, 2> alleles{path("u1+", "u3-", 50'000, 9'000), path("u2+", "u4+", 60'000, 8'000)};
        mark_crossings(alleles, links);
        return open_crossings({alleles[0]->provenance, alleles[1]->provenance});
    };
    // One of the links is given from the other side.
    vector<UnitigLink> links{{"u1", false, "u3", true, 9'000}, {"u2", false, "u4", false, 8'000},
                             {"u4", true, "u1", true, 9'000}, {"u2", false, "u3", true, 8'000}};
    const vector<PhaseBreak> found = crossings(links);
    REQUIRE(found.size() == 1);
    REQUIRE((found[0].stretch[0] == pair<size_t, size_t>(41'000, 50'000) && found[0].stretch[1] == pair<size_t, size_t>(52'000, 60'000)));
    links.pop_back();
    REQUIRE(crossings(links).empty());
}

TEST_CASE("Reads that no unit of the call has are links to a partner outside it",
          "[assembly_proposer][pool_links]") {
    // "in" is a read of the second unit, and "own" of the first itself.
    REQUIRE(links_outside({{"in", "own", "out1", "out2"}, {"own"}}, {{"own"}, {"in"}})
            == vector<size_t>{2, 0});
    REQUIRE(outside_link_line(PoolUnit{.name = "a", .reads = 40}, 2)
            == "[vg call] assembly: pool links a (40 reads): partner outside this call: 2 reads that no "
               "unit of this call has have a secondary on it (0.050 of its reads)");
}
}
}

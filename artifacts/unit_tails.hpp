#ifndef VG_ARTIFACTS_UNIT_TAILS_HPP_INCLUDED
#define VG_ARTIFACTS_UNIT_TAILS_HPP_INCLUDED

/** \file
 * The ends of unitigs that one read alone holds, left off where reads join what is before them to
 * another unitig.
 *
 * An assembler lays a unitig out to the end of its last read. Where that read is chimeric, or full of
 * errors there, the unitig's last bases are of nowhere near it. No other unitig overlaps them, so the
 * assembler links the end to nothing, though without them it would overlap the unitig that is next to
 * it. Paths then have to go some other way, as through the other parent's.
 */

#include <array>
#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "join_reads.hpp"
#include "unit_path.hpp"

namespace vg::multipass {

using namespace std;

/// An overlap that the end of a unitig has only without its tail, and what the reads say of it.
struct TailOverlap {
    /// The two unitigs, with the way round they are: the end of the first is on the start of the second.
    string from;
    string to;
    /// What is left off the end of the first, and off the start of the second.
    size_t from_tail = 0;
    size_t to_tail = 0;
    size_t bases = 0;
    size_t differences = 0;
    /// How many other lengths the same two ends overlap by, as they do in a tandem repeat, each as good as an
    /// overlap has to be. Nothing here says which is the right one, so there is no join where there are any.
    size_t other_lengths = 0;
    /// How many unitigs the first's end overlaps or is linked to, or the second's start where those are more,
    /// without those that another of them goes on with.
    /// There are two strands to go on along, so with more than two it is a repeat's, whose copies the reads
    /// tell apart too poorly for any of them to be a join.
    size_t partners = 1;
    /// The reads that fit the two joined as well as they do anything, and run on both sides of where the
    /// second starts on the first, and of where the first ends on the second. They need not go across the
    /// whole overlap, which can be longer than any.
    array<size_t, 2> across{};
    /// A link of the assembler's to the same end of the second unitig. The first has none, or it would have
    /// no tail.
    struct Rival {
        string from;
        string to;
        size_t bases = 0;
        /// Of the reads that go across this link's overlap, those that fit the two joined better, and those
        /// that fit the link better.
        size_t join = 0;
        size_t link = 0;
    };
    vector<Rival> rivals;
    /// What the reads say that go across the whole overlap, or do not.
    OverlapReads reads;

    /// Whether nothing but reads can say if it is a join: it is the only overlap of the two ends, and
    /// neither has more partners than there are strands.
    bool clear() const { return other_lengths == 0 && partners <= 2; }

    /// Whether the overlap can be a join: it is `clear`, `TAIL_READS` reads or more are at each end of it, and
    /// as many fit it better than each rival. How many fit the rival better does not count: where the strands
    /// meet in one unitig both are right, and each has about half of the reads.
    bool borne_out() const;
    /// Whether it is one: reads also go across all of it, as they have to where no tail is left off
    /// (`OverlapReads::vouched`).
    bool taken() const { return borne_out() && reads.vouched(); }
    /// Whether the reads leave it open, which they do wherever it is longer than they are: those at its ends are
    /// also there where the two end in copies of a repeat. It is not open where they say that it is none
    /// (`OverlapReads::refuted`).
    bool open() const { return borne_out() && !reads.vouched() && !reads.refuted(); }
    /// Whether it is open and in no graph, as a join that is taken is at one of its ends.
    bool kept_out = false;
};

/// The most bases at a unitig's end that one read alone may hold without them being a tail.
constexpr size_t MOST_TAIL = 1'000;
/// The least reads at each end of an overlap, and that fit it better than each rival, for it to be a join.
constexpr size_t TAIL_READS = 3;

/// The most sets of open joins that are looked at. Where there are more, none are, and it is reported.
constexpr size_t MOST_OPEN_SETS = 16;

/// Return the largest sets of the joins numbered from 0 to `joins` in which no two are `at_one_end` of a unitig, as
/// an end goes on to one other at most, each in order. Return nothing where there are more than `most` of them.
optional<vector<vector<size_t>>> sets_of_joins(size_t joins, const function<bool(size_t, size_t)>& at_one_end,
                                               size_t most = MOST_OPEN_SETS);

/// Some joins, and what each unitig is without for them.
struct TailJoins {
    vector<UnitigGraph::TailJoin> joins;
    vector<array<size_t, 2>> cut;
};

/// Return `graph`, as `joins` was made of, without those tails and with those joins.
UnitigGraph without_tails(const UnitigGraph& graph, const TailJoins& joins);

/// A graph of unitigs without the tails that keep joins out.
struct TailGraphs {
    /// With the joins that reads go across (`TailOverlap::taken`).
    UnitigGraph graph;
    /// The same joins and those that they leave open too (`TailOverlap::open`): one for each of the largest sets
    /// of them in which no two are at one end of a unitig, as an end goes on to one other at most. Each is for a
    /// graph of its own, which is made when it is looked at, as a graph has all the unitigs' bases.
    vector<TailJoins> with_open;
    /// How many such joins there are, without those that are `TailOverlap::kept_out`.
    size_t open = 0;
};

/// The same, and what was looked at.
struct WithoutTails : TailGraphs {
    /// How many ends without links the layout has one read alone at, how many of these may overlap another
    /// unitig without it and do not with it, of how many of those the reads bear out that it is a tail, and
    /// how many of these overlap no other unitig without it.
    size_t looked_at = 0;
    size_t near = 0;
    size_t tails = 0;
    size_t alone = 0;
    vector<TailOverlap> overlaps;
    /// Why not all of them were looked at, if so. Then none is left off but for a join that reads go across.
    string stopped;
};

/**
 * Return `graph` with the tails left off that keep two unitigs from being joined.
 *
 * Only ends that may then overlap another unitig are looked at with the reads, of which there are many.
 * An end that the assembler links to nothing has a tail where, of the reads that `align_reads` puts
 * there, one alone goes on for more than `MOST_TAIL` bases from the furthest that the others reach, each
 * overlapping those before it. `align` then says which unitigs the end overlaps without its tail, as
 * `trace_unit` finds overlaps. One that reads vouch for (`TailOverlap::taken`) is in
 * `UnitigGraph::tail_joins`, and both unitigs are without their tails there. One that they leave open is so in
 * graphs of `TailGraphs::with_open` alone: whether it is right is for the paths to show. All else is as it was: an end
 * that overlaps another unitig with its tail keeps it, as does one of a unitig with little else.
 *
 * `options.joining_reads` are the reads. Without them, or without `UnitigGraph::lone`, nothing is done.
 */
WithoutTails without_tails(const UnitigGraph& graph, const PathAligner& align, const PathAligner& align_reads,
                           const UnitPathOptions& options);

/// Return the lines, each after `about`, that say what `found` has: how many ends were looked at, and each
/// overlap, taken or not. There are none where there was nothing to look at.
string tail_lines(const WithoutTails& found, const string& about);

/// Return which of the units of a pool keep the paths they chose with open joins, given how many times (`UnitPaths::taken`)
/// each unit's paths `without` them take each unitig, and those `chosen`, if any. Each unit chose alone, and together
/// they can take a unitig more than twice, though there are two strands. Then those that chose and take it go back to
/// their paths without, until there is no such unitig; `report` is called with each and the units that go back for it.
vector<char> keeping_choices(const vector<map<string, size_t>>& without, const vector<optional<map<string, size_t>>>& chosen,
                             const function<void(const string&, const vector<size_t>&)>& report);

/// An assembly's graph without its tails, which is looked for once, however many units and sites have paths
/// through it.
class TrimmedGraph {
public:
    /// Return what `make` returned the first time that it returned anything, with the `UnitigGraph::share` of
    /// `whole`, the graph with its tails. Where it returns nothing, as it failed, return `whole`.
    TailGraphs of(const UnitigGraph& whole, const function<optional<TailGraphs>()>& make) {
        if (!made) {
            made = make();
        }
        TailGraphs graphs = made ? *made : TailGraphs{.graph = whole};
        graphs.graph.share = whole.share;
        return graphs;
    }

private:
    optional<TailGraphs> made;
};

}

#endif

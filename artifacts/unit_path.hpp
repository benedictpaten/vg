#ifndef VG_UNIT_PATH_HPP_INCLUDED
#define VG_UNIT_PATH_HPP_INCLUDED

/** \file
 * The alleles of an assembled unit, a site or a run of sites made one, as two paths through its
 * contig graph, from the flank before the unit to the flank after it.
 *
 * The nodes of the graph are the unitigs the reads were assembled into. Its edges are the
 * assembler's overlaps between them and the stretches of haplotype contigs that bridge them. The
 * strands' called flanks are where paths start and stop. Haplotype contigs are not nodes: over the
 * copies of a repeat they can join the two haplotypes, or leave a piece of one out, while the
 * unitigs are still right, as a unitig ends where the reads do not say how to go on. What says it
 * here is that there are two strands, that each has to cross the whole unit, and that together they
 * have to account for what was assembled. The paths use no base called at the unit, nor the
 * reference. Where each strand has one contig from flank to flank, each path is that contig.
 *
 * The shorter the reads, the more often the two strands' unitigs meet in one that both have. Nothing
 * here says which strand goes on which way from there. That is a matter of phase and not of what the
 * alleles hold, so all such pairs of paths are one answer, the flow of two through the graph, and
 * the cheapest flow is found, rather than the best among paths listed one by one. `cheapest_paths`
 * finds it, with what the next cheapest would cost.
 */

#include <array>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "contig_scaffold.hpp"
#include "join_reads.hpp"
#include "string_aligner.hpp"

namespace vg::multipass {

using namespace std;

/// A sequence and its name.
using NamedBases = pair<string, string>;

/// An overlap between the ends of two unitigs, as an L line of a GFA gives it.
struct UnitigLink {
    string from;
    bool from_reverse = false;
    string to;
    bool to_reverse = false;
    size_t overlap = 0;
};

/// The unitigs of an assembly, the overlaps between them, and the reads they are made of.
struct UnitigGraph {
    vector<NamedBases> unitigs;
    vector<UnitigLink> links;
    /// How many reads each unitig is laid out from. A read is in one unitig.
    vector<size_t> reads;
    /// How many reads of one haplotype start at a base, on average.
    double read_starts = 0.0;
    /// The share of each unitig that the unit has to account for, where the reads are of more units
    /// than it: leaving a unitig out costs this much of what it would. Empty where it is all of each.
    vector<double> share;
    /// How many bases at the start and at the end of each unitig it is laid out over one read alone. That
    /// leaves out reads that lie within another. Empty where it is not known.
    vector<array<size_t, 2>> lone;
    /// An overlap that reads vouch for, of a unitig's end whose tail has been left off (`without_tails`).
    struct TailJoin {
        UnitigLink link;
        size_t differences = 0;
        /// Whether the second one's start is without a tail too.
        bool to_tail = false;
    };
    /// These are steps, as links are not, and no other overlap of an end without its tail is.
    vector<TailJoin> tail_joins;
    /// The bases left off the start and the end of each unitig, or empty where none are.
    vector<array<size_t, 2>> cut;
};

/// An alignment of a query to the forward strand of a target.
struct PathHit {
    string query;
    size_t query_length = 0;
    size_t query_from = 0;
    size_t query_to = 0;
    string target;
    size_t target_length = 0;
    size_t target_from = 0;
    size_t target_to = 0;
    /// The mismatches, and the insertions and deletions of 5 bases or more, each one difference.
    size_t differences = 0;
    /// Where on the query each of them is, in order.
    vector<size_t> differences_at;
    /// An insertion or deletion of them: where on the query it is, how many bases it has, and whether the
    /// query has them, from there on, and the target does not.
    struct Gap {
        size_t at = 0;
        size_t bases = 0;
        bool on_query = false;
    };
    /// These in order.
    vector<Gap> gaps;

    /// How many differences there are from `from` to before `to` on the query, where each `FLANK_LIKE` bases
    /// that one of the two has and the other lacks are one more.
    size_t charged(size_t from, size_t to) const;

    /// How many bases of the query from `from` to before `to` the target has too, less `FLANK_LIKE` for each
    /// difference there, as `charged` counts them, or 0 where that is less.
    size_t like(size_t from, size_t to) const;

    /// The stretch of the query, from its first base to one past its last, that is like the target: the
    /// one with the most bases less `FLANK_LIKE` for each difference in it, as `charged` counts them. Bases that
    /// the target does not have are not like it.
    pair<size_t, size_t> alike() const;
};

/// Two sequences are alike where they have one difference in this many bases or fewer: a flank and the
/// unitig that has it. What is called of a strand has one in 100 where it is wrong, and one in thousands
/// where it is right.
constexpr size_t FLANK_LIKE = 500;

/// Aligns queries to targets, forward strands only, and gives the hits of each query in turn, each
/// target it has several in too. Throws `std::runtime_error` where it cannot.
using PathAligner = function<vector<PathHit>(const vector<NamedBases>& queries,
                                             const vector<NamedBases>& targets)>;

/// The program that `minimap2_aligner` runs, found on PATH.
constexpr const char* PATH_ALIGNER_PROGRAM = "minimap2";

/// Return an aligner that runs minimap2 on `threads` threads, in `directory`.
PathAligner minimap2_aligner(const string& directory, int threads);

/// Return one like it for queries that are reads, HiFi ones or ONT ones. It gives a read's hits that are nearly
/// as good as its best.
PathAligner minimap2_read_aligner(const string& directory, int threads, bool hifi);

/// The set values of `trace_unit`.
struct UnitPathOptions {
    /// The least bases of an alignment that places a unitig or a flank on a contig, or a flank on a
    /// unitig.
    size_t min_overlap = 5'000;
    /// The most bases beyond an alignment at an end it should reach.
    size_t end_slack = 1'000;
    /// The bases of a unitig's end that are aligned to place it on contigs and other unitigs.
    size_t tip = 20'000;
    /// The bases of a flank by which a unitig is judged to hold it. The whole flank then says which
    /// strand's it is.
    size_t near_flank = 100'000;
    /// The most bases a haplotype contig fills between two unitigs, or the called strand between a
    /// path and the end of a chromosome.
    size_t max_bridge = 300'000;
    /// Whether paths are taken that, at the end of a chromosome, give a strand an allele shorter than
    /// what is called of it by more than `max_bridge`, as the unassembled short arms of the
    /// acrocentric chromosomes do. What is called there is mostly fill.
    bool short_arms = true;
    /// The repeat of the telomeres, read towards the end of the chromosome, or empty. Where a unit is at
    /// the end of a chromosome, its paths are taken only where both alleles end in a telomere, of the
    /// unitigs' own bases (`ends_in_telomere`): the reads say nothing else of whether a unitig's end is
    /// the chromosome's. It is all that is known here of the organism.
    string telomere;
    /// The reads that the unitigs are assembled from, or empty. Where the ends of two unitigs overlap that
    /// the assembler links to nothing, only these say whether the two are next to each other or hold copies
    /// of a repeat: the overlap is a step only where they go across it (`OverlapReads::vouched`).
    ReadSource joining_reads;
    /// The most bases of these that are aligned at once, where they are aligned. The aligner holds them, both
    /// ways round.
    size_t reads_at_once = 50'000'000;
    /// Whether paths may have gaps, two in all, between the ends of any unitigs. These are not
    /// alleles to call: they say how far the graph carries the paths from each flank, where none goes
    /// from flank to flank. Nothing is declined as one path, nor filled in, then.
    bool gaps = false;
};

/// An overlap of the ends of two unitigs that the assembler links to nothing, and what the reads say of
/// it. The two are named with the way round they are.
struct UnlinkedOverlap {
    string from;
    string to;
    size_t bases = 0;
    size_t differences = 0;
    OverlapReads reads;
};

/// The alleles of a unit's two strands, and how good the pair of paths is.
struct UnitPaths {
    /// Each strand's allele, as the scaffolder gives one, all of it from unitigs and contigs but for
    /// fill at the end of a chromosome. Both
    /// are set where there is a pair of paths.
    array<optional<ScaffoldedAllele>, 2> alleles;
    /// Where in each allele the gaps are, with `UnitPathOptions::gaps`.
    array<vector<size_t>, 2> gaps;
    /// What each path costs: its flank fits, before the unit and after it, and its steps.
    struct Costs {
        array<double, 2> flanks{};
        double steps = 0.0;
        size_t taken = 0;
    };
    array<Costs, 2> costs;
    /// What the pair costs, and what no pair costs less than. They are the same where it is certain
    /// that none is cheaper.
    double cost = 0.0;
    double least = 0.0;
    /// Whether it is certain that no pair is cheaper, or that there is none. Where it is not, the alleles
    /// are those of the cheapest pair that was found, and `cost` less `least` is what a cheaper one could
    /// save at most. They are never `ScaffoldedAllele::one_piece` then.
    bool proved = false;
    /// How much dearer the next cheapest pair is, where that is no more than one read or difference,
    /// and otherwise infinity.
    double margin = std::numeric_limits<double>::infinity();
    /// How many steps and flank fits the pair takes.
    size_t joins = 0;
    /// What is as good but for one read or difference, of three kinds. Each is a count of what of the
    /// pair is open so.
    ///
    /// The strands can change tails: where both take the same unitigs, or where each of two unitigs
    /// can go on to either of two others. Or they can exchange what is between two stretches that both
    /// take, which no flank says anything of. The alleles have the same sequence then, and which strand
    /// goes on which way is not known.
    size_t open_phase = 0;
    /// The same unitigs can be joined in another order than that.
    size_t open_order = 0;
    /// A unitig can be taken once more, or once less, and how long these unitigs are. Only this and
    /// `open_order` are a reason to doubt what sequence the alleles have.
    size_t open_unitigs = 0;
    size_t open_bases = 0;
    /// Another pair that is as good but for one read or difference, and where these paths differ from it.
    /// It is for the report: nothing is decided by it.
    struct OpenPair {
        /// What the other pair is: the same unitigs joined another way, by the strands changing tails or in
        /// another order, or a unitig taken less often than here, or more often.
        enum class Kind { phase, order, fewer, more };
        /// A place on a strand's path.
        struct Place {
            int strand = 0;
            /// Which unitig of the path it is (`ScaffoldInterval::place`): that one itself, or the join
            /// before it, or, where `after`, the end of the path after it.
            size_t unitig = 0;
            bool after = false;
            /// The unitigs there, with the way round they are.
            string names;
        };
        Kind kind = Kind::phase;
        /// How much more it costs.
        double dearer = 0.0;
        /// The unitig that it takes less often or more often.
        string unitig;
        /// Where that is on these paths, which may be nowhere for one that is to be taken more often.
        vector<Place> copies;
        /// The joins, and the ends at a flank, that these paths have and it has not. One that they have
        /// twice and it has once is here twice, as nothing says which of the two it is.
        vector<Place> joins;
    };
    /// Each such pair that the search came to, once.
    vector<OpenPair> open_pairs;
    /// With `trace_units`, how many stretches of this unit's paths could as well be another unit's: a
    /// path of each takes the same two unitigs, and goes from the one to the other its own way. The
    /// two ways could change places, for the same cost and other alleles. And how long this unit's
    /// are. What the reads say of these is not in the graph.
    size_t open_shared = 0;
    size_t open_shared_bases = 0;
    /// The cost of the pair's dearest step or flank fit.
    double worst = 0.0;
    /// The share of what the unitigs hold, reads and differences, that is in neither allele.
    double unused = 0.0;
    /// At the end of a chromosome, how much of what is called of each strand past its allele's end was
    /// neither assembled nor filled in, because it is more than `UnitPathOptions::max_bridge` or the
    /// allele's end is on nothing that is called.
    array<size_t, 2> left_out{};
    /// How many times the two paths take each unitig that they do, by its name, those on the flanks too.
    map<string, size_t> taken;
    /// How many unitigs neither path takes, and their bases.
    size_t left_unitigs = 0;
    size_t left_bases = 0;
    /// Of these, the name and the length of each that no overlaps of the assembler's join to a unitig
    /// that holds a flank. It may be of the unit, past a stretch without reads, or of elsewhere in the
    /// genome.
    vector<pair<string, size_t>> apart;
    /// An allele's end at the end of a chromosome that is in no telomere (`UnitPathOptions::telomere`).
    struct BareEnd {
        int strand = 0;
        /// 0 for the start of the chromosome and 1 for its end.
        int side = 0;
        /// How many bases there are from the allele's end to the end of the nearest unitig that ends in a
        /// telomere, over the assembler's overlaps, or none where they lead to no such unitig.
        optional<size_t> to_telomere;
        /// How many ends of unitigs are in a telomere.
        size_t telomeres = 0;
    };
    vector<BareEnd> bare_ends;
    /// The overlaps of ends without links, with `UnitPathOptions::joining_reads`. Of `trace_unit` only: those
    /// of units traced together are in `PoolPaths`.
    vector<UnlinkedOverlap> unlinked;
    /// Whether both strands take the same path, as at a homozygous site.
    bool one_path = false;
    /// Why there are no alleles, or empty where there are: `nopath` where a strand has no path,
    /// `undecided` where the search ended without any and
    /// without it being certain that there are none,
    /// or `one-path` where the strands have only one between them, so that nothing says whether the
    /// site is homozygous or the graph lacks the other strand's, or `short-arm` where
    /// `UnitPathOptions::short_arms` is not set, or `no-telomere` where there are `bare_ends`.
    string declined;
};

/// Return a line for each of the `open_pairs` of `paths`, each after `about`, with where on their alleles,
/// as these are now, each join and unitig is: a join as the overlap before it.
string open_lines(const UnitPaths& paths, const string& about);

/// Return whether `bases` end in a telomere of the repeat `motif`: some 1,000 bases of them, of which the
/// first is among the last 5,000 or so, are copies of `motif` for half or more. What comes after may be the
/// bases that an assembler adds to a chromosome's end.
bool ends_in_telomere(const string& bases, const string& motif);

/// Number the places where the paths of `alleles`, with their provenance, go on from two unitigs to two
/// others and `links` allow the other way round too (`ScaffoldInterval::crossing`). The strands take no
/// unitig there that says which goes on which way.
void mark_crossings(array<optional<ScaffoldedAllele>, 2>& alleles, const vector<UnitigLink>& links);

/**
 * Return the paths of the two strands of a unit through `graph`.
 *
 * `contigs` are the assembly's haplotype contigs, and `guides` the strands' called bases, of which
 * only the flanks are used. The two paths are those that cost least in all. A cost is a number of
 * differences, or of reads that should be there and are not:
 *
 * - A unitig that neither path takes costs the reads it is made of, in proportion to how much of it
 *   is unlike the flanks, and the differences that it alone has: its 31-mers in no other unitig and
 *   not in the flanks, over 31. Together the paths take
 *   a unitig twice at most.
 * - An overlap costs the reads that should have made it as long as the longest of either end: where
 *   an end has a longer overlap, reads that span it are lacking.
 * - An overlap that the assembler does not give, found by aligning the unitigs' ends, costs what
 *   one that it gives would, its differences, and 1. It is as long as the shortest that the
 *   assembler gives for each end, but for `UnitPathOptions::end_slack`, as copies of a repeat have
 *   ends that overlap by less. There is none where the assembler gives neither end any.
 *   Its differences are those along all of it, where it is longer than `UnitPathOptions::tip` too.
 * - A bridge, where a contig holds the end of a unitig and, further on, the start of the next, costs
 *   the same for its overlap, or for its gap as an overlap of less than nothing, the differences of
 *   the two ends to the contig, and 1. The contig's bases go in the gap. There is none between
 *   unitigs that the assembler links.
 * - A flank fit, at either end, costs the differences between the unitig and the nearest
 *   `UnitPathOptions::near_flank` bases of the strand's flank, 10 kb over the bases aligned, one for each
 *   `FLANK_LIKE` bases of the flank that the unitig goes on for and lacks, or has and the flank lacks, and
 *   how many more differences the unitig has to the whole of this strand's flank than to that of the
 *   other's. Where a contig holds the end of the flank and, further on, the near end of a unitig, it
 *   bridges the two as it does two unitigs.
 * - Flanks of both strands under `UnitPathOptions::min_overlap` long, as at the end of a chromosome,
 *   place no unitig. A path then ends with any unitig, and costs the reads that go on past it, as many as its
 *   longest overlap there holds. Where it stops short of what is called of the strand by
 *   `UnitPathOptions::max_bridge` or less, that is filled in as called, and marked as fill. With
 *   `UnitPathOptions::telomere`, the paths are declined where an allele does not end in one there.
 *
 * Where both paths take a unitig, the tails after it go to the strands so that a path takes as
 * little as can be twice, and then so that each strand's flank after the unit fits best.
 */
UnitPaths trace_unit(const UnitigGraph& graph, const vector<NamedBases>& contigs,
                     const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
                     const UnitPathOptions& options = {});

/// The paths of several units through one graph.
struct PoolPaths {
    /// Those of each unit, in the order they were given. What a unit's `cost` counts is its own paths'
    /// steps and flank fits, without what is left out. `margin` and what is open count the other
    /// answers in which this unit's paths are others. `unused`, `left_unitigs`, `left_bases` and
    /// `apart` are of the unitigs that no unit's paths take, and the same for all.
    vector<UnitPaths> units;
    /// What all the paths and what is left out cost, and what no other answer costs less than.
    double cost = 0.0;
    double least = 0.0;
    bool proved = false;
    /// How much dearer the next cheapest answer is, as in `UnitPaths`, and how much of this one is open.
    double margin = std::numeric_limits<double>::infinity();
    size_t open_unitigs = 0;
    size_t open_bases = 0;
    /// How many unitigs the paths of more than one unit take, and their bases.
    size_t shared_unitigs = 0;
    size_t shared_bases = 0;
    /// What the search used of its budget, how many matchings it made, and how many units each group has
    /// that it searched apart from the others. They are set where it ended without an answer too.
    double spent = 0.0;
    size_t matchings = 0;
    vector<int> groups;
    /// The overlaps of ends without links, with `UnitPathOptions::joining_reads`.
    vector<UnlinkedOverlap> unlinked;
    /// Why no unit has paths here, or empty: `nopath` where no unit has any, `crowded` where units have
    /// paths alone but not together, taking no unitig more than twice, or `undecided` where that is not
    /// certain of some. Units are declined so one by one too, where others that share no unitig with
    /// them have paths. Tracing each alone is what is left to do then.
    string declined;
};

/**
 * Return the paths of several units, assembled together, through the one graph of their unitigs.
 *
 * It is `trace_unit` but for all of them at once. A unitig is left out, and costs what it holds, only
 * where no path of any unit takes it. All the paths together take a unitig twice at most. A path goes
 * from a flank of its unit to one of the same unit. So one unit's paths have no reason to go through
 * what another's account for.
 *
 * `guides` has each unit's two strands. What is like any unit's flank counts as outside of them all, so
 * a flank has to stop where another unit of these starts.
 *
 * A unit that has no paths alone is `nopath`, or `undecided` where that is not certain, and the others
 * are traced without it. Its unitigs are
 * among those left out then, and the others' paths may go through them for that: `declined` of such a
 * unit says that the rest are to be doubted as much as if each had been traced alone.
 */
PoolPaths trace_units(const UnitigGraph& graph, const vector<NamedBases>& contigs,
                      const vector<array<ScaffoldGuide, 2>>& guides, const PathAligner& align,
                      const UnitPathOptions& options = {});

/// The runs of one base of some length or more in alleles, by where their lengths come from
/// (`keep_called_run_lengths`).
struct RunLengthCounts {
    /// The length called is the one assembled.
    size_t same = 0;
    /// The length called replaced the one assembled.
    size_t taken = 0;
    /// The called strands do not say, so the length is the one assembled.
    size_t left = 0;

    /// Add `other`'s counts to these.
    RunLengthCounts& operator+=(const RunLengthCounts& other);

    /// Take `other`'s counts off these.
    RunLengthCounts& operator-=(const RunLengthCounts& other);
};

/**
 * Return `allele` with the lengths called for its runs of `min_run` or more of one base, which the
 * assembler's reads miscount.
 *
 * `called` holds what the two strands are called as across the unit, with an N where the call says
 * nothing, and `alignments` the alignment of each to `allele`. A called strand has a run where it has
 * nothing but the run's base between bases that match those on either side of it. Where both have it
 * at one length, that is its length. Where they do not agree, it is that of the called strand that
 * the allele is of there: the one it has the base of, and not the other's, at the nearest such place
 * on each side of the run, the same strand on both. Any other run stays as assembled. So neither the
 * number of the strand the allele is for, nor how the called strands are phased across the unit,
 * matters. Each of `places`, places in `allele` in order, is set to where it is in what is returned.
 */
string keep_called_run_lengths(const string& allele, const array<string, 2>& called,
                               const array<vector<AlignmentRun>, 2>& alignments, size_t min_run,
                               RunLengthCounts& counts, vector<size_t>* places = nullptr);

}

#endif

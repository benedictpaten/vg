#ifndef VG_UNIT_PATH_HPP_INCLUDED
#define VG_UNIT_PATH_HPP_INCLUDED

/** \file
 * The alleles of an assembled unit, a site or a run of sites made one, as two paths through its
 * contig graph, from the flank before the unit to the flank after it.
 *
 * The nodes of the graph are the unitigs the reads were assembled into, joined along the
 * assembler's links. Its edges are the overlaps between them and the stretches of haplotype contigs
 * that bridge them. The strands' called flanks are where paths start and stop. Haplotype contigs
 * are not nodes: over the copies of a repeat they can join the two haplotypes, or leave a piece of
 * one out, while the unitigs are still right, as a unitig ends where the reads do not say how to go
 * on. What says it here is that there are two strands, that each has to cross the whole unit, and
 * that together they have to account for what was assembled. The paths use no base called at the
 * unit, nor the reference, nor the depth of the reads. Where each strand has one contig from flank
 * to flank, each path is that contig.
 *
 * The best pair of paths is given wherever each strand has one, with how dear its dearest step is and
 * how close its closest rival. The two may be one path, where that costs less than another pair.
 */

#include <array>
#include <functional>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "contig_scaffold.hpp"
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

/// The unitigs of an assembly and the overlaps between them.
struct UnitigGraph {
    vector<NamedBases> unitigs;
    vector<UnitigLink> links;
};

/// Return the unitigs of `graph` joined end to end along its links, the link with the longest
/// overlap first and each end of a unitig joined once. A piece is named `j_` and, in order, the
/// number in each unitig's name (all but its first three characters, less leading zeros and a last
/// `l`) with its orientation, separated by `_`.
vector<NamedBases> join_unitigs(const UnitigGraph& graph);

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
};

/// Aligns queries to targets, forward strands only, and gives the hits of each query in turn, each
/// target it has several in too. Throws `std::runtime_error` where it cannot.
using PathAligner = function<vector<PathHit>(const vector<NamedBases>& queries,
                                             const vector<NamedBases>& targets)>;

/// The program that `minimap2_aligner` runs, found on PATH.
constexpr const char* PATH_ALIGNER_PROGRAM = "minimap2";

/// Return an aligner that runs minimap2 on `threads` threads, in `directory`.
PathAligner minimap2_aligner(const string& directory, int threads);

/// The set values of `trace_unit`.
struct UnitPathOptions {
    /// The least bases of an alignment that joins two pieces, or a piece and a flank.
    size_t min_overlap = 5'000;
    /// The most bases beyond an alignment at an end it should reach.
    size_t end_slack = 1'000;
    /// The bases of a piece's end that are aligned to find what it overlaps.
    size_t tip = 20'000;
    /// The bases of a flank by which a piece is judged to hold it. The whole flank then says which
    /// strand's it is.
    size_t near_flank = 100'000;
    /// The most bases a haplotype contig fills between two pieces.
    size_t max_bridge = 300'000;
    /// What it costs for both strands to take a base of a piece, in differences: about how often
    /// a person's two haplotypes differ, so what it says to claim that they do not.
    double shared_base = 1e-3;
    /// The most paths of a strand that go through one piece, of those listed.
    size_t paths_through_piece = 30;
};

/// The alleles of a unit's two strands, and how good the pair of paths is.
struct UnitPaths {
    /// Each strand's allele, as the scaffolder gives one, all of it from pieces and contigs. Both
    /// are set where there is a pair of paths.
    array<optional<ScaffoldedAllele>, 2> alleles;
    /// How much more than the best pair of paths the best one with other pieces costs.
    double margin = numeric_limits<double>::infinity();
    /// The cost of the pair's dearest step or flank fit.
    double worst = 0.0;
    /// The share of the pieces' sequence inside the unit that is in neither allele.
    double unused = 0.0;
    /// Whether both strands take the same path, as at a homozygous site.
    bool one_path = false;
    /// Why there are no alleles, or empty where there are: `nopath` where a strand has no path,
    /// or `one-path` where the strands have only one between them, so that nothing says whether the
    /// site is homozygous or the graph lacks the other strand's.
    string declined;
};

/**
 * Return the paths of the two strands of a unit through `pieces`, the assembly's unitigs as
 * `join_unitigs` joins them.
 *
 * `contigs` are the assembly's haplotype contigs, and `guides` the strands' called bases, of which
 * only the flanks are used. A path costs its steps, in differences:
 *
 * - An overlap, where the end of a piece is the start of the next, costs the differences in it, and
 *   10 kb over its length, so that the longer of two is taken.
 * - A bridge, where a contig holds the end of a piece and, further on, the start of the next, costs
 *   the differences of the two ends to it, and 1. The contig's bases go between them.
 * - A flank fit, at either end, costs the differences between the piece and the nearest
 *   `UnitPathOptions::near_flank` bases of the strand's flank, 10 kb over the bases aligned, and
 *   how many more differences the piece has to the whole of this strand's flank than to that of the
 *   other's. Where a contig holds the end of the flank and, further on, the near end of a piece, it
 *   bridges the two as it does two pieces, at the cost of the flank's fit to the contig, the
 *   differences of the piece's end to it, and 1. Such a bridge is never next to another bridge,
 *   and is made only to a piece that no piece holding the flank leads to.
 *
 * The two strands' paths are taken together: the pair that costs least in all, counting
 * `UnitPathOptions::shared_base` for each base of a piece that both take, and the differences in
 * the sequence of the pieces that neither takes (its 31-mers that are in neither path nor in the
 * flanks, over 31).
 */
UnitPaths trace_unit(const vector<NamedBases>& pieces, const vector<NamedBases>& contigs,
                     const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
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
 * matters.
 */
string keep_called_run_lengths(const string& allele, const array<string, 2>& called,
                               const array<vector<AlignmentRun>, 2>& alignments, size_t min_run,
                               RunLengthCounts& counts);

}

#endif

#ifndef VG_ALLELE_REALIGN_HPP_INCLUDED
#define VG_ALLELE_REALIGN_HPP_INCLUDED

/** \file
 * Aligning the reads of a site's region to each strand's new allele with its flanks, with giraffe
 * run as another program on a graph of the allele alone.
 */

#include <array>
#include <cstddef>
#include <functional>
#include <ostream>
#include <map>
#include <string>
#include <vector>

#include <vg/vg.pb.h>

#include "materialized_site.hpp"
#include "packed_alignment.hpp"
#include "phase_breaks.hpp"

namespace vg::multipass {

using namespace std;

/// One run of giraffe that `realign_reads` hands out: it aligns `reads` reads to one allele, on
/// the threads it is given. The runs do not depend on one another.
struct RealignTask {
    size_t reads = 0;
    function<void(size_t threads)> run;
};

/// What runs the runs of giraffe that `realign_reads` hands out: `run` runs every task of a list,
/// at once or not, and returns once each has run, and up to `at_once` runs can go at once.
struct RealignRunner {
    function<void(vector<RealignTask>& tasks)> run;
    size_t at_once = 1;
};

/// How reads are aligned to new alleles.
struct RealignParams {
    /// The vg binary that builds the indexes and runs giraffe.
    string vg;
    /// The threads each program may use, where `run_tasks` does not say otherwise.
    size_t threads = 4;
    /// The fewest reads in a run of giraffe where an allele's reads are split into several runs,
    /// or 0 for all of an allele's reads in one run.
    size_t batch_reads = 0;
    /// How many runs of giraffe `run_tasks` can run at once. Each allele's reads are split into
    /// no more runs than it takes for the alleles' runs to fill these, since each run of giraffe
    /// loads its indexes again and starts on few reads at a time.
    size_t runs_at_once = 1;
    /// Run every task of the list, at once or not, and return once each has run. Without it,
    /// each runs in turn on `threads` threads.
    function<void(vector<RealignTask>& tasks)> run_tasks;
    /// giraffe's `--max-chain-predecessors`, or 0 to leave it unset.
    size_t max_chain_predecessors = 0;
    /// giraffe's preset, for the kind of the reads.
    string preset = "r10";
    /// Whether an alignment has the mapping quality of its fit (`fit_quality`), not its record's.
    bool by_fit = true;
    /// Where the files of an allele that a program failed on are kept, or empty to remove them
    /// (`keep_failed_run`).
    string keep_failed;
};

/// The reads of a region aligned to each of several alleles.
struct Realigned {
    /// For each allele, in the order given, the alignment of each read to it, by read name.
    vector<map<string, PackedAlignment>> by_allele;
    /// Empty where every program ran, and otherwise what went wrong and, with `keep_failed`, where
    /// the files of the allele it went wrong with are.
    string error;
};

/// Write one read to `out`: as a FASTQ record, with each quality clamped at 93, where `fastq`,
/// and otherwise as a FASTA record.
void write_read(ostream& out, const string& name, const string& sequence, const string& quality,
                bool fastq);

/**
 * Align `reads`, the records of the reads of a region, to each of `alleles`, each a new allele
 * with flanks.
 *
 * For each allele, a graph of one node holding the allele, and one path along it, is written, its
 * indexes are built and giraffe aligns the reads to it with `params.preset`, each with `params.vg`,
 * in a directory of its own made under TMPDIR, which is removed afterwards. The reads are written
 * in the order of their names, each under its number in that order, once for all the alleles, and
 * aligned in runs of giraffe, which `params.run_tasks` runs: each allele's reads in one run, or
 * split evenly into as many runs as `params.runs_at_once` shared among the alleles asks for, each
 * of at least `params.batch_reads` reads. The alignments are given back their names. giraffe aligns
 * a read the same way in any run and on any number of threads, so the alignments do not depend on
 * the runs.
 *
 * A read with more than one record is not aligned. A read has at most one alignment to an allele,
 * also where it fits two places there alike, and the alignment has the mapping quality that
 * `fit_quality` gives it, or with `params.by_fit` off its record's, not giraffe's. Alleles that are the same are
 * aligned to once.
 *
 * @return The alignments, or an error, with no alignments, where a program fails.
 */
Realigned realign_reads(const vector<string>& alleles, const vector<ReadRecord>& reads,
                        const RealignParams& params);

/**
 * Return the mapping quality of a read aligned to an allele, by how well it fits: that of the chance
 * that a read of the allele has so many substitutions or more, in `aligned` bases of which its
 * qualities have `expected_errors` wrong. That is a Poisson count of errors and an exponential share
 * of differences, of mean `ALLELE_DIVERGENCE`, between the read's sequence and the allele. giraffe
 * limits its mapping qualities in the same way.
 *
 * It says whether the read is of the allele, and not which copy in it a read that fits two is of.
 */
double fit_quality(size_t substitutions, double expected_errors, size_t aligned);

/// Return the same of `read`, an alignment to a graph of an allele of `length` bases like that of
/// `RealignedReads`: 0 where it aligns less than `LEAST_PLACED` of its bases, but for those past either
/// end of the allele. Of a read without qualities nothing can be said but that.
int32_t fit_quality(const Alignment& read, size_t length);

/// The mean share of bases at which an allele differs from the sample. Assembled alleles of PAW70337 and
/// E821 have 1e-5 to 1e-4 against HG002. From half to twice as much changes little.
constexpr double ALLELE_DIVERGENCE = 1e-4;
/// How many reads are of sequence that no allele has.
constexpr double FOREIGN_READ = 1e-7;
constexpr double MOST_FIT_QUALITY = 60.0;
/// The least share of a read's bases that is to be aligned for the read to be placed.
constexpr double LEAST_PLACED = 0.5;

/// Where a pair of alleles that are paths through unitigs may change parent, as offsets in the alleles with
/// flanks.
struct PathJoins {
    /// The stretches that both take.
    vector<PhaseBreak> shared;
    /// The overlaps at which each of two unitigs could go on to either of two others (`open_crossings`).
    vector<PhaseBreak> crossings;
};

/// What the reads of a site say of a pair of alleles, one for each strand (`pair_fit`).
struct PairFit {
    /// The most places in any `UNEXPLAINED_WINDOW` bases of either allele at which its reads agree
    /// on a base that it does not have.
    size_t unexplained = 0;
    /// The bases of the alleles that no read runs through, with `THROUGH_MARGIN` bases on either
    /// side. Whoever has the alleles adds those that were filled in as called: reads run through them
    /// and say no more than they did of the call.
    size_t unspanned = 0;
    /// Those alone that no read runs through, and all the bases of the alleles.
    size_t unread = 0;
    size_t bases = 0;
    /// The reads placed on either allele, by the mapping quality of their fit. A read of a strand whose
    /// allele the pair lacks is on neither where the strands are far apart. Like one of another locus, it
    /// then says nothing at any place. None are counted where the
    /// alignments do not have the mapping quality of their fit.
    size_t placed = 0;
    /// Whether any of the alleles' bases are of an assembly. Whoever has the alleles says where none are.
    bool assembled = true;
    /// The sum over the reads of the score of each one's better alignment, 0 for one with none.
    int64_t score = 0;
    /// Where reads do not link what is before to what is after along each allele, as offsets in the
    /// alleles with flanks, on the site: fewer than `LINKING_READS` fit this allele better than the
    /// other both in what they have before it and in what they have after it, by the bases that tell
    /// the two apart. A base or two that only this allele has is no link, as a read of the other strand
    /// has some by its errors. Reads that run through where the alleles are alike fit both, and do not
    /// say how the strands go on. Where there is none, reads link the two flanks.
    ///
    /// Of alleles that are paths through unitigs, these are the stretches that both paths take, and of
    /// the places that reads do not link only the ends of the site and those where the paths could change
    /// unitigs (`PathJoins::crossings`): elsewhere the assembler followed its reads, with more to go on
    /// than two alleles.
    vector<PhaseBreak> breaks;
    /// Of such alleles, whether reads do not link the start of the site, and its end.
    array<bool, 2> unlinked_ends{false, false};
    /// Of such alleles, how many of the places where the paths could change unitigs reads do not link,
    /// along either.
    size_t unlinked_crossings = 0;

    /// Return whether the reads find either of the first two at fault.
    bool flawed() const;
};

/// Which of two pairs is to be taken, and what decided it.
struct PairChoice {
    /// Whether it is the other one.
    bool other = false;
    /// What the choice was made by, for the report. Where the pair stays: `unflawed`; `placed`, as the
    /// other places fewer of the reads; or each of these that stands against the other, with `+` between:
    /// `places`, that it has more of those that no read explains, `bases`, that no read runs through more
    /// of it, `not-half`, that it has not half as much or less of either, and `score`. Where the other
    /// is taken: `score`; `fewer-reads`, as the pair places fewer of the reads; or `half-fault`.
    string by;
};

/// Return whether `other` is to be taken in place of `pair`, as the reads of both have it. A pair
/// that the reads find no fault with is never replaced. One that they do is where the other has no
/// more of either fault and half as much or less of one, and the reads do not fit it worse by
/// `FIT_MARGIN`; or where they fit it better by that. One that places fewer of the same reads by
/// `PLACED_MARGIN` is never better.
///
/// Where it is `pair` that places fewer of them by that, reads are left over that are of neither of its
/// alleles, as where one parent's is on both strands. No base without a read says so, as each base that
/// it has is right for one parent. So the bases that no read runs through do not count then, and the
/// other is taken where it has half as many unexplained places or fewer. What it has filled in as called
/// counts among those bases, which would keep the pair for that alone. One that is all filled in is the
/// call as it was, which is not taken for this: that it has more reads is no reason to drop an assembly.
/// Nor is one of which no read runs through more than half the bases, `MOST_UNREAD`: what reads it has more
/// do not bear it out, as where contigs of elsewhere are in it.
PairChoice choose_pair(const PairFit& other, const PairFit& pair);

/// Return whether the reads fit `other` better than `pair` in any way and worse in none: in the places that neither
/// allele explains, the reads placed and the score. Nor may more of `other` be filled in or have no read that runs
/// through it, but that less does is no gain: so it is too where a stretch of a true allele is left out. This is for
/// what only the reads can bear out, as a join that they do not go across. `PairChoice::by` has the gains, or
/// what stands against it, or `alike`.
PairChoice fits_better(const PairFit& other, const PairFit& pair);

/// Return whether to take `open`, a pair that is there only with joins that reads leave open, and not the `scaffolded`
/// one: where it fits the reads better (`fits_better`), or where they find the two alike and less of it is filled in or
/// has no read that runs through it. What is assembled goes before what is kept from the call before.
PairChoice choose_unopposed(const PairFit& open, const PairFit& scaffolded);

/// Which of the pairs of alleles with joins that reads do not go across is taken, and what decided it.
struct OpenChoice {
    /// Its place among those given, or nothing where the pair without the joins stays.
    optional<size_t> best;
    string by;
    /// How each was found against the pair without them (`fits_better`), where there is one.
    vector<PairChoice> against;
    /// The others that fit better than without the joins too, and that the best is better than by score alone: they
    /// place as many reads and have as many places that neither allele explains, but for `SAME_COUNT`. The reads
    /// bear out that there is a join, and hardly which of these it is.
    vector<size_t> near;
};

/// How many reads placed, or places that neither allele explains, two pairs that are alike in them can differ by.
constexpr size_t SAME_COUNT = 1;

/// Return how much more the reads' score of `fit` is than that of `other`, in units of the mean score of a read
/// placed on `fit`, or 0 where none is.
double reads_more(const PairFit& fit, const PairFit& other);

/// Return which of `with`, what the reads say of each pair, to take in place of `without`. It has to fit better than
/// that and than each other that does (`fits_better`): where the reads do not tell two of them apart, neither is taken.
/// `declined` is why there is no pair without the joins, if there is none. Where that is anything but `nopath`, for
/// no path, there may be one, and none is taken. Nor is any where one of them has no fit, as its reads could not be
/// aligned.
OpenChoice choose_open(const string& declined, const optional<PairFit>& without, const vector<optional<PairFit>>& with);

/// Return whether `choose_pair` takes `other`.
bool better_pair(const PairFit& other, const PairFit& pair);

/**
 * Return what the reads say of a pair of alleles.
 *
 * Where the strands of a site have the alleles that they should, each read is like one of them. A
 * read is an allele's where it fits it as well as it fits the other or better. Where both have the
 * allele of one strand, the reads of the other strand are both's, and agree on each base that it
 * alone has. Those of a strand that is far from what the pair has fit neither allele, and speak of it
 * where their records place them here. A place is unexplained where `UNEXPLAINED_READS` or more of the
 * allele's reads, and `UNEXPLAINED_SHARE` or more of those across it, have one base in place of the
 * allele's. Where bases are joined that are not next to each other in the sample, no read runs through
 * the join.
 *
 * @param by_allele Each strand's reads aligned to its allele with flanks.
 * @param counted Return whether the record of the read of this name is on the site. One that is
 * only near it may be of another copy of its sequence, which is not like either allele. A read
 * that is not counted still runs through bases.
 * @param joins Of alleles that are paths through unitigs, where they may change parent
 * (`PairFit::breaks`), and otherwise null.
 * @param by_record Return whether the record of the read of this name is mapped well enough
 * (`UNEXPLAINED_MAPQ`) to say that it is of this place, however it fits the alleles.
 */
PairFit pair_fit(const array<const RealignedReads*, 2>& by_allele,
                 const function<bool(const string&)>& counted = [](const string&) { return true; },
                 const PathJoins* joins = nullptr,
                 const function<bool(const string&)>& by_record = [](const string&) { return false; });

/// See `PairFit` and `pair_fit`.
constexpr size_t UNEXPLAINED_WINDOW = 50'000;
/// The most such places without a fault. Right pairs have 3 or fewer nearly everywhere, from what
/// the assembler gets wrong. A stretch with one haplotype twice has one at each difference between
/// the haplotypes.
constexpr size_t MOST_UNEXPLAINED = 10;
/// The share of the score by which reads fit one pair better than another that says so. Pairs that
/// are alike but for a stretch differ by up to 0.03.
constexpr double FIT_MARGIN = 0.1;
/// The share of the reads placed on one pair that another may lack. Pairs of PAW70337, E821 and Revio units
/// that have one parent's allele twice lack 7 to 40% where the parents are far apart, and 0 to 5% where
/// they are near, which `unexplained` shows.
constexpr double PLACED_MARGIN = 0.05;
/// The most of a pair's bases that no read may run through where it is taken for the reads that the other
/// leaves over. Three pairs that were nearer to HG002 than the other had 0, 0.002 and 0.23, and one that
/// was further from it, with 421 kb that the sample does not have, 0.57.
constexpr double MOST_UNREAD = 0.5;
/// The least reads that link one place to another, as one may be chimeric.
constexpr size_t LINKING_READS = 2;
constexpr size_t UNEXPLAINED_READS = 4;
constexpr double UNEXPLAINED_SHARE = 0.3;
constexpr size_t THROUGH_MARGIN = 2'000;

/// The least mapping quality of a read that counts at a place, of its fit or its record, and the least
/// share of a read's bases aligned for it to count at a place or run through a base.
constexpr int32_t UNEXPLAINED_MAPQ = 20;
constexpr double UNEXPLAINED_ALIGNED = 0.8;

}

#endif

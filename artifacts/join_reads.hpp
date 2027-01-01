#ifndef VG_MULTIPASS_JOIN_READS_HPP_INCLUDED
#define VG_MULTIPASS_JOIN_READS_HPP_INCLUDED

/** \file
 * Whether reads go across the overlap of two unitigs' ends.
 */

#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// Calls what it is given with the bases of each read, one call at a time.
using ReadSource = function<void(const function<void(const string&)>& visit)>;

/// Return a source of the reads in the FASTQ or FASTA file `path`, of one line of bases a read.
/// It throws `std::runtime_error` where the file cannot be read.
ReadSource reads_of_file(const string& path);

/// Return the bases of each of `reads` that shares `least` places or more, one after another, with any of
/// `windows`: places with a 31-mer, either way round, that one of them has. One in 16 of the 31-mers is
/// looked at. Return nothing where these reads are more than `most` bases in all.
optional<vector<string>> reads_sharing(const vector<string>& windows, const ReadSource& reads, size_t least,
                                       size_t most);

/// The overlap of the end of one sequence with the start of another.
struct EndOverlap {
    /// The two, as places among the sequences that `reads_across` is given.
    size_t from = 0;
    size_t to = 0;
    size_t bases = 0;
};

/// What reads say of an overlap.
struct OverlapReads {
    /// Whether they can say anything: whether either sequence has 31-mers of its own beside the
    /// overlap, enough of them to tell that a read is not on it.
    bool tested = false;
    /// How many reads go from the one sequence to the other, as far apart as they are along the two
    /// joined. A read is on a sequence where it has two 31-mers of its own over 31 bases apart, as far
    /// from each other on the read as there. One will do where the read ends before it is past several
    /// more; where it does not, that one is an error in a read of another copy.
    size_t across = 0;
    /// How many reads go on from the end of the first, and how many come to the start of the second,
    /// by the way that most of them take of those that are not this one: another sequence, or none
    /// that is known. A read that is on both, but not as far apart, is one of the latter at either end.
    size_t other_after = 0;
    size_t other_before = 0;

    /// Whether to believe the overlap: `least` reads or more go across it, and more than by any other
    /// way at either end.
    bool vouched(size_t least = 2) const {
        return tested && across >= least && across > other_after && across > other_before;
    }
    /// Whether the reads say that it is none: fewer than `least` go across it, and more go another way at either
    /// end. Each of those is long enough to have been across. Where an end goes on to both strands' sequences the
    /// other strand's go another way too, but then about as many go across.
    bool refuted(size_t least = 2) const {
        return tested && across < least && (other_after > across || other_before > across);
    }
};

/**
 * Return for each of `overlaps` what `reads` say of it.
 *
 * `sequences` are all that the reads may be of, each forwards and then reversed: 2i and 2i + 1 are the
 * same one. A 31-mer is a sequence's own where it is once in all of them.
 *
 * Two copies of a repeat, each at the end of a sequence, overlap as well as two sequences that are next
 * to each other do, but no read goes from what is before the one copy to what is after the other. Where
 * the overlap is longer than the reads none goes across a true one either.
 */
vector<OverlapReads> reads_across(const vector<pair<string, string>>& sequences,
                                  const vector<EndOverlap>& overlaps, const ReadSource& reads);

}

#endif

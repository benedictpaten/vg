#ifndef VG_READ_WEIGHTS_HPP_INCLUDED
#define VG_READ_WEIGHTS_HPP_INCLUDED

/** \file read_weights.hpp
 *
 * How likely a read of a site is to come from each strand of a genotype, before its fit to their
 * alleles is known.
 *
 * The genotype likelihood, re-genotyping from the phase, read phasing and the anchors all mix a
 * genotype's strands by these weights. They must all take them from here, since re-genotyping
 * takes the direct likelihood's mixture out again.
 */

#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace vg {

/// Return whether `x` can be a ln likelihood: it is a number, and not +infinity. It is -infinity for
/// what is impossible.
///
/// Rankings of genotypes skip values that are not finite, so a numerical failure would drop a
/// genotype from a call without a word. Wherever likelihoods are made or changed, check them with
/// this and stop.
inline bool is_ln_likelihood(double x) {
    // A NaN is not below anything.
    return x < std::numeric_limits<double>::infinity();
}

/**
 * The weights of a site's strands, for each of its reads.
 *
 * Where one strand has bases the other lacks, more reads start there, so a strand with an allele
 * that has U bases the other lacks is weighted by the U + R - 1 places from which a read of length
 * R has some of them. That is for a read made of such bases. One of bases that every strand has, as
 * a read across a small difference is, starts as likely on any of them. A read is mostly between
 * the two, and its weights are too, by the share of its bases that every strand has.
 */
struct ReadWeights {
    /// The number of alleles.
    std::size_t n_alleles = 0;
    /// The length of each allele, which stands in for `unique` where that is empty. Empty for even
    /// weights.
    std::vector<std::uint32_t> length;
    /// The bases of each allele that each other allele lacks, row major, alleles x alleles.
    std::vector<std::uint32_t> unique;
    /// The mean read length R, of the reads that start near the site.
    double mean_read_length = 0.0;
    /// How many of each read's bases its alignment puts on each allele, in 255ths of the most it
    /// puts on any, row major, reads x alleles. Where it is empty every read has the weights of
    /// one that lies in what the strands do not share.
    std::vector<std::uint8_t> held;

    /// Return whether the lengths change any weight.
    bool uses_lengths() const { return mean_read_length > 0.0 && !length.empty(); }

    /// Return whether some two alleles have unlike numbers of bases that the other lacks. Where
    /// none do, the weights of any pair are even for every read.
    bool uneven() const;

    /// Return the weights of the strands with the alleles `slots` for a read that lies in what they
    /// do not share. Negative alleles have no bases.
    std::vector<double> apart(const std::vector<int>& slots) const;

    /// Return the share of read `read`'s bases that every one of `slots` has.
    double shared(std::size_t read, const std::vector<int>& slots) const;

    /// Set `weights` to those of `slots` for read `read`, where `apart` is what `apart(slots)`
    /// returned.
    void of_read(std::size_t read, const std::vector<int>& slots, const std::vector<double>& apart,
                 std::vector<double>& weights) const;
};

}

#endif

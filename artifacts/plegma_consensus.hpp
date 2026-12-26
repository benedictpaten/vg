#ifndef VG_PLEGMA_CONSENSUS_HPP_INCLUDED
#define VG_PLEGMA_CONSENSUS_HPP_INCLUDED

/** \file
 * Calls plegma's partial order alignment consensus, where vg is built with it.
 */

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace vg {

using namespace std;

/// A read on the forward strand of the consensus window (matches plegma's PLEGMA_STRAND_FORWARD).
inline constexpr int32_t PLEGMA_READ_STRAND_FORWARD = 0;
/// A read reverse-complemented into the consensus window (matches PLEGMA_STRAND_REVERSE).
inline constexpr int32_t PLEGMA_READ_STRAND_REVERSE = 1;
/// A read whose strand relative to the consensus window is unknown (matches PLEGMA_STRAND_UNKNOWN).
inline constexpr int32_t PLEGMA_READ_STRAND_UNKNOWN = 2;

/// An immutable homopolymer error model loaded by plegma, safe to share across threads.
struct PlegmaModel;

/// Result of a diploid (phased or clustered) plegma consensus call.
struct PlegmaDiploidResult {
    /// Consensus sequences for part 0 and (when 2 parts are returned) part 1, with flanks stripped.
    optional<string> strand[2];
    /// Cluster index (0 or 1) for each input read, or -1 if unplaced or omitted during subsampling.
    vector<int> read_cluster;
};

/// Return whether vg was built with plegma.
bool have_plegma();

/// Exact upper tail probability P(Bin(a + b, 0.5) >= max(a, b)).
/// Returns 1.0 when a + b == 0.
double binomial_upper_tail_half(size_t a, size_t b);

/// Whether two unphased cluster counts `a` and `b` are too uneven to represent two haplotypes
/// (exact binomial upper-tail p-value P(Bin(a + b, 0.5) >= max(a, b)) < 0.01).
bool uneven_cluster_split(size_t a, size_t b);

/// Whether `seq` holds a homopolymer run of >= 6 identical ACGT bases (5 adjacent equal pairs)
/// between its `flank`-bp ends, for a region of at most 50 bases between flanks.
bool is_homopolymer_region(const string& seq, size_t flank = 10);

/// Whether a collapsed single-allele consensus over a non-homopolymer region still has
/// heterozygous read support (`disagree >= 2` and `disagree >= min_af * reads.size()`).
bool collapsed_non_hp_het_reads(const vector<string>& reads, const string& called,
                                const string& flank_left, const string& flank_right,
                                double min_af, size_t hp_flank = 10);

/// Whether an unphased 2-cluster fallback (`cand0`, `cand1`) may override a collapsed phased
/// consensus `S/S`. Always allowed when `S` also matches `win_called` (`matched_called`). When
/// `S` differs from `win_called`, require either an equal-length change (SNV/MNV) or a length
/// difference of at least 3 bp so 1-2 bp repeat-stutter splits cannot break homozygous STRs.
bool collapsed_phased_override_allowed(bool matched_called, const string& cand0,
                                       const string& cand1);

/// Whether `seq` contains a homopolymer run of at least `min_len` identical ACGT bases.
bool has_homopolymer_run(const string& seq, size_t min_len = 6);

/// Whether the concatenation `before + mid + after` contains a homopolymer run of at least
/// `min_len` identical ACGT bases without allocating a combined string.
bool has_homopolymer_run_parts(std::string_view before, std::string_view mid,
                               std::string_view after, size_t min_len = 6,
                               bool case_insensitive = true);

/// Default plegma two-piece affine POA scoring constants
/// (MATCH=2, MISMATCH=6, GAP_OPEN1=6, GAP_EXT1=2, GAP_OPEN2=24, GAP_EXT2=1).
inline constexpr int32_t PLEGMA_VG_MATCH = 2;
inline constexpr int32_t PLEGMA_VG_MISMATCH = 6;
inline constexpr int32_t PLEGMA_VG_GAP_OPEN1 = 6;
inline constexpr int32_t PLEGMA_VG_GAP_EXT1 = 2;
inline constexpr int32_t PLEGMA_VG_GAP_OPEN2 = 24;
inline constexpr int32_t PLEGMA_VG_GAP_EXT2 = 1;

/**
 * Load a shasta2-format CSV homopolymer error model for plegma.
 *
 * Returns null and sets `error_out` if vg was built without plegma or if loading fails.
 */
shared_ptr<const PlegmaModel> load_plegma_model(const string& path, string& error_out);

/**
 * Return the consensus of `reads` that plegma builds, or nothing where vg was built without
 * plegma or plegma returns none.
 *
 * Each read must have at least one base; empty reads cannot appear. When `model` and `strands` are
 * given, plegma chooses each homopolymer run's most likely length using `model` and `strands`
 * (one entry per read: PLEGMA_READ_STRAND_*).
 */
optional<string> plegma_consensus(const vector<const string*>& reads,
                                  const vector<int32_t>* strands = nullptr,
                                  const PlegmaModel* model = nullptr);

/**
 * Build two haplotype consensus sequences jointly from phased reads (`haplotypes[i]` in {0, 1, -1})
 * using `plegma_phased_consensus_with_scratch`.
 *
 * Pads reads with `flank_left` / `flank_right` and strips those flanks from both outputs (retrying
 * unpadded if stripping fails on either part). Subsamples deterministically up to `max_per_hap`
 * reads per haplotype (plus unphased `-1` reads up to `2 * max_per_hap` total).
 */
PlegmaDiploidResult plegma_phased_consensus_vg(const vector<string>& reads,
                                               const vector<int>& haplotypes,
                                               const vector<bool>& is_reverse,
                                               const string& flank_left,
                                               const string& flank_right,
                                               size_t max_per_hap,
                                               const PlegmaModel* model = nullptr,
                                               const vector<int32_t>* anchors = nullptr);

/**
 * Build 1 or 2 consensus sequences from unphased reads using
 * `plegma_clustered_consensus_with_scratch`.
 *
 * Pads reads with `flank_left` / `flank_right` and strips those flanks from all outputs (retrying
 * unpadded if stripping fails). Subsamples deterministically up to `max_per_hap * max_clusters`
 * reads. Populates `read_cluster` with the assigned cluster index (0 or 1) or -1.
 */
PlegmaDiploidResult plegma_clustered_consensus_vg(const vector<string>& reads,
                                                  const vector<bool>& is_reverse,
                                                  const string& flank_left,
                                                  const string& flank_right,
                                                  size_t max_per_hap,
                                                  const PlegmaModel* model = nullptr,
                                                  int max_clusters = 2,
                                                  float min_freq = 0.25f,
                                                  const vector<int32_t>* anchors = nullptr);

}

#endif

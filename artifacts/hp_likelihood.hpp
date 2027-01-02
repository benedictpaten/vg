#ifndef VG_HP_LIKELIHOOD_HPP_INCLUDED
#define VG_HP_LIKELIHOOD_HPP_INCLUDED

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <handlegraph/handle_graph.hpp>
#include "string_aligner.hpp"

namespace vg {

using std::optional;
using std::shared_ptr;
using std::string;
using std::vector;

/// Base index encoding used by `HomopolymerModel`: A=0, C=1, G=2, T=3, unknown/wildcard=4.
inline constexpr int HP_BASE_A = 0;
inline constexpr int HP_BASE_C = 1;
inline constexpr int HP_BASE_G = 2;
inline constexpr int HP_BASE_T = 3;
inline constexpr int HP_FLANK_UNKNOWN = 4;
inline constexpr int HP_STRAND_FWD = 0;
inline constexpr int HP_STRAND_REV = 1;
inline constexpr int HP_STRAND_UNKNOWN = 2;
inline constexpr int HP_MAX_RUN = 200;

/// Return 0..3 for A/C/G/T (case-insensitive), or -1 for any other byte.
int hp_base_code(char c);

/// Return 0..3 for A/C/G/T (case-insensitive), or `HP_FLANK_UNKNOWN` for `*` or any other byte.
int hp_flank_code(char c);

/// Return the length of the longest contiguous A/C/G/T homopolymer run in `seq`.
size_t longest_homopolymer_run(const string& seq);

/// Return whether `seq` contains any A/C/G/T homopolymer run of length at least `min_run`.
bool has_homopolymer_run(const string& seq, size_t min_run);

/**
 * Immutable, thread-safe empirical shasta2 homopolymer error model loaded from CSV:
 *
 *   base,strand,left,right,n,m,count,probability,logProbabilityDb
 *
 * Stores natural-log emission probabilities ln P(m | n, base, strand, left, right) with
 * `(left, right)` -> `(*, *)` flank fallback.
 */
class HomopolymerModel {
public:
    static shared_ptr<const HomopolymerModel> load(const string& path, string& error_out);

    /// Load a compiled-in quantized homopolymer model by name (e.g. "ont").
    static shared_ptr<const HomopolymerModel> builtin(const string& name, string& error_out);

    /// Serialize all present rows to shasta2 CSV format for in-memory loading into plegma.
    string to_shasta2_csv() const;

    int max_n() const { return max_n_; }
    int max_m() const { return max_m_; }
    /// Return the pooled `(*, *)` prior count for true run length `n` (0 if absent).
    uint64_t prior_count(int n) const {
        return (n >= 0 && (size_t)n < n_prior_counts_.size()) ? n_prior_counts_[(size_t)n] : 0;
    }

    /// Return whether the model has wildcard `(*, *)` rows on both strands covering `n`
    /// (clamping `n > max_n()` to `max_n()`, as shasta2 models use the largest `n` as "n or more").
    bool covers(int base, int n) const;

    /// Return ln P(m | n, base, strand, left, right).
    ///
    /// Falls back from `(left, right)` to `(*, *)` when the specific flank row is absent.
    /// Clamps `n` to `[2, max_n()]` and `m` to `[0, max_m()]`.
    /// For `strand == HP_STRAND_UNKNOWN`, averages strands 0 and 1 in probability space.
    double ln_prob(int base, int left, int right, int n, int m, int strand) const;

private:
    static constexpr int kBases = 4;
    static constexpr int kStrands = 2;
    static constexpr int kFlanks = 5;

    int max_n_ = 0;
    int max_m_ = 0;
    size_t n_count_ = 0;
    size_t m_count_ = 0;
    // Flat table indexed by (((((base * 2 + strand) * 5 + left) * 5 + right) * n_count_) + n) * m_count_ + m.
    vector<double> table_;
    // Presence bit per (((base * 2 + strand) * 5 + left) * 5 + right) * n_count_ + n.
    vector<uint8_t> present_;
    // Pooled `count` summed over all `(*, *)` rows per true run length `n`.
    vector<uint64_t> n_prior_counts_;

    size_t row_index(int base, int strand, int left, int right, int n) const {
        return (((((size_t)base * kStrands + (size_t)strand) * kFlanks + (size_t)left) * kFlanks
                 + (size_t)right)
                * n_count_)
               + (size_t)n;
    }

    bool has_row(int base, int strand, int left, int right, int n) const {
        return present_[row_index(base, strand, left, right, n)] != 0;
    }

    double lookup_strand(int base, int strand, int left, int right, int n, int m) const;
};

/**
 * Description of a multi-allelic site whose alleles differ solely by the length of one pure
 * homopolymer run covered by a `HomopolymerModel`.
 */
struct PureHomopolymerSite {
    int base = -1;            ///< 0..3 (A, C, G, T), or -1 when inactive.
    int left = HP_FLANK_UNKNOWN;
    int right = HP_FLANK_UNKNOWN;
    size_t prefix = 0;        ///< Shared prefix length inside each allele interior.
    size_t suffix = 0;        ///< Shared suffix length inside each allele interior.
    size_t prefix_b = 0;      ///< Contiguous `base` immediately before `prefix`.
    size_t suffix_b = 0;      ///< Contiguous `base` immediately after `len - suffix`.
    string common_prefix;     ///< Uppercase shared prefix inside each allele interior.
    string common_suffix;     ///< Uppercase shared suffix inside each allele interior.
    vector<int> allele_lengths;  ///< Full homopolymer run length for each allele.

    bool active() const { return base >= 0; }
};

/**
 * Detect whether `interiors` differ only by the length of a single pure homopolymer run
 * (extending into `before_flank` / `after_flank` to measure full run lengths and flanks), and
 * that `model` covers every allele length (all >= 2).
 */
PureHomopolymerSite detect_pure_homopolymer_site(const vector<string>& interiors,
                                                 const string& before_flank,
                                                 const string& after_flank,
                                                 const HomopolymerModel& model);

/**
 * Measure the full homopolymer run length of `read_interior` at `site`.
 *
 * Returns nothing if `read_interior` does not match `site.common_prefix`, `site.common_suffix`,
 * or contains any non-`site.base` character inside the variable homopolymer tract.
 */
optional<int> measure_pure_homopolymer_read(const PureHomopolymerSite& site,
                                            const string& read_interior);

/**
 * Measure the run length of a raw read span (`span`) expected to consist exclusively of
 * `base` (0..3, case-insensitive). Returns `span.size()` when every base matches `base`,
 * or nothing if `base` is invalid or any base differs.
 */
optional<int> measure_pure_homopolymer_span(int base, std::string_view span);

/**
 * Score one allele (`allele_idx`) of a pure homopolymer site against observed run length `obs_m`
 * on `read_strand` using `model`.
 */
double score_pure_homopolymer_allele(const HomopolymerModel& model,
                                     const PureHomopolymerSite& site, size_t allele_idx,
                                     int obs_m, int read_strand);

/**
 * Score every allele of a pure homopolymer site against observed run length `obs_m` on
 * `read_strand`, overwriting `row`.
 */
void score_pure_homopolymer_row(const HomopolymerModel& model, const PureHomopolymerSite& site,
                                int obs_m, int read_strand, vector<double>& row);

using handlegraph::HandleGraph;
using handlegraph::handle_t;
class Alignment;
class Mapping;

/**
 * Pure homopolymer site extended across unique linear (`in=1, out=1`) repeat chains beyond
 * the snarl bounds `start` and `end`.
 */
struct GraphHomopolymerSite {
    PureHomopolymerSite hp;
    /// Handles from the left non-`base` anchor node through `start`, inclusive, in snarl order.
    /// Empty when the left anchor lies inside the allele interior (`hp.prefix > 0`).
    vector<handle_t> left_chain;
    /// Handles from `end` through the right non-`base` anchor node, inclusive, in snarl order.
    /// Empty when the right anchor lies inside the allele interior (`hp.suffix > 0`).
    vector<handle_t> right_chain;
    /// 0-based offset of the non-`base` anchor inside `left_chain.front()` (in handle order).
    /// When `left_anchor_boundary` is true, `left_chain.front()` starts with `base` and the
    /// anchor lies in the branching predecessors immediately before offset 0.
    size_t left_anchor_off = 0;
    /// 0-based offset of the non-`base` anchor inside `right_chain.back()` (in handle order).
    /// When `right_anchor_boundary` is true, `right_chain.back()` ends with `base` and the
    /// anchor lies in the branching successors immediately after the node sequence.
    size_t right_anchor_off = 0;
    bool left_anchor_boundary = false;
    bool right_anchor_boundary = false;

    bool active() const { return hp.active(); }
    bool extended() const { return !left_chain.empty() || !right_chain.empty(); }
};

/**
 * Detect a pure homopolymer snarl, walking unique linear (`in=1, out=1`) node chains past
 * `start` and `end` until reaching non-homopolymer anchor bases (max 32 hops per side).
 *
 * If a branch is encountered right after a pure-`base` node and every neighboring branch
 * starts (right walk) or ends (left walk) with a non-`base` character, commits the site at
 * the node boundary (setting `left_anchor_boundary`/`right_anchor_boundary`, using the shared
 * flank base when all branches agree or `HP_FLANK_UNKNOWN` when they differ). Returns inactive
 * if any branch continues with `base`, a dead end, or the hop cap is hit.
 */
GraphHomopolymerSite detect_graph_homopolymer_site(const HandleGraph& graph, handle_t start,
                                                   handle_t end, const vector<string>& interiors,
                                                   const HomopolymerModel& model);

/**
 * Measure the full homopolymer run length of `aln` at an extended `GraphHomopolymerSite`.
 *
 * Returns nothing if the read does not traverse both anchor nodes, leaves the anchor base
 * unaligned, or contains any non-`site.hp.base` character between the anchors.
 */
optional<int> measure_graph_homopolymer_read(const HandleGraph& graph,
                                             const GraphHomopolymerSite& site,
                                             const Alignment& aln, const Mapping* start_mapping,
                                             const Mapping* end_mapping, size_t start_read_off,
                                             size_t end_read_off, size_t span_from,
                                             size_t span_to);

/**
 * Walk unique linear (`in=1, out=1`) predecessors starting at `start` (including `start` itself)
 * until collecting at least `min_bases` bases, or stopping at a branch, cycle, or `max_nodes` hops.
 */
string linear_flank_before(const HandleGraph& graph, handle_t start, size_t min_bases = 64,
                           size_t max_nodes = 32);

/**
 * Walk unique linear (`in=1, out=1`) successors starting at `end` (including `end` itself)
 * until collecting at least `min_bases` bases, or stopping at a branch, cycle, or `max_nodes` hops.
 */
string linear_flank_after(const HandleGraph& graph, handle_t end, size_t min_bases = 64,
                          size_t max_nodes = 32);

/**
 * Compute the nats adjustment to replace flat alignment penalties on pure homopolymer runs
 * (`2 <= true_n <= model.max_n()`) in `allele` with strand-aware `HomopolymerModel`
 * log-likelihoods, preserving exact zero-length-bias differences between HP alleles.
 *
 * `runs` must be a left-aligned global alignment of `first = allele` to `second = read` (or empty
 * when `allele == read`, handled as an exact-match fast path).
 */
double hp_alignment_nats_delta(const string& allele, const string& read,
                               const vector<AlignmentRun>& runs, const string& before_flank,
                               const string& after_flank, int read_strand,
                               const HomopolymerModel& model, double log_base,
                               int32_t match_score, const StringAlignerParams& aligner,
                               double insertion_gap_nats);

}  // namespace vg

#endif

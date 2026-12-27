#ifndef VG_READ_CONSENSUS_STEP_HPP_INCLUDED
#define VG_READ_CONSENSUS_STEP_HPP_INCLUDED

/** \file
 * The step of the read-likelihood caller that gives a snarl, or a run of neighbouring snarls of
 * one chain, an allele built from its reads.
 */

#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "allele_proposal.hpp"
#include "proposal_parts.hpp"
#include "allele_splicer.hpp"
#include "genotype_linker.hpp"
#include "limit_counts.hpp"
#include "phase_table.hpp"
#include "read_consensus.hpp"
#include "read_likelihood_caller.hpp"
#include "read_strands.hpp"
#include "staged_site.hpp"
#include "tree_genotyper.hpp"

namespace vg::multipass {

using namespace std;

/// The settings of the read-consensus step.
struct ReadConsensusOptions {
    /// Whether the step runs.
    bool enabled = false;
    /// The fewest nats that the reads of a strand gain by a consensus, in all, for it to
    /// become an allele. A read gains what it scores more against the consensus than against
    /// what the strand is called as, and no more than one read's say
    /// (`AlleleLikelihoodCalculator::read_clamp`), and loses likewise.
    double min_gain = 9.0;
    /// The fewest nats that a site's reads must lose, or that a gap between two sites must cost a
    /// read, for the site to seed a primary run in Pass 1 of `find_runs`. Floored at `min_gain`.
    /// When `run_min_gain > min_gain`, Pass 2 seeds additional runs at `min_gain` on unclaimed
    /// snarls only, treating Pass-1 run members as barriers so flanking snarls do not bloat or
    /// split primary runs.
    double run_min_gain = 9.0;
    /// Minimum mapping quality for spanning reads used by consensus (0 keeps all reads).
    int min_mapq = 0;
    /// How a strand's consensus is built, and how it is aligned to the walk the strand is
    /// called as to become an allele.
    ReadConsensusParams consensus;

    /// Return the effective threshold for seeding a multi-snarl run.
    double effective_run_min_gain() const {
        return std::max(min_gain, run_min_gain);
    }

    /// Return the fewest reads that can gain `gain` nats, where one read's say is `clamp`.
    static size_t reads_needed_for(double gain, double clamp) {
        return clamp > 0.0 ? (size_t)std::ceil(gain / clamp)
                           : std::numeric_limits<size_t>::max();
    }

    /// Return the fewest reads that can gain `min_gain` nats, where one read's say is `clamp`.
    size_t reads_needed(double clamp) const {
        return reads_needed_for(min_gain, clamp);
    }

    /// Return the fewest reads that can gain `effective_run_min_gain()` nats, where one read's
    /// say is `clamp`.
    size_t run_reads_needed(double clamp) const {
        return reads_needed_for(effective_run_min_gain(), clamp);
    }

    /// The most bases that lie between two neighbouring sites of a run, in their bound nodes
    /// and any nodes between those, and the most that lie between two seeds of a run that
    /// follow each other, in those nodes and in the sites between that are no seeds.
    static constexpr size_t run_max_junction = 1000;
    /// The most bases between the outer bounds of a multi-snarl run built by `find_runs`,
    /// capped at the scorer's `sequence_allele_max_bases`. Single snarls longer than this
    /// (up to `sequence_allele_max_bases`) are still tested on their own.
    size_t run_max_bases = 16000;
};

/// What the read-consensus step did, for its report.
struct ReadConsensusCounts {
    /// Snarls with a phase and a read-likelihood call, which the step looked at.
    size_t sites = 0;
    /// Those whose reads were fetched and compared with the called sequences, on their own.
    size_t tested = 0;
    /// Strands at one of those whose consensus differs from what the strand is called as.
    size_t candidate_strands = 0;
    /// Snarls left out because a called sequence has more bases between the bounds than the
    /// scorer aligns of a read, and tested snarls where a consensus has, or where the reads and
    /// alleles need more alignments than the scorer makes.
    size_t over_cap = 0;
    /// Runs of several snarls that were tested and lost a consensus to one of the same limits.
    /// Where neither strand keeps one, the run is not treated.
    size_t runs_over_cap = 0;
    /// Spanning reads left out of a strand's consensus for having more bases between the bounds
    /// than the scorer aligns.
    LimitCount long_reads;
    /// Consensus strands accepted on a repeat-extended window whose edit extended past the
    /// original snarl bounds into the linear tail (fell back to unextended window).
    size_t deep_tail_edits = 0;
    /// Pure homopolymer snarls whose genotype was set to alleles they already had, because
    /// those spell the run lengths the reads chose (`homopolymer_alleles_of_lengths`).
    size_t homopolymer_genotypes = 0;
};

/**
 * The step that adds to a snarl, or to a run of neighbouring snarls, the consensus of the reads of
 * a strand where the reads gain by it.
 *
 * `ProposalStep` runs it, after the first linkage pass and read phasing, on the staged snarls that
 * have a phase and a call. `select` says which snarls and runs to test, and fetches no reads.
 * `propose` tests them in parallel, calls the caller's `build` at each run it treats, and returns
 * the proposals. `ProposalStep` then files the new sites. "Read consensus" in
 * artifacts/doc/read-likelihood-genotyping.md describes the method, how runs are formed, and what a
 * merged site is. What follows is how the code measures it.
 *
 * One threshold, `min_gain`, decides what is built and what is kept. One read's say is
 * `AlleleLikelihoodCalculator::read_clamp`. A read's gain by a sequence is what it scores more
 * against it than against its strand's called sequence (`AlleleSplicer::strand_sequence`), each
 * scored by `AlleleLikelihoodCalculator::sequence_nats`, and held within one read's say of zero. So
 * at least `reads_needed` reads gain `min_gain` nats, and a strand with fewer spanning reads gets
 * no consensus.
 *
 * A snarl is tested on its own where its spanning reads lose `min_gain` nats or more in all under
 * its alleles. The direct pass keeps that sum with each snarl's call (`SpanSummary::loss`), and no
 * new allele can gain its reads more.
 *
 * Two snarls are neighbours, and can be in one run, where they share a bound node or only nodes
 * that every walk of the chain takes lie between them, one phase set orders both, `reads_needed`
 * reads span each, and no called sequence is longer than the scorer aligns. A snarl seeds a run
 * where its loss is large enough, or where enough reads have a long enough gap at the bound that
 * faces a neighbour (`Alone::start_gap`, `Alone::end_gap`). `find_runs` seeds runs at
 * `effective_run_min_gain` first, and then at `min_gain` among the snarls in no run, which the
 * first runs divide. Two seeds are in one run where at most `run_max_junction` bases lie between
 * them and the whole run is no longer than the scorer aligns.
 *
 * A run is treated where a strand has a consensus that is to become an allele and the run can
 * become one site (`can_merge`). A snarl in no treated run is treated as a run of one.
 *
 * The reads are fetched with `SiteReadSource::for_each_read_uncounted`, both to compare them and
 * to genotype again, so the step adds nothing to the source's tallies of read starts or to its
 * off-panel candidates.
 */
class ReadConsensusStep {
public:
    /// The objects the step reads and writes. None of them is owned.
    using Parts = ProposalParts;

    /// Set the step's settings.
    void set_options(const ReadConsensusOptions& new_options) { options = new_options; }

    /// Get the step's settings.
    const ReadConsensusOptions& get_options() const { return options; }

    /// Return whether the step runs.
    bool enabled() const { return options.enabled; }

    /// Get what the step did.
    const ReadConsensusCounts& counts() const { return counted; }

    /// Return whether enough reads span `site` for the step to test it, and no strand is called
    /// as more bases between its bounds than the scorer aligns of a read.
    bool spanned(const Parts& parts, const AlleleSplicer& splicer, const StagedSite& site);

    /// Makes the site of a run's proposals, while this thread holds the reads fetched for them.
    /// Return the IDs of the outer bound nodes a widened run has in place of its first member's
    /// start bound and its last member's end bound: none on a side that is not widened.
    static vector<nid_t> widened_outer_bounds(const HandleGraph& graph, const SiteRun& run);

    /// Detect a leading exact, 1-bp-interrupted (period >= 2 with >= 10 bp continuation), or
    /// compound tandem repeat at the start of `s`. Returns `{period, run_len}`.
    static std::pair<size_t, size_t> detect_leading_repeat_span(const string& s,
                                                                bool* used_offset = nullptr);

    /// Return whether an unphased het consensus cluster with `cluster_reads` out of
    /// `total_reads` spanning reads falls below the min-AF floor (total >= 12 and AF < 15%).
    static bool suppress_unphased_het_cluster(size_t cluster_reads, size_t total_reads);

    using BuildSite = function<void(SiteProposals&)>;

    /// What the step knows of one site on its own.
    struct Alone {
        /// Whether the site has a called sequence and enough spanning reads to be in a run.
        bool measured = false;
        /// Whether the span summary says the site's reads can gain `min_gain` nats by an allele.
        bool can_disagree = false;
        /// The most bases a called sequence has between the bounds.
        size_t longest = 0;
        /// The nats the site's spanning reads lose, in all (`SpanSummary::loss`).
        double signal = 0.0;
        /// The longest gap that enough reads to gain `min_gain` nats have inside the node of the
        /// start bound or in the nodes before it, and inside that of the end bound or in the nodes
        /// after it (`SpanSummary::start_gap`, `end_gap`).
        size_t start_gap = 0;
        size_t end_gap = 0;
        /// The same at `run_reads_needed` for Pass-1 primary run seeding.
        size_t run_start_gap = 0;
        size_t run_end_gap = 0;
    };
    /// A run of neighbouring sites of one chain, or one site.
    using Run = SiteRun;
    /// One item of the work that is done in parallel: a tested run, or a site on its own.
    struct Work {
        /// The lowest node ID of the run's first bound, or of the site's start bound.
        nid_t at;
        /// Whether `index` is a site on its own rather than a tested run.
        bool alone;
        /// The index of the tested run, or of the site.
        size_t index;
    };
    /// What selection gives the step at a list of snarls: what each one's span summary says of
    /// it, the runs of several that are tested, and the work in the order it is taken.
    struct Selection {
        vector<Alone> alone;
        vector<Run> tested;
        vector<Work> work;
    };

    /// Select at `snarls`, the staged snarls with a phase and a call: measure each, find the
    /// runs to test, and order the work (see the class's description).
    Selection select(const Parts& parts, const AlleleSplicer& splicer,
                     const vector<StagedSite*>& snarls);

    /**
     * Propose alleles at `snarls`, the staged snarls with a phase and a call, by the work
     * `selected` selects there, and call `build` at each run that is treated.
     *
     * @return The treated runs with their proposals: the runs of several sites, then the sites on
     * their own, each in the order of `snarls`.
     */
    vector<SiteProposals> propose(const Parts& parts, const AlleleSplicer& splicer,
                                  const vector<StagedSite*>& snarls, const Selection& selected,
                                  const BuildSite& build);

private:
    /// What the step found at one run.
    struct RunFinding;

    /// Set `max_bases`, `max_alignments` and `clamp` from the genotyper's calculator.
    void set_limits(const Parts& parts);

    /// Fill `edit_sites_on` from the staged edit sites.
    void index_edit_sites(const Parts& parts);

    /// Fill `snarl_bounds` with boundary node IDs of all staged non-edit sites.
    void index_snarl_bounds(const Parts& parts);

    /// Return the work, in the order it is taken: each run of `tested`, and each site of
    /// `snarls` in none (`run_of`) that can disagree on its own.
    vector<Work> order_work(const Parts& parts, const vector<StagedSite*>& snarls,
                            const vector<Alone>& alone, const vector<Run>& tested,
                            const vector<size_t>& run_of) const;

    /// Do `work`, in parallel, and return the proposals of each run that is treated, with
    /// `build` called on them. Count what was tested.
    vector<SiteProposals> treat_all(const Parts& parts, const AlleleSplicer& splicer,
                                    const vector<StagedSite*>& snarls, const vector<Alone>& alone,
                                    const vector<Run>& tested, const vector<Work>& work,
                                    const BuildSite& build);

    /// Return the runs of two or more among `snarls` that are to be tested, of each of which
    /// `alone` says what is known on its own.
    vector<Run> find_runs(const Parts& parts, const vector<StagedSite*>& snarls,
                          const vector<Alone>& alone) const;

    /// Test `run` (`examine_run`) and, where it is treated, put its proposals in `proposed` and
    /// call `build` on them, from the reads fetched once, which this thread holds until it is
    /// done. Without `widen`, the run keeps its own outer bounds.
    RunFinding treat_run(const Parts& parts, const AlleleSplicer& splicer,
                         const vector<StagedSite*>& snarls, const Run& run,
                         optional<SiteProposals>& proposed, const BuildSite& build,
                         bool widen = true) const;

    /// Return the proposals of `run`, which `found` says is treated: each consensus, as the walk
    /// its strand takes across the run with changes to its steps.
    SiteProposals proposals_of(const Parts& parts, const AlleleSplicer& splicer,
                               const vector<StagedSite*>& snarls, const Run& run,
                               const RunFinding& found) const;

    /// Fetch the reads that span `run`, build the consensus of each strand's, and score the
    /// reads against it and against the strand's called sequence across the run. The run is
    /// treated for a consensus that is to become an allele: of the snarl, for a run of one, and
    /// of the one site that a run of several becomes. With `widen`, the run's outer bounds may
    /// move out along a linear chain to take in a repeat, and `effective_run_out` then has them.
    RunFinding examine_run(const Parts& parts, const AlleleSplicer& splicer,
                           const vector<StagedSite*>& snarls, const Run& run,
                           Run* effective_run_out = nullptr, bool widen = true) const;

    /// Direct pure-homopolymer likelihood consensus for `run`. Returns true when handled.
    bool try_direct_hp_consensus(const Parts& parts, const AlleleSplicer& splicer,
                                 const vector<StagedSite*>& snarls, const Run& run,
                                 const string (&called)[2], const bool (&crosses)[2],
                                 handle_t orig_start, handle_t orig_end,
                                 size_t& read_count, RunFinding& found) const;

    /// Diploid plegma consensus (phased or unphased clustered) with collapsed-het fallback,
    /// uneven-split rejection, and candidate scoring for `run`.
    void run_plegma_diploid_consensus(const Parts& parts, const vector<StagedSite*>& snarls,
                                      const Run& run, const Run& effective_run,
                                      handle_t orig_start, handle_t orig_end,
                                      handle_t win_start, handle_t win_end,
                                      const bool (&crosses)[2], const string (&win_called)[2],
                                      vector<AlleleLikelihoodCalculator::SpanningRead>& reads,
                                      RunFinding& found, size_t bound_start_flank = 0,
                                      size_t bound_end_flank = 0, const string& bf_seq = {},
                                      const string& ef_seq = {},
                                      const optional<string>& win_ref = std::nullopt) const;

    /// Return the reads that span `run` from its first bound to its last.
    vector<AlleleLikelihoodCalculator::SpanningRead> fetch_spanning(
        const Parts& parts, const vector<StagedSite*>& snarls, const Run& run,
        size_t* start_flank_out = nullptr, size_t* end_flank_out = nullptr) const;

    /// Return the strand of each of `reads`, or -1 where the read strand table gives none.
    vector<int> strands_of(const Parts& parts, const vector<StagedSite*>& snarls, const Run& run,
                           const vector<AlleleLikelihoodCalculator::SpanningRead>& reads,
                           const bool (&crosses)[2], bool* phased_ok = nullptr) const;

    /// Build the consensus of the reads `strand_of` puts on `strand`, with `called` as its
    /// backbone, and note in `found` whether it differs from `called` and whether it is to
    /// become an allele. `before` and `after` are the bases of the nodes the run lies between.
    void test_strand(const Parts& parts,
                     const vector<AlleleLikelihoodCalculator::SpanningRead>& reads,
                     const vector<int>& strand_of, int strand, const string& called,
                     const string& before, const string& after, RunFinding& found) const;

    /// Score the net nat gain of `candidate` over `called` across `bases`/`is_reverse`
    /// (using the HP model when active, else `sequence_nats`), clamped to `[-clamp, clamp]`
    /// per read.
    double score_candidate_gain(const AlleleLikelihoodCalculator& calculator,
                                const vector<string>& bases, const vector<bool>& is_reverse,
                                const string& called, const string& candidate,
                                const string& before, const string& after,
                                bool* is_hp_out = nullptr) const;

    /// Drop each consensus in `found` that an allele of `site` spells.
    void drop_spelled(const Parts& parts, const StagedSite& site, RunFinding& found) const;

    /// Return whether `run` can become one site, and note in `found` the edit sites between its
    /// members. It cannot where a change is called at one of them.
    bool can_merge(const Parts& parts, const vector<StagedSite*>& snarls, const Run& run,
                   RunFinding& found) const;

    /// Return how many alleles the site `run` becomes has, each of which the scorer aligns every
    /// spanning read to: the reference, what each strand that crosses it is called as
    /// (`called`), and each consensus in `found`, each spelled once.
    static size_t scored_alleles(const Parts& parts, const vector<StagedSite*>& snarls,
                                 const Run& run, const string called[2], const bool crosses[2],
                                 const RunFinding& found);

    /// Return what the span summary of `site` says of it: whether its reads can gain
    /// `min_gain` nats by an allele, and its signal in a run.
    Alone measure(const Parts& parts, const AlleleSplicer& splicer, const StagedSite& site) const;

    ReadConsensusOptions options;
    ReadConsensusCounts counted;
    /// The staged edit sites inside each node, by node ID, while the step runs.
    unordered_map<nid_t, vector<const StagedSite*>> edit_sites_on;
    /// Boundary node IDs of all staged non-edit sites, while the step runs or selects.
    unordered_set<nid_t> snarl_bounds;
    /// The most bases between the bounds, and the most alignments at one snarl, that the
    /// calculator takes at a snarl with a sequence allele
    /// (`AlleleLikelihoodCalculator::sequence_allele_limits`), while the step runs.
    size_t max_bases = 0;
    size_t max_alignments = 0;
    /// The most nats by which one read can favour one allele over another
    /// (`AlleleLikelihoodCalculator::read_clamp`), while the step runs.
    double clamp = 0.0;
};

}

#endif

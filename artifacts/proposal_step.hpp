#ifndef VG_PROPOSAL_STEP_HPP_INCLUDED
#define VG_PROPOSAL_STEP_HPP_INCLUDED

/** \file
 * The step of the read-likelihood caller that puts the alleles a proposer builds into the calls.
 */

#include <cstdint>
#include <functional>
#include <iostream>
#include <optional>
#include <unordered_map>
#include <vector>

#include "allele_proposal.hpp"
#include "assembly_proposer.hpp"
#include "assembly_report.hpp"
#include "read_consensus_step.hpp"

namespace vg::multipass {

using namespace std;

/// What the commit did, for the report.
struct CommitCounts {
    /// Runs of several snarls that were treated: each is to become one site.
    size_t runs_treated = 0;
    /// Those that became one site.
    size_t runs_merged = 0;
    /// Multi-site merges refused because the merged site lost too many spanning reads.
    size_t runs_refused_low_span = 0;
    /// Multi-site merges refused because a called edit between members would be lost.
    size_t runs_refused_edit_loss = 0;
    /// Snarls that gained an allele, and sites made of a run.
    size_t sites_changed = 0;
    /// Those whose chosen genotype has a proposed allele, after the last linkage pass.
    size_t sites_called = 0;
    /// Proposed alleles entered as the walk their strand takes across the site, with changes to
    /// its steps.
    size_t threaded = 0;
    /// Those entered as their bases between the bounds, because the strand has no walk across
    /// the site.
    size_t unspelled = 0;
    /// Assembled sites filed again, and those whose chosen genotype has an assembled allele,
    /// after the last linkage pass.
    size_t assembled_filed = 0;
    size_t assembled_called = 0;
};

/**
 * The step that puts proposed alleles into the calls.
 *
 * It runs after the first linkage pass and read phasing. Dispatch chooses the staged sites each
 * proposer is given, once, before either runs. There are two proposers: the read-consensus step
 * (`ReadConsensusStep`), which proposes alleles for runs of snarls, and the assembly proposer
 * (`AssemblyProposer`), which proposes alleles for top-level sites.
 *
 * Assembly is given the top-level sites read consensus cannot take (`ReadConsensusStep::spanned`)
 * and runs first. Read consensus is then given every snarl with a phase and a call except the
 * sites that keep an assembled allele and the sites under them.
 *
 * The commit has two parts. While the proposer's thread still holds the reads it fetched for a
 * run, `build_site` makes the run's one site, with the reference across the run, what each
 * strand is called as and each proposal as its alleles, and genotypes it. Once every run is
 * done, `commit` files each site in place of its run's first member, in the order of the first
 * members, and removes the other members, the sites under them and the edit sites between them.
 * The caller then runs the linkage pass and read phasing again.
 */
class ProposalStep {
public:
    using Parts = ProposalParts;

    /// The staged sites the proposers are given.
    struct Dispatched {
        /// The snarls with a phase and a call: the top-level sites and then the nested ones, each
        /// in the order of the lower of the IDs of a site's two boundary nodes, then the higher,
        /// then its record key. The order the sites were staged in plays no part.
        vector<StagedSite*> phased;
        /// The top-level sites with a phase and a call, where assembly is on, in the order of
        /// `phased`.
        vector<StagedSite*> top_level;
        /// The top-level sites read consensus cannot take, which assembly is given, in the order
        /// of `phased`.
        vector<StagedSite*> candidates;
        /// The place of each snarl of `phased`.
        unordered_map<const StagedSite*, size_t> order;
    };

    /// Return the snarls with a phase and a call, and the sites assembly is given where it is on.
    static Dispatched dispatch(const Parts& parts, const AlleleSplicer& splicer,
                               ReadConsensusStep& consensus, const AssemblyProposer& assembly);

    /**
     * Run each proposer that is on over the sites dispatched to it, and commit what both propose.
     *
     * Never call this inside a parallel region.
     *
     * @return The number of sites filed again.
     */
    size_t run(ReadConsensusStep& consensus, AssemblyProposer& assembly, const Parts& parts);

    /// Count the sites filed again whose chosen genotype has a proposed allele, once the last
    /// linkage pass has chosen the genotypes.
    void count_called(const Parts& parts);

    /// Write the one-line report of the read-consensus step, which `proposed` counts, and of the
    /// commit of its proposals.
    void report(ostream& out, const ReadConsensusCounts& proposed) const;

    /// Write the one-line report of the assembly proposer, which `proposed` counts, and of the
    /// commit of its proposals.
    void report_assembly(ostream& out, const AssemblyCounts& proposed) const;

    /// Get what the commit did.
    const CommitCounts& counts() const { return counted; }

    /// Set whether the reads realigned to each assembled allele are kept once its site is
    /// genotyped. Writing a GAF with the reads moved onto the rebuilt alleles (`--gaf-out`) needs
    /// them, and nothing else reads them then. They are kept unless this says otherwise.
    void set_keep_realigned(bool keep) { keep_realigned = keep; }

    /// Set the genotype of `site` to `genotype`, one allele per strand, and pin its score to it
    /// (`ReadLikelihoodCallInfo::pinned`): the score keeps that genotype alone, at the likelihood
    /// the reads gave it, so that the linkage model chooses it. Leave the site as it is where it
    /// has no read-likelihood score or `genotype` is not of its ploidy.
    static void pin_genotype(StagedSite& site, vector<int> genotype);

    /// Return whether a merged multi-site run loses more than `max_loss_fraction` of its spanning
    /// reads relative to the minimum spanning read count of its member sites. Returns false when the run has fewer than two
    /// members, `merged` or any member lacks a read-likelihood score, or the minimum member
    /// spanning read count is below `min_member_reads`.
    static bool loses_spanning_reads(const vector<StagedSite*>& sites, const SiteRun& run,
                                     const StagedSite& merged, uint32_t min_member_reads = 10,
                                     double max_loss_fraction = 0.40);

    /// Return whether `build_site` should still construct and re-genotype a site when no new
    /// traversal was added to `across`. Widened runs are always built; a multi-site HiFi run
    /// (`hifi_hp_model`) is also built when a proposal matches an existing allele (such as REF)
    /// that differs from what a strand was called as.
    static bool should_build_without_new_walk(bool assembled, const SiteRun& run,
                                              bool proposal_changes_called, bool hifi_hp_model);

    /// Expand `absorbed_parents` through `staged_sites.children_of()` into `absorbed` using each
    /// child's current `record_key`, so children replaced in place during the same commit pass
    /// are removed instead of orphaned with a dangling `parent_record_key`.
    static void expand_absorbed_parents(StagedSiteTable& staged_sites,
                                        const unordered_set<size_t>& absorbed_parents,
                                        unordered_set<size_t>& absorbed);

    /// Return whether `edit` should be absorbed by `merged`: true when `edit` is uncalled,
    /// or when every called alt allele's post-edit node sequence is spelled verbatim by the
    /// matching called allele(s) of `merged` (requiring both strands when `edit` is homozygous
    /// alt).
    static bool edit_covered_by_merged(const HandleGraph& graph, const PhaseTable& phases,
                                       const StagedSite& edit, const StagedSite& merged);

private:
    /// Make the one site that `proposed.run`, of `sites`, becomes, with what each strand is
    /// called as across the run and each proposal as its alleles, and genotype it, into
    /// `proposed.site`. Count how each proposal is entered. Leave it without a site if no
    /// proposal is a new allele, or the site could not be genotyped. With `pin`, an assembled
    /// site's genotype is then set, each strand taking its proposal, or what it is called as
    /// where it has none, and its score is pinned to it (`ReadLikelihoodCallInfo::pinned`).
    static void build_site(
        const Parts& parts, const AlleleSplicer& splicer, const vector<StagedSite*>& sites,
        const StringAlignerParams& aligner, SiteProposals& proposed, bool pin = false,
        const unordered_map<size_t, StagedSite*>* staged_by_key = nullptr,
        const unordered_map<nid_t, vector<const StagedSite*>>* edit_sites_on = nullptr);

    /**
     * File the site of each of `proposed` in place of its run's first member, in the order of
     * the first members, and then remove what the sites take the place of from the staged sites
     * and the linkage model.
     *
     * @return The number of sites filed.
     */
    size_t commit(const Parts& parts, const vector<StagedSite*>& sites,
                  vector<SiteProposals>& proposed);

    CommitCounts counted;
    bool keep_realigned = true;
    /// The record keys of the sites filed again with read consensus's proposals, and with
    /// assembly's.
    vector<size_t> changed;
    vector<size_t> changed_assembled;
};

}

#endif

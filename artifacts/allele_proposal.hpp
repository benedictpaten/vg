#ifndef VG_ALLELE_PROPOSAL_HPP_INCLUDED
#define VG_ALLELE_PROPOSAL_HPP_INCLUDED

/** \file
 * A new allele for one strand of a site, as a proposer makes it and the commit enters it, and the
 * alleles proposed for one site.
 */

#include <array>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include <vg/vg.pb.h>

#include "materialized_site.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/**
 * A new allele for one strand of one staged site, with what is needed to score it.
 *
 * A proposer, such as the read-consensus step, makes it. The commit makes it an allele of the
 * site, genotypes the site again and files it in place of the old one.
 */
struct AlleleProposal {
    /// The record key of the staged site the allele is for.
    size_t record_key = 0;
    /// The strand the allele is for, 0 or 1.
    int strand = 0;
    /// The bases the allele has between the site's two bounds.
    string allele;
    /// Whether the allele was assembled from the reads of its strand, rather than built as the
    /// consensus of the reads that span the site.
    bool assembled = false;
    /// Of an assembled allele, where it keeps the bases the strand was called as because no
    /// contig is placed there.
    AlleleFill fill;
    /// Whether reads link the flank before the site to the one after it along the assembled alleles
    /// of both strands, of which only one may be proposed, as the other is what is called: each is
    /// a path through the contig graph that holds an end of each flank of its strand, and fits them
    /// better than the other strand's, whose every step is an overlap that the assembler found
    /// between reads, and that shares no unitig with the other; and, where the reads were aligned to
    /// them, they find no fault with them, and link the flanks along each of them
    /// (`PairFit::linked`). Two unitigs may be of a stretch that is alike in both strands, whose
    /// reads do not say which of them goes on as which.
    bool links_flanks = false;
    /// The allele in the graph: a walk from the site's first bound node to its last, and
    /// changes to the bases of its steps so that it spells `allele` between the bounds (see
    /// `CandidateAlleles::edits`). The changes are empty where the walk spells `allele`. There
    /// is no walk where the allele is given by its bases alone (see `add_sequence_allele`).
    optional<Traversal> walk;
    vector<AlleleEdit> edits;
    /// The reads of the site and its flanks, each aligned to the allele with its flanks. It is
    /// null where the reads are scored against the allele by their own alignments.
    shared_ptr<const RealignedReads> realigned;
};

/**
 * Neighbouring staged sites of one chain, which become one site with the alleles proposed for
 * them, from the first one's start bound to the last one's end bound. A site on its own is a run
 * of one.
 */
struct SiteRun {
    /// The members, as indices of the sites the proposer was given, in the order of their chain.
    vector<size_t> members;
    /// The nodes from each member's end bound to the next member's start bound, both included.
    /// It is the one node where the two share a bound.
    vector<vector<handle_t>> junctions;
    /// The record keys of the sites with no call that the junctions cross, which the run takes the
    /// place of as well.
    vector<size_t> crossed;
};

/// The alleles proposed for one run, and the site the commit makes of them.
struct SiteProposals {
    SiteRun run;
    /// The record keys of the edit sites inside the nodes between the members, which the site
    /// takes the place of.
    vector<size_t> edits_between;
    /// The proposals, each for the first member's record key.
    vector<AlleleProposal> proposals;
    /// What each strand is called as across the run, where the proposer gives it, as the walk
    /// the strand takes with changes to its steps; otherwise the commit spells it.
    vector<AlleleProposal> called;
    /// The strands whose assembled allele was refused: it took no contig base, or could not be
    /// placed on the strand's called walk. Such a strand keeps its called bases whole.
    array<bool, 2> refused{false, false};
    /// The site with the proposals as alleles, genotyped, once the commit has made it.
    optional<StagedSite> site;
    /// The proposals the site has as a walk with changes, and as bases alone.
    size_t threaded = 0;
    size_t unspelled = 0;
};

}

#endif

#ifndef VG_ASSEMBLY_PROPOSER_HPP_INCLUDED
#define VG_ASSEMBLY_PROPOSER_HPP_INCLUDED

/** \file assembly_proposer.hpp
 *
 * The proposer that assembles the reads of each strand of a top-level site that read consensus
 * cannot take and whose reads disagree with the call.
 */

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "assembly_report.hpp"
#include "allele_placement.hpp"
#include "allele_proposal.hpp"
#include "allele_realign.hpp"
#include "allele_splicer.hpp"
#include "assembly_job_dispatcher.hpp"
#include "assembly_selection.hpp"
#include "contig_scaffold.hpp"
#include "proposal_parts.hpp"
#include "read_assembler.hpp"
#include "staged_site.hpp"

namespace vg::multipass {

using namespace std;

/**
 * Return the nodes a unit's reads are taken on: `window`, which holds the nodes of its strands'
 * windows, and every node of each site whose bounds are in `site_bounds`, each a site's start
 * bound read into it and its end bound read out of it.
 *
 * A site's nodes are all the nodes reached from its bounds without crossing them, by edges either
 * way (`site_contents`): the nodes of its nested sites, of branches that no called walk or
 * reference path takes, and of tips, such as a haplotype that starts inside it, are all in it. So
 * a read placed anywhere in a site is the site's, whichever walks are called there.
 */
unordered_set<nid_t> unit_read_nodes(const HandleGraph& graph,
                                     const vector<pair<handle_t, handle_t>>& site_bounds,
                                     unordered_set<nid_t> window);

/// What builds the alleles of an assembled unit from its contigs.
enum class AlleleBuilder {
    /// Paths through the contig graph (`trace_unit`), and the scaffolder where there is no pair.
    graph,
    /// The scaffolder alone (`scaffold_alleles`).
    scaffold
};

/// The settings of the assembly proposer.
struct AssemblyOptions {
    /// Whether the proposer runs.
    bool enabled = false;
    /// Whether the proposer reports its work on stderr: the coverage it measured, its jobs, and
    /// each unit's reads, contigs and cuts.
    bool report = false;
    /// Where each unit's assembler directory is kept, with its site strands' bases and its reads'
    /// strands, instead of being removed; empty to remove it.
    string keep_directory;
    /// Where the files of each run of hifiasm or giraffe that fails are kept, or empty to remove them.
    string keep_failed;
    /// Whether each strand's reads are assembled apart, instead of all of a unit's reads
    /// together.
    bool per_strand = false;
    /// The `--max-chain-predecessors` of giraffe when it aligns reads to assembled alleles, or 0
    /// for no cap. Megabase satellite alleles give a seed thousands of predecessors in reach;
    /// 300 keeps the chains that decide a call.
    size_t chain_predecessors = 300;
    /// Whether the reads are not aligned to the assembled alleles. Each strand of an assembled
    /// site is then called as its kept allele, or as what it was called as where it keeps none,
    /// rather than by its reads' scores.
    bool no_realign = false;
    /// What builds an assembled unit's alleles.
    AlleleBuilder builder = AlleleBuilder::graph;
    /// The repeat of the organism's telomeres, read towards the end of the chromosome
    /// (`UnitPathOptions::telomere`). Paths at the end of a chromosome are taken only where both alleles
    /// end in one. Empty to take them wherever they end.
    string telomere = "TTAGGG";
    /// Whether an overlap of two unitigs' ends that the assembler links to nothing is a step of the paths
    /// where the reads go across it (`UnitPathOptions::joining_reads`). Off only for comparing the two; not
    /// for use.
    bool read_joins = true;
    /// Whether a read aligned to new alleles has the mapping quality of its fit to them, and a pair of
    /// alleles that places fewer of the reads is no better than another (`fit_quality`, `better_pair`).
    /// Otherwise it has its record's, and the pairs are compared without that. Off only for testing: to be
    /// removed before the code is merged.
    bool fit_quality = true;
    /// Whether a unit's reads are only those on its strands' windows: the nodes each strand's
    /// called walk takes across its sites, and the reference path's between and beside them. By
    /// default a unit also takes the reads on every node of its sites (`unit_read_nodes`),
    /// whatever walk is called there. Kept for comparing the two; not for use.
    bool walk_reads = false;
    /// Whether the scaffolder takes a contig at a site only where it lands in the site's flanks,
    /// and gives each contig to one site of its unit (`ScaffoldOptions::flank_partition`). Off
    /// only for comparing the two; not for use.
    bool partition = true;
    /// Units to be made one, each named as its first site's id made safe for a file name (the
    /// name of its kept directory): their reads are assembled once, and each of their sites is
    /// scaffolded apart from those contigs. Test scaffolding for pooling; not for use.
    vector<vector<string>> pools;
    /// Whether units are pooled where the reads' secondary records link them (`pool_units`):
    /// each sends at least `pool_link_fraction` of the smaller unit's reads to the other as
    /// secondaries, wherever the two are. Their reads are assembled together, and each unit keeps
    /// its sites, its run and its flanks, its alleles built between those from the one assembly. A
    /// GAF with no secondary records (`tp:A:S`) pools nothing.
    bool auto_pool = true;
    double pool_link_fraction = 0.05;
    /// The most bases of reads in a pool the links make, as `take_oversized` sums them. hifiasm run on
    /// its own peaked at 20 to 23 GB for each Gb of reads of two such pools; the largest pool seen has 0.5 Gb
    /// and the largest unit 0.8 Gb, on chr9.
    size_t most_pool_bases = 1'500'000'000;
    /// Whether only units within `pool_distance` bases on one reference path are pooled, neither of
    /// them a repeat run, and the sites of units pooled are made alleles one by one, as before units
    /// were pooled by their links alone. Kept for comparing the two; not for use.
    bool pool_near = false;
    /// Whether a unit assembled by itself is, as units assembled together always are, charged for a
    /// unitig that its paths leave out only by the share of the unitig's reads that reach the unit
    /// itself (`own_shares`), and not for reads on its flanks alone.
    bool charge_own_reads = false;
    int64_t pool_distance = 5'000'000;
    /// Which stretches of a chain are assembled as one site because they hold copies of a repeat
    /// that the reads cannot tell apart (`repeat_units`).
    RepeatUnitOptions repeat_units;
    /// Which stretches of a chain are assembled as one site because many of the reads there differ from
    /// the graph by more than their errors (`divergent_units`).
    DivergentUnitOptions divergent_units;
    /// The alleles of a repeat unit take the length their strand is called with of a run of one base
    /// of this many bases or more (`ReadConsensusParams::homopolymer_min_run`), as read consensus's
    /// do, since their sites do not go to it. 0 leaves the assembler's lengths.
    size_t homopolymer_min_run = ReadConsensusParams().homopolymer_min_run;
    /// Whether the reads are PacBio HiFi reads and not ONT ones, for giraffe's preset. The
    /// `assembler` has to be made for the same reads.
    bool hifi = false;
    /// The assembler of each unit's reads.
    shared_ptr<const ReadAssembler> assembler = make_shared<HifiasmAssembler>();
    /// How many times the sample's reads cover the two copies of a diploid region, together. Each
    /// assembly's genome size, given to the assembler, is computed from it
    /// (`assembly_genome_size`). Where it is empty, `propose()` measures it
    /// (`two_copy_read_depth`): the median read count of the call's top-level sites called at two
    /// copies, edit sites left out. A read depth measured at fewer than `min_depth_sites` sites
    /// gives no genome size. 0 gives no genome size: the assembler finds the coverage from its
    /// reads, which repeats can mislead.
    optional<double> coverage;
    /// The fewest sites whose read depth is taken as the coverage, where it is measured. A call of
    /// a short region has too few sites for their median to stand for the sample's coverage. Sites
    /// above the floor can still all lie in one repeat, whose depth they then give.
    size_t min_depth_sites = 1000;
};

/// Return which strands of a site a read counts on when the site is selected: the strand the
/// read strand table puts it on (`ReadStrandTable::read_strand_of`, `strand`), where that is in
/// the site's phase set `phase_set`, and otherwise both. A strand the site has no window for
/// (`has`) counts no read.
array<bool, 2> read_sets_of(const optional<pair<int, size_t>>& strand, size_t phase_set,
                            const array<bool, 2>& has);

/// Return whether each strand's reads of a unit are assembled apart, where that is asked for
/// (`per_strand`): where the unit, with the phase set `phase_set` and the strands `has`, does
/// not have both strands with no phase set, in which case its reads cannot be told apart.
bool assembled_apart(bool per_strand, size_t phase_set, const array<bool, 2>& has);

/// Return the share of each unitig's reads, named in `unitig_reads`, that are in `own`: what a unit
/// with the reads `own` has to account for of an assembly of its reads and other units'. It is 0 for a
/// unitig with no reads.
vector<double> own_shares(const vector<vector<string>>& unitig_reads,
                          const unordered_set<string>& own);

/// The bases a site's alleles take from a contig, and the stretches of the contig as given that
/// they take.
struct ContigUse {
    size_t bases = 0;
    vector<pair<int64_t, int64_t>> pieces;
};

/// Return the use `result`'s alleles make of each contig, by the contig's name, given the
/// contigs' `lengths` by name.
map<string, ContigUse> contig_uses(const ScaffoldResult& result,
                                   const unordered_map<string, size_t>& lengths);

/// Given the use each of a unit's sites makes of each contig (`contig_uses`), return for each
/// site the contigs, in the order of their names, it must give up: where two sites take stretches
/// of a contig that overlap by `SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1` bases or more, the one
/// that takes fewer of its bases, the later one on a tie.
vector<vector<string>> contigs_given_elsewhere(const vector<map<string, ContigUse>>& uses);

/// Visit each read that a unit with nodes in `ranges` is assembled from, with whether it passes the
/// mapping quality floor: those that do, and then those that do not. A unit's own reads are of both.
void for_each_unit_read(const SiteReadSource& source, const vector<pair<nid_t, nid_t>>& ranges,
                        const function<void(const SiteRead&, bool)>& visit);

/// Return the records of `source` on the nodes `on_site` or `near` of each read that has a record
/// on the nodes `on_site`, those of a site the reads are scored at. Then the records that the mapping
/// quality floor drops, of each read that has one on the nodes `on_site` and none that passes there: a
/// unit is assembled from these too. They say whether its alleles are right, and are not scored for the
/// genotype, for which the reads are those that the source gives.
vector<ReadRecord> records_near(const SiteReadSource& source, const unordered_set<nid_t>& on_site,
                               unordered_set<nid_t> near);

/// Return whether `placed` changes the walk by an insertion or deletion of
/// `LARGE_INDEL_MIN_LENGTH` bases or more.
bool has_large_change(const Placement& placed);

/// Return which strands of a site, each with its allele's placement on its called walk where it has
/// one, and whether the allele `differs` from the bases the strand is called as, get their allele
/// proposed: where either placement has a large indel, each strand whose allele differs; otherwise
/// neither. Read consensus does not take a site that is made again with an assembled allele, so
/// this is where the other strand gets its own. With `any_change` a strand's allele is proposed
/// wherever it differs: a unit made for its divergent reads is assembled to replace small variants.
array<bool, 2> strands_to_propose(const array<optional<Placement>, 2>& placed,
                                  const array<bool, 2>& differs, bool any_change = false);

/**
 * The proposer that builds a new allele for each strand of a top-level site by assembling the
 * strand's reads.
 *
 * It is given the top-level sites that read consensus cannot take: too few reads span them, or
 * a strand is called as more bases than the scorer aligns of a read.
 *
 * ## Which sites
 *
 * A read counts on the strands `read_sets_of` gives. A site is selected
 * where, on either strand, enough of the strand's reads disagree with the call in one stretch
 * of its called walk (`local_share`, `min_share`): they have a large indel or an unaligned end
 * inside the site, or they depart from both strands' called walks for `LARGE_INDEL_MIN_LENGTH`
 * bases or more, along a stretch of the site's nodes taken in the orientation neither walk takes
 * them in (an inversion the panel holds) or along nodes neither walk takes
 * (`departure_mappings`). The way a read crosses the site's bounds says which way it goes, as its
 * nodes inside the site do, so a read that turns as it comes into the site counts as well as one
 * that turns inside it. A read that follows the graph's own copy of an allele the call does not
 * have thus counts as well as one that has to leave the graph for it. The selected sites whose
 * read windows (below) share a node are one unit, assembled once.
 *
 * No read shows a rearrangement whose breakpoints are in repeats longer than it, at any site. So the
 * run of sites across the copies of a repeat that the reads cannot tell apart is a unit whatever its
 * reads' alignments show (`repeat_runs`).
 *
 * ## Units assembled together
 *
 * Where a read fits two copies of a repeat, its primary record can be on the copy it is not of. The
 * unit of that copy then assembles sequence of the other, whose own unit lacks it. No unit can tell,
 * but the reads' secondary records say where else they fit. So the units that send each other a large
 * share of their reads as secondary records (`link_units`) are assembled together, wherever in the
 * genome they are, from the reads of them all. Links one way alone do not say that the units are
 * copies of one another: many repeats send reads to a few sinks. Each unit keeps its sites, its run
 * and its flanks, and its alleles are the paths between those through the one graph, found for all the units
 * at once (`trace_units`): a unitig is left out only where no unit's paths take it. It is charged for
 * by the share of its reads that reach one of the units themselves (`own_shares`). Reads on their
 * flanks alone do not count, as what they make can be of beyond the flanks. Where there are no such
 * paths, or a unit is not one site or run, its paths are found alone, and it is charged for its own
 * reads; charged for all, they would run through the other units. Where units could exchange
 * stretches of their paths at no cost, their alleles link no flanks. A call of some
 * chromosomes alone reads only their units, so it does not pool units with partners on others; it
 * says where a unit has reads that point to one.
 *
 * ## The alleles of an assembled unit
 *
 * They are the two strands' paths through the contig graph of the assembly, from flank to flank
 * (`trace_unit`). Where there is no pair of paths, or under `AlleleBuilder::scaffold`, they are what
 * the scaffolder lays along the strands' guides (`scaffold_alleles`).
 *
 * ## A unit of several sites
 *
 * A unit of several sites is one site across its run (`chain_run`): the top-level sites from its
 * first site to its last along their chain, with every one between, where they can be one site
 * (`placed_alike`, `same_phase`) and each strand that crosses one of its sites crosses them all.
 * A strand's window across the run is its walk from the first site's start bound to the last
 * site's end bound, with its bases along the reference path and its walk across each site, the
 * changes called at edit sites among them, the first site's window before it and the last's
 * after it. The unit's reads are also those on that walk. The run is scaffolded, placed, kept and
 * aligned to as one site, and is made, as a run, by the caller's `build`. Where the run cannot be
 * formed, keeps no allele, or is not made, each site of the unit is proposed on its own, from the
 * same contigs.
 *
 * ## The reads of a strand
 *
 * The window of a strand at a site is the nodes its walk takes from `flank` bases
 * before the site's start bound ends to `flank` bases after its end bound starts, counted along
 * that walk: along the reference path between top-level sites, and along the strand's walk
 * across each. A unit's window is its sites' windows together.
 *
 * A read is taken where its one record has `min_window_bases` bases or more on the nodes of the
 * unit's window and of its sites (`unit_read_nodes`), each node counted once with all its bases,
 * whatever its strand. The reads the read source drops for their mapping quality alone
 * (`SiteReadSource::for_each_read_below_floor`) are taken the same way where no record of theirs
 * passes; they are assembled and scored nowhere. A read is written whole, with the bases its
 * alignment leaves unaligned at either end.
 *
 * ## The allele
 *
 * The unit's reads are assembled once, by `AssemblyOptions::assembler`, hifiasm unless the options
 * give another (`HifiasmAssembler`). An assembly of both copies' reads is given a genome size, its
 * read bases over the sample's coverage (`assembly_genome_size`), where that coverage is above 0:
 * `propose()` takes it from the options, or measures it from the read counts of the call's sites
 * (`chosen_coverage`). The assembly's haplotype contigs, both haplotypes' together, are laid along
 * each site's two strands by `scaffold_alleles`, which gives each contig a strand and builds each
 * strand's allele between the site's bounds from the contigs of that strand, with the strand's
 * called bases filling where no contig reaches. Each strand's guide is its bases over the read
 * window, as far as its called walk goes. The scaffolder may move a bound to one of the places
 * `bound_candidates` gives, up to the bounds of the other selected sites; the site or run then
 * grows to the sites the moved bounds are at, and is made one site across the grown run, as a
 * unit's run is (`grow`). Where that cannot be done, it is scaffolded again with its bounds where
 * they are. Where each strand's reads are assembled apart (`AssemblyOptions::per_strand`), a
 * strand's reads are those `read_sets_of` puts on it, with the unit's phase set, and the primary
 * contigs of each strand's assembly serve that strand. A read with no strand in that phase set goes
 * to both strands' assemblies, and so does every read below the mapping quality floor. A unit with
 * both strands whose sites do not all share one phase set cannot have its reads told apart. It is
 * assembled once, and the scaffolder gives its contigs their strands. A site strand is refused
 * where the assembler fails, where no contig gives its allele a base, or where the allele cannot be
 * placed on the strand's called walk. Where either strand's allele changes its walk by a large
 * indel (`has_large_change`), each strand's allele that differs from the bases the strand is called
 * as (its steps' bases) is kept; where neither does, none is. A site that is not made again with a
 * kept allele is left to read consensus as if it had not been given to the proposer.
 *
 * ## The region's reads
 *
 * The reads with a record on the site's nodes, which are the reads scored there, are aligned,
 * each with its records on those nodes and on the nodes either strand's walk takes within
 * `realign_flank` bases of the site, with giraffe, as another run of
 * this program, to each kept allele with that many bases of the strand on either side
 * (`realign_reads`), so that each read can be scored against a new allele by an alignment to it
 * (`AlleleProposal::realigned`). Where that fails, the site keeps no new allele.
 *
 * ## How the work runs
 *
 * Writing each unit's reads, the units' assemblies, and each unit's finish (its alleles built,
 * placed and kept, and its region's reads realigned) run as jobs, as many at once as the threads
 * allow: a unit is assembled as soon as its reads are written, and finished as soon as its own
 * assemblies end, while other units are written, assembled or finished. `AssemblyJobDispatcher`
 * says which job starts next and on how many threads, planning the assembler's runs by its
 * datasheet (`ReadAssembler::datasheet`), and a crew of worker threads runs the jobs. A finish
 * hands its reads' realignment out as runs of giraffe that free threads take. A finish then makes
 * its sites, with the caller's `build`, while other units run; read consensus makes its sites on
 * many threads at once in the same way. The assembler makes the same contigs on any number of
 * threads, and giraffe the same alignments, a site is genotyped from its own reads whenever it is
 * made, and the proposals are taken in the order of the sites, so what is proposed does not depend
 * on how the jobs ran.
 */
class AssemblyProposer {
public:
    using Parts = ProposalParts;

    /// Set the proposer's settings.
    void set_options(const AssemblyOptions& new_options) { options = new_options; }

    /// Return whether the proposer runs.
    bool enabled() const { return options.enabled; }

    /// Get whether the reads are aligned to the assembled alleles.
    bool realigns() const { return !options.no_realign; }

    /// Get what the proposer did.
    const AssemblyCounts& counts() const { return counted; }

    /// What a selection holds.
    struct Selected;
    /// The sites selected and their units, from `select` to `propose`.
    class Selection {
    public:
        Selection();
        Selection(Selection&&) noexcept;
        Selection& operator=(Selection&&) noexcept;
        ~Selection();

    private:
        friend class AssemblyProposer;
        unique_ptr<Selected> held;
    };

    /**
     * Select among `sites` those whose reads show a large indel, and group them into units. Find
     * the run of each unit of several sites.
     *
     * @param top_level The top-level sites with a phase and a call, whose strand walks make up
     * the strands' whole walks. `sites` are among them, in their order.
     * @param repeats The repeat runs, whose members are among `sites`. Each is one unit, whatever
     * its reads show, with the selected sites inside it and no others.
     */
    Selection select(const Parts& parts, const AlleleSplicer& splicer,
                     const vector<StagedSite*>& top_level, const vector<StagedSite*>& sites,
                     const vector<RepeatRun>& repeats = {});

    /// Find the runs of the chains of `top_level`, the top-level sites with a phase and a call, that
    /// hold copies of a repeat, or many reads that differ from the graph by more than their errors, to
    /// assemble each as one site (`repeat_units`, `divergent_units`). A run of the second kind that
    /// shares a stretch with one of the first is not made, since the first has its reads.
    vector<RepeatRun> repeat_runs(const Parts& parts, const AlleleSplicer& splicer,
                                  const vector<StagedSite*>& top_level) const;

    /**
     * Assemble the units of `selection`, made by `select` from `sites`, and propose the alleles
     * kept. A unit with a run is proposed as one site across it; where the run keeps no allele or
     * is not made, its sites are proposed one by one. `build` makes each proposal's site, as its
     * unit is finished, and is called on several threads at once. Where
     * `AssemblyOptions::coverage` is empty and there is a unit to assemble, the coverage is
     * measured (`chosen_coverage`). It is measured at all the call's staged top-level sites called
     * at two copies (`two_copy_read_depth`), not only at `sites`.
     *
     * @return The proposals of each run that keeps any and is made, and of each site that keeps
     * any and is made, its members as indices in the `top_level` given to `select`.
     */
    vector<SiteProposals> propose(const Parts& parts, const vector<StagedSite*>& sites,
                                  Selection&& selection,
                                  const function<void(SiteProposals&)>& build);

private:
    /// The strands' walks across the top-level sites of a contig.
    struct StrandWalks;
    /// One strand's walk through and around a site.
    struct Window;
    class UncalledNotes;
    /// The selected sites whose read windows share a node, from their reads to their alleles.
    struct Unit;
    /// An assembly of a unit's reads.
    struct Assembly;
    /// The alleles of units assembled together.
    struct PoolAlleles;
    /// The run of a unit of several sites, made one site.
    struct Span;
    /// A site or run given to the scaffolder, and what it made of it.
    struct Scaffolding;

    /// Return the nodes a unit with the sites `members`, their `windows` and the run `span`, if
    /// any, takes its reads on, the bound nodes of its windows in `bounds`, and how many of the
    /// nodes are its windows' in `window_nodes` (see `prepare`).
    unordered_set<nid_t> read_nodes(const Parts& parts, const vector<StagedSite*>& sites,
                                    const vector<size_t>& members,
                                    const vector<const array<optional<Window>, 2>*>& windows,
                                    const Span* span, unordered_set<nid_t>& bounds,
                                    size_t& window_nodes) const;

    /// Return the nodes of `unit` itself: those of its sites and of its run, whatever walk is called
    /// there, and not those of its flanks.
    unordered_set<nid_t> nodes_between_flanks(const Parts& parts, const vector<StagedSite*>& sites,
                                              const Unit& unit) const;

    /// A unit as `link_units` is given it: its sites, their windows, and its run, if it has one.
    struct LinkedUnit {
        vector<size_t> members;
        vector<const array<optional<Window>, 2>*> windows;
        const Span* span = nullptr;
    };

    /// Return which of `units` to pool, as indices in it: those the reads' secondary records link
    /// (`pool_units`), at most `distance` apart on one path where that is given. A read links unit A
    /// to unit B where it is one of B's reads and has a secondary record with `min_window_bases`
    /// bases or more on A's nodes. Each pair with links gets a report line, and, with no `distance`,
    /// each unit with links from reads that no unit of the call has (`links_outside`), as many as
    /// would do for one way of a pair: a call of one chromosome does not have its partners on
    /// others.
    vector<vector<size_t>> link_units(const Parts& parts, const vector<StagedSite*>& sites,
                                      const vector<LinkedUnit>& units,
                                      const optional<int64_t>& distance) const;

    /// Find the units of `selected` to assemble together (`Selected::pools`): those the reads'
    /// secondary records link (`link_units`), under `AssemblyOptions::auto_pool`, and those
    /// `AssemblyOptions::pools` names. They stay units of their own.
    void find_pools(const Parts& parts, const vector<StagedSite*>& sites, Selected& selected) const;

    /// Under `AssemblyOptions::pool_near`, make the units that are to be pooled one, with `join`,
    /// where `root` gives each selected site's unit. These are the units the reads' secondary
    /// records link (`link_units`), leaving out the units with a site `in_run` marks, and the units
    /// `AssemblyOptions::pools` names. Return the sites, as indices in `selected`, whose units were
    /// pooled.
    vector<size_t> pool_together(const Parts& parts, const vector<StagedSite*>& sites,
                                 const vector<size_t>& selected,
                                 const vector<array<optional<Window>, 2>>& windows,
                                 const function<size_t(size_t)>& root,
                                 const function<void(size_t, size_t)>& join,
                                 const vector<char>& in_run) const;
    /// The crew of worker threads that runs the jobs of one call of `propose()`.
    class Crew;

    /// Keep in `selected` the top-level sites `top_level`, their bounds, the sites with no phase
    /// or call, the edit sites, and the bounds of the sites of its units.
    void index_chains(const Parts& parts, const vector<StagedSite*>& top_level,
                      Selected& selected) const;

    /// Give each unit of several sites of `selected` its span where it has one, and count why
    /// where it has none.
    void find_spans(const Parts& parts, const AlleleSplicer& splicer, Selected& selected);

    /// Return the span across `run`, of the top-level sites of `selected`, from the windows of its
    /// first site `head_windows` and of its last `tail_windows`, holding the nodes of `windows`,
    /// or nothing where a strand that crosses one of `windows` does not cross them all, or its
    /// walk across the run is not the walk its sites and the junctions between them make.
    unique_ptr<Span> make_span(const Parts& parts, const AlleleSplicer& splicer,
                               const Selected& selected, const SiteRun& run,
                               const array<optional<Window>, 2>& head_windows,
                               const array<optional<Window>, 2>& tail_windows,
                               const vector<const array<optional<Window>, 2>*>& windows) const;

    /// Return the places the bounds of the site or run of the top-level sites `members`, with
    /// `windows`, may move to (`bound_candidates`), stopping at the bounds of the other sites
    /// selected, which adds to `stopped`. With `pass_over`, a place that a strand's guide does not
    /// spell is passed over, as a called edit on a bound node is no reason not to grow past it.
    array<vector<BoundCandidate>, 2> candidates_of(const Parts& parts, const Selected& selected,
                                                   const vector<size_t>& members,
                                                   const array<optional<Window>, 2>& windows,
                                                   size_t& stopped, bool pass_over = false) const;

    /// Scaffold `contigs` along the guides of `windows`, those of the site or run `label` of the
    /// top-level sites `members` of `selected`, with the bound pairs `bound_candidates` gives,
    /// stopping at the bounds of the other sites selected.
    Scaffolding scaffold(const Parts& parts, const Selected& selected,
                         const vector<ScaffoldContig>& contigs, const string& label,
                         const vector<size_t>& members,
                         const array<optional<Window>, 2>& windows) const;

    /**
     * Scaffold each site of `unit` again, as often as needed, without the contigs that another
     * of its sites takes more bases of, and return the contigs each site is scaffolded from.
     *
     * This is `AssemblyOptions::partition` for a unit of several sites. Each stretch of a contig
     * serves one site, the one the contig gives the most bases at (`contigs_given_elsewhere`). A
     * contig across two sites, each taking its own stretch, serves both. Each round scaffolds
     * again every site that took a stretch another site also took, and replaces its entry in
     * `done`. The rounds stop when no site has to give a contig up, or after one round per site.
     */
    vector<vector<ScaffoldContig>> rescaffold_apart(const Parts& parts, const Selected& selected,
                                                    const vector<StagedSite*>& sites,
                                                    const Unit& unit,
                                                    const vector<ScaffoldContig>& contigs,
                                                    vector<Scaffolding>& done,
                                                    AssemblyCounts& counts) const;

    /// The check of the alleles of two paths through the contig graph against the reads. Reads that
    /// agree on what neither allele has, a base no read runs through and a graph with much that the
    /// paths do not take each say that the paths may be wrong. None says that they are: a
    /// long satellite has the odd flaw. So where there is one, the scaffolder's alleles are made
    /// too, and the paths' are the worse where the reads fit the scaffolder's better, in total.
    struct PathCheck {
        /// Return the scaffolder's alleles.
        function<array<optional<ScaffoldedAllele>, 2>()> scaffolded;
        /// Whether the paths are there only with joins that reads leave open (`best_with_open`). Then the
        /// scaffolder's alleles are made whatever the reads say of the paths', and these are the worse unless
        /// `choose_unopposed` takes them.
        bool unopposed = false;
        /// Whether the paths' alleles are worse.
        bool worse = false;
    };

    /// Propose the alleles `built` scaffolded for `span`, of `unit`, as one site across its run,
    /// made by `build`, and add its proposals to `proposed`, what it did to `counts` and its
    /// report lines to `report`. Return nothing where it is made, and otherwise why it is not,
    /// its strands left uncounted. Where `refused` is given, it is set to whether a strand's allele
    /// could not be placed. `check` is as `propose_strands` has it.
    optional<SpanRefusal> file_run(const Parts& parts, Unit& unit, const Span& span,
                                   const ScaffoldResult& built,
                                   vector<SiteProposals>& proposed,
                                   const function<void(SiteProposals&)>& build,
                                   AssemblyCounts& counts, ostream& report,
                                   const RealignRunner& run_tasks,
                                   bool* refused = nullptr, PathCheck* check = nullptr) const;

    /// Where the scaffolder or `grown_to_assembly` moved a bound of `done`, a site or run of `unit` whose first and last
    /// sites have the windows `head_windows` and `tail_windows` and whose sites have `windows`,
    /// make one site across the run grown to the sites the moved bounds are at (`run_of`,
    /// `make_span`, `file_run`), add its proposals to `proposed` and return its span. Where a
    /// bound moved and that cannot be done, count why and scaffold `done` again with its bounds
    /// where they are. Return nothing unless the grown site is made. What it did goes to
    /// `counts`, and its report lines to `report`.
    unique_ptr<Span> grow(const Parts& parts, Unit& unit, const Selected& selected,
                          const vector<ScaffoldContig>& contigs, Scaffolding& done,
                          const array<optional<Window>, 2>& head_windows,
                          const array<optional<Window>, 2>& tail_windows,
                          const vector<const array<optional<Window>, 2>*>& windows,
                          vector<SiteProposals>& proposed,
                          const function<void(SiteProposals&)>& build, AssemblyCounts& counts,
                          ostream& report,
                          const RealignRunner& run_tasks) const;

    /// Return where the guide of `window` crosses sites with no call, in order, and what the reference path has
    /// there.
    vector<UncalledStretch> uncalled_of(const Parts& parts, const Window& window) const;

    /// Write what the reference has at the sites with no call that the fills of `alleles` cross
    /// (`restate_uncalled`), the alleles of the strands of `windows`, or of paths found with the bounds moved
    /// by `moves`. The guides the alleles were made along keep their stand-ins: this is only what is written.
    void restate_fills(const Parts& parts, const array<optional<Window>, 2>& windows,
                       array<optional<ScaffoldedAllele>, 2>& alleles,
                       const array<optional<ScaffoldBoundPair>, 2>& moves = {}) const;

    /// Return what a strand is called as across `window`, all of it a fill, likewise.
    ScaffoldedAllele as_called(const Parts& parts, const Window& window) const;

    /// Report a flank of `site` that does not go on along strand `strand`'s own walk, or that crosses sites
    /// with no call, those of `uncalled`, and the bases it has.
    void note_flank(const StagedSite& site, int strand, const char* side, WalkEnd ends, bool off_walk,
                    const UncalledNotes& uncalled, size_t guide, size_t flank) const;

    /// Return the window of strand `strand` at `site`, or nothing where the strand does not
    /// cross the site.
    optional<Window> window_of(const Parts& parts, const AlleleSplicer& splicer,
                               const StrandWalks& walks, const StagedSite& site,
                               int strand) const;

    /// What the reads on a site say of its call, for each strand: the reads it counts, the
    /// `local_share` of its large indels alone, and that of its large indels and departures from
    /// both called walks together, which selects the site.
    struct SiteShares {
        size_t reads[2] = {0, 0};
        double indels[2] = {0.0, 0.0};
        double shares[2] = {0.0, 0.0};
        /// The larger of the two strands' shares.
        double share() const { return std::max(shares[0], shares[1]); }
    };

    /// Return what the reads on `site` say of its call.
    SiteShares share_at(const Parts& parts, const AlleleSplicer& splicer,
                        const StagedSite& site) const;

    /// Return the footprint on the reference of `unit`'s windows, whose sites are on the reference
    /// path of `site`, its first, with the repeat content of the stretch of that path the windows
    /// span. It changes nothing, so the units' footprints can be found at once.
    WindowFootprint footprint(const Parts& parts, const StagedSite& site, const Unit& unit) const;

    /// Write the reads of the units `pool`, which are assembled together, to a directory of the
    /// first's own, which has their assembly. A read of any of them is taken once. It changes
    /// nothing but those units, so units that are not assembled together can be prepared at once.
    void prepare(const Parts& parts, const vector<StagedSite*>& sites,
                 const vector<Unit*>& pool) const;

    /// Return the coverage that the genome sizes of the assemblies of a call are computed from:
    /// the one the options give, or else the median read depth measured at the staged sites of
    /// `parts`, or 0 where it comes from fewer than `AssemblyOptions::min_depth_sites` sites
    /// (`assembly_coverage`). Report a measured depth where the options say to.
    AssemblyCoverage chosen_coverage(const Parts& parts) const;

    /// Assemble the reads of `assembly`, one of a unit's, in `directory`, on `threads` threads,
    /// and return its contigs. Give the assembler a genome size computed from `coverage`
    /// (`assembly_genome_size`). Where `stop` is set, the assembler ends as soon as it becomes
    /// true.
    ReadAssembler::Contigs assemble(const Assembly& assembly, const string& directory, int threads,
                                    double coverage, const std::atomic<bool>* stop) const;

    /// Build each site strand's allele of `unit` from its assembly, place it, keep it where it
    /// has a large indel, and align the region's reads to the site's kept alleles, with
    /// `run_tasks` running the runs of giraffe. Make the unit's run one site with `build` where
    /// its strands keep an allele, and otherwise each site's proposals one site of its own. Add
    /// those made to `proposed`, what it did to `counts`, and its report lines to `report`.
    /// Units can be finished at once: `build` may be called on several threads at once, and
    /// nothing else shared is changed. Where `pool` is given, `unit` is one of units assembled
    /// together, and what no allele uses is counted for them all, with the last.
    void finish(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit,
                const Selected& selected, vector<SiteProposals>& proposed,
                const function<void(SiteProposals&)>& build, AssemblyCounts& counts,
                ostream& report,
                const RealignRunner& run_tasks, PoolAlleles* pool = nullptr) const;

    /// Finish each of the units `pool`, which were assembled together, from their one assembly, held
    /// by the first, one after another, and let go of it. Otherwise as `finish`.
    void finish_pool(const Parts& parts, const vector<StagedSite*>& sites, const vector<Unit*>& pool,
                     const Selected& selected, vector<SiteProposals>& proposed,
                     const function<void(SiteProposals&)>& build, AssemblyCounts& counts,
                     ostream& report, const RealignRunner& run_tasks) const;

    /// Return the bases a strand is called as across `window`, between its bounds, with an N for each
    /// base of a node where the call says nothing of the strand: one of a site with no call, whose
    /// record key is in `crossed`, which nothing says how the strand crosses, or one with an
    /// unphased change.
    string surely_called(const Parts& parts, const Selected& selected,
                         const unordered_set<size_t>& crossed, const Window& window) const;

    /// Set the long runs of one base of each of `alleles`, of the site or run with `windows`, to the
    /// lengths they are called with (`keep_called_run_lengths`), and return what was done. Nothing is
    /// where a strand does not cross it, nor from its bounds to where they moved, `moves`. `crossed`
    /// is as `surely_called` has it.
    RunLengthCounts keep_run_lengths(const Parts& parts, const Selected& selected,
                                     const unordered_set<size_t>& crossed,
                                     const array<optional<Window>, 2>& windows,
                                     array<optional<ScaffoldedAllele>, 2>& alleles,
                                     const array<optional<ScaffoldBoundPair>, 2>& moves = {}) const;

    /// Return the alleles that the paths through the contig graph of `unit`'s assembly give the site
    /// or run `label` of the top-level sites `members` with `windows` (`trace_unit`), their long runs
    /// of one base as called (`keep_called_run_lengths`), or the scaffolder's where there is no pair of
    /// paths, or where the paths leave most of the assembly out and the scaffolder places more of it.
    /// `contigs` are the unit's haplotype contigs, and `crossed` the sites with no call the run
    /// crosses. Mark it with how good the paths are, and count and report what was made of it.
    Scaffolding trace(const Parts& parts, const Selected& selected, const Unit& unit,
                      const vector<ScaffoldContig>& contigs, const string& label,
                      const vector<size_t>& members, const unordered_set<size_t>& crossed,
                      const array<optional<Window>, 2>& windows, AssemblyCounts& counts,
                      ostream& report, const RealignRunner& run_tasks) const;

    /// The paths of a unit, and where the bounds of its site or run moved for them (`grown_to_assembly`).
    struct FoundPaths {
        UnitPaths paths;
        array<optional<ScaffoldBoundPair>, 2> moves;
    };

    /// A set of open joins, by its place in `TailGraphs::with_open`, and those that are as good but for the score
    /// (`OpenChoice::near`).
    struct OpenSet {
        size_t best = 0;
        vector<size_t> near;
    };

    /// Return which of `with`, the paths of a unit with each set of the joins that reads leave open
    /// (`TailGraphs::with_open`), to take in place of those `without` them, if any, for the site or run of the
    /// top-level sites `members` with `windows`, and report why, after `about`. One is taken only where the reads,
    /// aligned to each pair of alleles, say that it is better than that without them, and
    /// than each other that is (`choose_open`). What the paths cost does not decide, as that is not what the joins
    /// are short of, and a join that is not taken would leave nothing to show that it was as good. Where there is
    /// no path without them (`nopath`) there is none for it to be better than, and the caller has to compare it
    /// with the scaffolder's. Where `without` is declined for anything else, none is taken.
    optional<OpenSet> best_with_open(const Parts& parts, const Selected& selected, const vector<size_t>& members,
                                    const array<optional<Window>, 2>& windows, const FoundPaths& without,
                                    const vector<optional<FoundPaths>>& with, const RealignRunner& run_tasks,
                                    const string& about, ostream& report) const;

    /// Return what the contig graph's paths need of `windows`, which has both strands'.
    static array<ScaffoldGuide, 2> guides_of(const array<optional<Window>, 2>& windows);

    /// Find the paths of the units of `pool`, assembled together as `assemblies`, all at once
    /// (`trace_units`), as `pool_paths` of each that has some, and report on it. A unit is left to
    /// be traced alone where it is not one site or run called on both strands, or where the search
    /// gives nothing. Of the paths with the joins that reads leave open, those that `best_with_open` takes
    /// are its `pool_paths`, unless the units then take a unitig more than twice (`keeping_choices`).
    void trace_pool(const Parts& parts, const vector<StagedSite*>& sites, const Selected& selected,
                    const vector<Unit*>& pool, const vector<Assembly>& assemblies,
                    ostream& report, const RealignRunner& run_tasks) const;

    /// Return how many bases of `strand`'s flank after (or before) the site or run of `window` come
    /// before the first node of another of `units` than `own`, each the nodes of one, or nothing
    /// where the flank reaches none. `outer` is the last (or first) site of the run.
    optional<size_t> flank_to_unit(const Parts& parts, const Selected& selected, const Window& window,
                                   const StagedSite& outer, int strand, bool after,
                                   const vector<unordered_set<nid_t>>& units, size_t own) const;

    /// Place each strand's allele of `built` on its called walk in `both`, from `start` to `end`,
    /// keep those `strands_to_propose` keeps, align the reads scored at `scored` to them in runs of
    /// giraffe that `run_tasks` runs, and return them as proposals for `record_key`. `label` names
    /// the site in `report`; what it did goes to `counts`, and each allele offered for proposal to
    /// `offered`. Where none is returned and `why_none` is given, it is set to why, as
    /// `AssemblyCounts::unused` names it. Where `refused` is given, it is set to the strands with a
    /// guide whose allele was refused: it took no contig base, or could not be placed on the called
    /// walk. Where `check` is given, none is returned where it finds the alleles worse.
    vector<AlleleProposal> propose_strands(const Parts& parts, const string& unit_name,
                                           const string& label,
                                           const vector<const StagedSite*>& scored,
                                           const handle_t& start, const handle_t& end,
                                           const array<optional<Window>, 2>& both,
                                           const array<optional<ScaffoldedAllele>, 2>& built,
                                           AssemblyCounts& counts,
                                           vector<ScaffoldedAllele>& offered, ostream& report,
                                           const RealignRunner& run_tasks,
                                           string* why_none = nullptr,
                                           array<bool, 2>* refused = nullptr,
                                           PathCheck* check = nullptr,
                                           bool any_change = false) const;

    /// Add to `counts.unused` a mark of `kind` over the sites from `first` to `last`, with `reason`.
    void mark(const Parts& parts, const StagedSite& first, const StagedSite& last, MarkKind kind,
              const string& reason, AssemblyCounts& counts) const;

    /// Return the records of the reads that can be scored at the sites `scored`, made one site,
    /// against an allele aligned to with flanks from `windows`: every record on the nodes of the
    /// sites' walks, or on those either strand's walk takes within `realign_flank` bases of the
    /// site, of each read with a record on the nodes of the sites' walks or the strands' walks
    /// across them.
    vector<ReadRecord> region_of(const Parts& parts, const vector<const StagedSite*>& scored,
                                const array<optional<Window>, 2>& windows) const;

    /// An allele with flanks, and the site on it.
    struct RealignTarget {
        string bases;
        size_t site_from = 0;
        size_t site_to = 0;
    };

    /// Return the reads of `region` aligned to each of `targets`, in runs of giraffe that `run_tasks` runs, or
    /// none where that fails.
    vector<shared_ptr<RealignedReads>> reads_on(vector<RealignTarget> targets, const vector<ReadRecord>& region,
                                                const RealignRunner& run_tasks, const string& about,
                                                ostream& report) const;

    /// Return the reads of `region` aligned to each of `alleles`, a strand and its allele, with
    /// flanks from `windows`, in runs of giraffe that `run_tasks` runs, or none where that fails.
    vector<shared_ptr<RealignedReads>> realigned_to(
        const array<optional<Window>, 2>& windows, const vector<ReadRecord>& region,
        const vector<pair<int, string>>& alleles, const RealignRunner& run_tasks,
        const string& about, ostream& report) const;

    /// Align `region`, the records of the reads of a site's region, to each of its proposals in
    /// `proposals` with flanks from `windows`, in runs of giraffe that `run_tasks` runs, and set
    /// their `realigned`. Remove the proposals where that fails, counting it in `counts` and writing
    /// why to `report`, after `about`.
    void realign(const array<optional<Window>, 2>& windows,
                 const vector<ReadRecord>& region, vector<AlleleProposal>& proposals,
                 AssemblyCounts& counts, const RealignRunner& run_tasks, const string& about,
                 ostream& report) const;

    AssemblyOptions options;
    AssemblyCounts counted;
    /// `AssemblyCounts::programs_failed`, as the units' threads count it. Not among a unit's own counts,
    /// which are taken back where it is given up.
    mutable std::atomic<size_t> failures{0};
};

/// Return the stretches of unitigs that both alleles of a pair take, of alleles that are paths through
/// unitigs with these `provenance`: where each is on each allele, whichever way round. The strands could
/// change tails at any of them, and the assembler had no read that says which goes on which way, or it
/// would have two unitigs there.
vector<PhaseBreak> shared_stretches(const array<vector<ScaffoldInterval>, 2>& provenance);

/// Return the overlaps, on each allele, at which the strands could change unitigs, of alleles with these
/// `provenance` (`ScaffoldInterval::crossing`).
vector<PhaseBreak> open_crossings(const array<vector<ScaffoldInterval>, 2>& provenance);

/// Return how the paths through an assembly are looked for, `directory` being where its reads are written
/// (`reads.fq`, or `reads.fa` where they have no qualities).
UnitPathOptions path_options(const AssemblyOptions& options, const string& directory);

/// The guides of a unit's two strands with its bounds moved outward, and the places its start bound
/// and its end bound moved to, where they did.
struct GrownGuides {
    array<ScaffoldGuide, 2> guides;
    array<optional<ScaffoldBoundPair>, 2> moves;
};

/**
 * Return `guides`, those of a unit assembled as `graph` and `contigs`, with its bounds moved outward
 * to where its assembly has what is called next to it, or nothing where they need not or cannot
 * move.
 *
 * A path starts and ends where unitigs hold the flanks (`trace_unit`), which they do only as far as
 * what is called there is right. Where a flank is like the unitig that has it only from further out
 * (`PathHit::alike`), what is called up to there is as wrong as the unit, and so is part of it. It may
 * align nearer to the unit, but not as well, or to the unitig of another copy or of the other strand,
 * and then there are no two paths. The bound moves to the first of its side's `candidates`, nearest
 * first, that is no nearer than that on either strand, and again until the flanks are alike next to it.
 * The unit's paths are looked for with its bounds as they were too, and the better taken.
 */
optional<GrownGuides> grown_to_assembly(const UnitigGraph& graph, const vector<NamedBases>& contigs,
                                        const array<ScaffoldGuide, 2>& guides,
                                        const array<vector<BoundCandidate>, 2>& candidates,
                                        const PathAligner& align, const UnitPathOptions& options = {});

/// Return whether the paths of units with their bounds moved (`grown_to_assembly`) are better than those
/// without: more of the units have a pair, or as many and what all cost is less. Where what is called next
/// to a unit is wrong, a strand's flank may fit no unitig there, or only the other strand's, which both
/// paths then take as far as they can.
bool better_paths(const PoolPaths& moved, const PoolPaths& paths);

}

#endif

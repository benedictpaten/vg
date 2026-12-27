#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <tuple>
#include <array>

#include "hp_likelihood.hpp"
#include "pgphase_noisy.hpp"
#include "plegma_consensus.hpp"
#include "proposal_step.hpp"
#include "read_consensus_step.hpp"
#include "site_run.hpp"
#include "site_values.hpp"

namespace vg::multipass {

using namespace std;

namespace {
struct LinearRepeatExt;
constexpr double kDbToNats = 0.23025850929940457;

inline char fast_upper(char c) {
    return (c >= 'a' && c <= 'z') ? static_cast<char>(c - 32) : c;
}

bool has_edge_repeat(std::string_view s, bool from_end = false) {
    const size_t floor_len = (s.size() > 100) ? 10 : 6;
    for (size_t p = 1; p <= 6; ++p) {
        const size_t need = std::max<size_t>(2 * p, floor_len);
        if (s.size() < need) {
            continue;
        }
        bool ok = true;
        for (size_t k = p; k < need; ++k) {
            const char a = from_end ? s[s.size() - 1 - k] : s[k];
            const char b = from_end ? s[s.size() - 1 - (k - p)] : s[k - p];
            if (fast_upper(a) != fast_upper(b)) {
                ok = false;
                break;
            }
        }
        if (ok) {
            return true;
        }
    }
    return false;
}

bool is_low_complexity_repeat(std::string_view s) {
    if (s.size() < 8) {
        return false;
    }
    thread_local vector<uint8_t> covered;
    covered.assign(s.size(), 0);
    for (size_t p = 1; p <= 6; ++p) {
        const size_t min_run = std::max<size_t>(2 * p, 6);
        if (s.size() < min_run) {
            continue;
        }
        size_t i = 0;
        while (i + p < s.size()) {
            size_t j = i + p;
            while (j < s.size() && fast_upper(s[j]) == fast_upper(s[j - p])) {
                ++j;
            }
            if (j - i >= min_run) {
                for (size_t k = i; k < j; ++k) {
                    covered[k] = 1;
                }
                i = j;
            } else {
                ++i;
            }
        }
    }
    const size_t cov = static_cast<size_t>(std::count(covered.begin(), covered.end(), uint8_t{1}));
    return cov * 5 >= s.size() * 4;
}

int repeat_junction_kind(const HandleGraph& graph, const vector<handle_t>& junction_nodes,
                         string* jseq_out = nullptr) {
    string local_jseq;
    string& jseq = (jseq_out != nullptr) ? *jseq_out : local_jseq;
    jseq.clear();
    for (const handle_t& h : junction_nodes) {
        jseq += graph.get_sequence(h);
    }
    if (jseq.size() < 4) {
        return 0;
    }
    size_t period = 0;
    for (size_t p = 1; p <= 6; ++p) {
        const size_t need = std::max<size_t>(2 * p, 4);
        if (jseq.size() < need) {
            continue;
        }
        bool ok = true;
        for (size_t k = p; k < need; ++k) {
            if (fast_upper(jseq[k]) != fast_upper(jseq[k - p])) {
                ok = false;
                break;
            }
        }
        if (ok) {
            period = p;
            break;
        }
    }
    if (period != 0 && (jseq.size() >= 6 || period <= 2)) {
        bool all_match = true;
        for (size_t k = period; k < jseq.size(); ++k) {
            if (fast_upper(jseq[k]) != fast_upper(jseq[k - period])) {
                all_match = false;
                break;
            }
        }
        if (all_match) {
            return 1;
        }
    }
    // Compound low-complexity tandem junctions (e.g., (CCCT)*n (CTTC)*m).
    if (jseq.size() < 8 || jseq.size() > 200) {
        return 0;
    }
    if (is_low_complexity_repeat(jseq)) {
        return 1;
    }
    // Boundary-touching repeat run (e.g., pos794829: leading A*14 followed by unique seq).
    if (has_edge_repeat(jseq, false) || has_edge_repeat(jseq, true)) {
        return 2;
    }
    return 0;
}

struct RefNoisyPath {
    vector<pgphase_noisy::Interval> raw;
    vector<pgphase_noisy::Interval> padded;
    int length = 0;
};

struct SnarlRefSpan {
    int path_idx = -1;
    int beg = 0;
    int end = 0;
    int iv_idx = -1;
};

struct RefNoisyIndex {
    vector<RefNoisyPath> paths;
    vector<SnarlRefSpan> spans;
};

/// Return whether the boundary between `anchor` and `interior` cuts through a pure homopolymer
/// run of length >= 4 (with at least 1 base of the run inside `anchor`).
bool boundary_ends_in_hp(const string& anchor, const string& interior, bool left_side) {
    if (anchor.empty() || interior.empty()) {
        return false;
    }
    const char bc = fast_upper(left_side ? anchor.back() : anchor.front());
    if (bc != 'A' && bc != 'C' && bc != 'G' && bc != 'T') {
        return false;
    }
    auto is_bc = [bc](char ch) {
        return fast_upper(ch) == bc;
    };
    size_t in_anchor = 0;
    if (left_side) {
        for (size_t i = anchor.size(); i > 0 && is_bc(anchor[i - 1]); --i) {
            ++in_anchor;
        }
    } else {
        for (size_t i = 0; i < anchor.size() && is_bc(anchor[i]); ++i) {
            ++in_anchor;
        }
    }
    if (in_anchor == 0) {
        return false;
    }
    size_t in_interior = 0;
    if (left_side) {
        for (size_t i = 0; i < interior.size() && is_bc(interior[i]); ++i) {
            ++in_interior;
        }
    } else {
        for (size_t i = interior.size(); i > 0 && is_bc(interior[i - 1]); --i) {
            ++in_interior;
        }
    }
    return in_interior > 0 && (in_anchor + in_interior) >= 4;
}

size_t noisy_leading_repeat_len(const string& seq, size_t max_lead = 1) {
    if (seq.size() < 3) {
        return 0;
    }
    const int end = static_cast<int>(std::min<size_t>(seq.size(), std::max<size_t>(1, max_lead)));
    const auto ivs = pgphase_noisy::extension_intervals(seq);
    const auto w = pgphase_noisy::widen_interval(ivs, 0, end);
    return (w.end > end) ? static_cast<size_t>(w.end) : 0;
}

LinearRepeatExt extend_linear_repeat_bounds(const HandleGraph& graph, handle_t start,
                                            handle_t end, size_t min_flank,
                                            const unordered_set<nid_t>* snarl_bounds,
                                            size_t start_gap = 0, size_t end_gap = 0,
                                            bool for_trigger = false,
                                            bool use_noisy_intervals = false);
bool linear_repeat_extends(const HandleGraph& graph, handle_t start, handle_t end,
                           const unordered_set<nid_t>* snarl_bounds,
                           bool use_noisy_intervals = false);
}  // namespace

struct ReadConsensusStep::RunFinding {
    /// What the step found on one strand.
    struct Strand {
        /// The strand's spanning reads.
        size_t reads = 0;
        /// Whether the consensus of the strand's reads differs from what the strand is called
        /// as.
        bool candidate = false;
        /// The bases the consensus puts between the run's two outer bounds, where the run is
        /// treated for it: it is to become an allele of the snarl, or of the one site that a
        /// run of several becomes.
        optional<string> consensus;
        /// Whether an extended-window consensus changed bases in the linear repeat tail outside
        /// the original snarl bounds and fell back to the unextended window.
        bool deep_tail_edit = false;
    };
    Strand strands[2];
    /// The record keys of the edit sites inside the nodes between the members.
    vector<size_t> edits_between;
    /// Whether the run's reads were fetched and compared with the called sequences.
    bool fetched = false;
    /// Whether a called sequence or a consensus has more bases between the bounds than the
    /// scorer aligns of a read, or the reads and alleles need more alignments than it makes.
    bool over_cap = false;
    /// Spanning reads left out of a strand's consensus for having more bases between the bounds
    /// than the scorer aligns.
    LimitCount long_reads;
    /// At a pure homopolymer site, the alleles the site already has that spell the run lengths
    /// its reads choose for the two strands, one per strand, where those differ from what the
    /// site is called as. The site gains no allele then, and takes this genotype instead.
    optional<vector<int>> homopolymer_genotype;

    /// Return whether any strand has a consensus that the run is treated for.
    bool treats() const { return strands[0].consensus || strands[1].consensus; }
};

ReadConsensusStep::Alone ReadConsensusStep::measure(const Parts& parts,
                                                    const AlleleSplicer& splicer,
                                                    const StagedSite& site) const {
    Alone alone;
    const HandleGraph& graph = *parts.graph;
    const AlleleReadLikelihoods::SpanSummary& spans = site.score->spans;
    if (spans.reads < options.reads_needed(clamp)) {
        // Too few reads span the site to gain `min_gain` nats from any allele.
        return alone;
    }
    const handle_t start = parts.sites->get_site_start(site.net);
    const handle_t end = parts.sites->get_site_end(site.net);
    if (graph.get_id(start) == graph.get_id(end)) {
        return alone;
    }
    auto has_hp_run = [](const string& before, const string& mid, const string& after,
                         size_t min_run) -> bool {
        if (mid.size() > 64) {
            return false;
        }
        const std::string_view b_tail =
            before.size() > 8 ? std::string_view(before).substr(before.size() - 8)
                              : std::string_view(before);
        const std::string_view a_head =
            std::string_view(after).substr(0, std::min<size_t>(after.size(), 8));
        return has_homopolymer_run_parts(b_tail, mid, a_head, min_run, false);
    };
    size_t shortest = std::numeric_limits<size_t>::max();
    optional<string> called_seq[2];
    for (int strand = 0; strand < 2; ++strand) {
        if (const optional<string> spelled = splicer.strand_sequence(site, strand)) {
            called_seq[strand] = bases_between(*spelled, graph.get_length(start), graph.get_length(end));
        }
        if (called_seq[strand]) {
            alone.longest = std::max(alone.longest, called_seq[strand]->size());
            shortest = std::min(shortest, called_seq[strand]->size());
        }
    }
    if (shortest == std::numeric_limits<size_t>::max()) {
        // No strand has a called sequence.
        return alone;
    }
    alone.measured = true;
    alone.start_gap = spans.start_gap;
    alone.end_gap = spans.end_gap;
    alone.run_start_gap = spans.run_start_gap;
    alone.run_end_gap = spans.run_end_gap;
    // Each read can gain a new allele what it loses under the call, up to one read's say, as
    // the acceptance counts it.
    alone.signal = spans.loss;
    alone.can_disagree = alone.signal >= options.min_gain;
    if (!alone.can_disagree && options.consensus.method == ConsensusMethod::plegma
        && options.consensus.use_repeat_consensus_ext()) {
        if (spans.start_gap >= 2 || spans.end_gap >= 2) {
            alone.can_disagree = true;
        } else if (alone.signal >= 2.0 && (spans.start_gap >= 1 || spans.end_gap >= 1)) {
            alone.can_disagree = true;
        } else if (alone.signal >= 2.0) {
            const string start_seq = graph.get_sequence(start);
            const string end_seq = graph.get_sequence(end);
            if ((called_seq[0] && has_hp_run(start_seq, *called_seq[0], end_seq, 6))
                || (called_seq[1] && has_hp_run(start_seq, *called_seq[1], end_seq, 6))) {
                alone.can_disagree = true;
            }
        }
        const bool allow_nested_repeat_trigger =
            site.placement.level > 0 && alone.longest == 1 && shortest == 1
            && (spans.start_gap >= 1 || spans.end_gap >= 1)
            && !parts.sites->is_edit(site.net) && !parts.sites->is_merged_site(site.net);
        if (!alone.can_disagree && (site.placement.level == 0 || allow_nested_repeat_trigger)) {
            const unordered_set<nid_t>* bounds = snarl_bounds.empty() ? nullptr : &snarl_bounds;
            if (linear_repeat_extends(graph, start, end, bounds, true)) {
                alone.can_disagree = true;
            }
        }
    }
    return alone;
}

namespace {
thread_local optional<std::array<string, 2>> tl_phased_hp_strands;

std::array<int, 2> match_panel_genotype(const HandleGraph& graph, const StagedSite& site,
                                        handle_t start, handle_t end,
                                        const std::array<string, 2>& chosen) {
    const size_t bl = graph.get_length(start);
    const size_t al = graph.get_length(end);
    std::array<int, 2> allele_idx = {-1, -1};
    for (size_t a = 0; a < site.alleles.walks.size(); ++a) {
        const optional<string> spelled =
            bases_between(site.alleles.sequence(graph, a), bl, al);
        if (!spelled) {
            continue;
        }
        for (int s = 0; s < 2; ++s) {
            if (allele_idx[s] < 0 && *spelled == chosen[s]) {
                allele_idx[s] = static_cast<int>(a);
            }
        }
    }
    return allele_idx;
}
}  // namespace

ReadConsensusStep::RunFinding ReadConsensusStep::treat_run(const Parts& parts,
                                                           const AlleleSplicer& splicer,
                                                           const vector<StagedSite*>& snarls,
                                                           const Run& run,
                                                           optional<SiteProposals>& proposed,
                                                           const BuildSite& build,
                                                           bool widen) const {
    // Hold this thread's first fetch until the end of the scope, whatever leaves it.
    struct Holding {
        const AlleleLikelihoodCalculator& calculator;
        explicit Holding(const AlleleLikelihoodCalculator& calculator) : calculator(calculator) {
            calculator.hold_first_fetch(true);
        }
        ~Holding() { calculator.hold_first_fetch(false); }
    } holding(parts.genotyper->calculator());
    tl_phased_hp_strands.reset();
    Run effective_run = run;
    RunFinding found = examine_run(parts, splicer, snarls, run, &effective_run, widen);
    if (found.treats()) {
        proposed = proposals_of(parts, splicer, snarls, effective_run, found);
        build(*proposed);
        if (tl_phased_hp_strands && proposed && proposed->site
            && proposed->site->score != nullptr && proposed->site->ploidy == 2) {
            const StagedSite& site = *proposed->site;
            const std::array<int, 2> allele_idx = match_panel_genotype(
                *parts.graph, site, parts.sites->get_site_start(site.net),
                parts.sites->get_site_end(site.net), *tl_phased_hp_strands);
            if (allele_idx[0] >= 0 && allele_idx[1] >= 0) {
                ProposalStep::pin_genotype(*proposed->site, {allele_idx[0], allele_idx[1]});
            }
        }
    }
    tl_phased_hp_strands.reset();
    return found;
}

SiteProposals ReadConsensusStep::proposals_of(const Parts& parts, const AlleleSplicer& splicer,
                                              const vector<StagedSite*>& snarls, const Run& run,
                                              const RunFinding& found) const {
    SiteProposals proposed{.run = run, .edits_between = found.edits_between};
    for (int strand = 0; strand < 2; ++strand) {
        const optional<string>& consensus = found.strands[strand].consensus;
        if (!consensus) {
            continue;
        }
        AlleleProposal proposal{.strand = strand, .allele = *consensus};
        place_on_walk(*parts.graph, join_walks(snarls, run, [&](const StagedSite& member) {
                          return splicer.strand_traversal(member, strand);
                      }), options.consensus.aligner, proposal);
        proposed.proposals.push_back(std::move(proposal));
    }
    return proposed;
}

vector<ReadConsensusStep::Run> ReadConsensusStep::find_runs(const Parts& parts,
                                                            const vector<StagedSite*>& snarls,
                                                            const vector<Alone>& alone) const {
    const HandleGraph& graph = *parts.graph;
    const size_t none = std::numeric_limits<size_t>::max();
    const size_t run_cap = std::min(max_bases, options.run_max_bases);
    // A site can be in a run where enough reads span it and it has a called sequence of no
    // more bases than `run_cap` (the lesser of `run_max_bases` and the scorer limit).
    auto can_join = [&](size_t i) {
        return alone[i].measured && alone[i].longest <= run_cap;
    };
    // Two sites can be in one run where one phase orders the strands of both.
    auto phased_alike = [&](size_t a, size_t b) {
        return same_phase(*parts.phase_table, *snarls[a], *snarls[b]);
    };
    unordered_map<handle_t, size_t> by_start;
    for (size_t i = 0; i < snarls.size(); ++i) {
        if (can_join(i)) {
            by_start[parts.sites->get_site_start(snarls[i]->net)] = i;
        }
    }
    const AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    // The site after each site in its chain, where the two are neighbours, and the nodes from
    // the one's end bound to the other's start bound.
    vector<size_t> next(snarls.size(), none);
    vector<char> follows(snarls.size(), 0);
    vector<vector<handle_t>> nodes_after(snarls.size());
    vector<size_t> bases_after(snarls.size(), 0);
    for (size_t i = 0; i < snarls.size(); ++i) {
        if (!can_join(i)) {
            continue;
        }
        vector<handle_t> nodes;
        size_t bases = 0;
        size_t found = none;
        const bool reached = walk_to_next_site(
            graph, parts.sites->get_site_end(snarls[i]->net), options.run_max_junction,
            [&](const handle_t& at) {
                const auto starting = by_start.find(at);
                if (starting == by_start.end() || starting->second == i) {
                    return false;
                }
                found = starting->second;
                return true;
            },
            nodes, bases);
        if (reached && phased_alike(i, found) && !follows[found]) {
            next[i] = found;
            follows[found] = 1;
            nodes_after[i] = nodes;
            bases_after[i] = bases;
        }
    }
    // HiFi-only reference-path repeat-interval index (strictly gated off for ONT).
    const bool hifi_ref_noisy = options.consensus.use_repeat_consensus_ext()
                                && parts.graph != nullptr;
    constexpr int kRefNoisyFlank = 10;
    constexpr int kRefNoisyMaxLen = 500;
    constexpr int kCleanAnchorMinLen = 30;
    constexpr bool kEnableRuleA = true;
    constexpr bool kEnableRuleB = false;
    RefNoisyIndex ref_idx;
    ref_idx.spans.resize(snarls.size());
    auto& ref_paths = ref_idx.paths;
    auto& ref_spans = ref_idx.spans;
    unordered_map<string, int> ref_path_idx;
    if (hifi_ref_noisy) {
        const PathPositionHandleGraph& pgraph = *parts.graph;
        for (size_t i = 0; i < snarls.size(); ++i) {
            if (!can_join(i) || snarls[i] == nullptr
                || snarls[i]->reference.no_reference || snarls[i]->reference.path_name.empty()) {
                continue;
            }
            const string& pname = snarls[i]->reference.path_name;
            auto [it, inserted] = ref_path_idx.emplace(pname, static_cast<int>(ref_paths.size()));
            if (inserted) {
                RefNoisyPath entry;
                if (pgraph.has_path(pname)) {
                    const path_handle_t ph = pgraph.get_path_handle(pname);
                    const size_t plen = pgraph.get_path_length(ph);
                    if (plen > 0 && plen <= static_cast<size_t>(std::numeric_limits<int>::max())) {
                        string ref_seq;
                        ref_seq.reserve(plen);
                        pgraph.for_each_step_in_path(ph, [&](const step_handle_t& step) {
                            ref_seq += pgraph.get_sequence(pgraph.get_handle_of_step(step));
                        });
                        entry.length = static_cast<int>(ref_seq.size());
                        entry.raw = pgphase_noisy::extension_intervals(ref_seq);
                        for (const auto& iv : entry.raw) {
                            const int pb = std::max(0, iv.beg - kRefNoisyFlank);
                            const int pe = std::min(entry.length, iv.end + kRefNoisyFlank);
                            if (pe - pb > kRefNoisyMaxLen) {
                                continue;
                            }
                            if (!entry.padded.empty() && pb <= entry.padded.back().end
                                && pe - entry.padded.back().beg <= kRefNoisyMaxLen) {
                                entry.padded.back().end = std::max(entry.padded.back().end, pe);
                            } else {
                                entry.padded.push_back(pgphase_noisy::Interval{pb, pe});
                            }
                        }
                    }
                }
                ref_paths.push_back(std::move(entry));
            }
            const int pidx = it->second;
            const auto& rpath = ref_paths[pidx];
            if (rpath.length <= 0) {
                continue;
            }
            const path_handle_t ph = pgraph.get_path_handle(pname);
            auto node_ref_pos = [&](const handle_t& h, int& out_pos) -> bool {
                bool found = false;
                pgraph.for_each_step_on_handle(h, [&](const step_handle_t& step) {
                    if (!found && pgraph.get_path_handle_of_step(step) == ph) {
                        const size_t pos = pgraph.get_position_of_step(step);
                        if (pos <= static_cast<size_t>(std::numeric_limits<int>::max())) {
                            out_pos = static_cast<int>(pos);
                            found = true;
                        }
                    }
                });
                return found;
            };
            const handle_t hs = parts.sites->get_site_start(snarls[i]->net);
            const handle_t he = parts.sites->get_site_end(snarls[i]->net);
            int ps = 0;
            int pe = 0;
            if (!node_ref_pos(hs, ps) || !node_ref_pos(he, pe) || ps == pe) {
                continue;
            }
            const int ls = static_cast<int>(pgraph.get_length(hs));
            const int le = static_cast<int>(pgraph.get_length(he));
            int rbeg = 0;
            int rend = 0;
            if (ps < pe) {
                rbeg = std::min(ps + ls, pe);
                rend = pe;
            } else {
                rbeg = std::min(pe + le, ps);
                rend = ps;
            }
            int iv_idx = -1;
            const auto& pad = rpath.padded;
            auto ub = std::upper_bound(
                pad.begin(), pad.end(), rbeg,
                [](int val, const pgphase_noisy::Interval& iv) { return val < iv.beg; });
            for (ptrdiff_t k = static_cast<ptrdiff_t>(ub - pad.begin()) - 1; k >= 0; --k) {
                if (rbeg - pad[k].beg > kRefNoisyMaxLen) {
                    break;
                }
                if (pad[k].beg <= rbeg && rend <= pad[k].end) {
                    iv_idx = static_cast<int>(k);
                    break;
                }
            }
            ref_spans[i] = SnarlRefSpan{pidx, rbeg, rend, iv_idx};
        }
    }
    // Collect runs seeded at `threshold`, skipping sites already in `blocked` and treating them
    // as hard barriers so a second pass cannot cross or absorb primary runs.
    auto collect_runs = [&](double threshold, bool use_run_gaps, const vector<char>& blocked,
                            vector<Run>& out) {
        // Return whether a gap of `bases` bases leaves a read unexplained: it costs the read
        // `threshold` nats.
        auto unexplained_gap = [&](size_t bases) {
            const string gap(bases, 'A');
            const optional<double> spelled = calculator.sequence_nats(gap, gap);
            const optional<double> lacking = calculator.sequence_nats(gap, "");
            return bases > 0 && spelled && lacking && *spelled - *lacking >= threshold;
        };
        // The nats of a gap that enough reads to gain `threshold` have.
        const double gap_signal = clamp * (double)options.reads_needed_for(threshold, clamp);
        vector<double> sig(snarls.size());
        for (size_t i = 0; i < snarls.size(); ++i) {
            sig[i] = alone[i].signal;
        }
        const bool hifi_plegma = options.consensus.method == ConsensusMethod::plegma
                                 && options.consensus.use_repeat_consensus_ext();
        // Oversized SV-run splitting stays HiFi-only: long ONT reads stay coherent across
        // >950 bp runs, and splitting creates spurious SV FPs on ONT (chr21: 41 -> 34 FP).
        const bool hifi_split = !options.consensus.keep_homopolymer_lengths;
        constexpr size_t kCleanJunctionMinBases = 40;
        constexpr size_t kOversizedRunMaxBases = 950;
        constexpr size_t kOversizedRunMaxSnarls = 10;
        for (size_t i = 0; i < snarls.size(); ++i) {
            if (next[i] == none || blocked[i] || blocked[next[i]]) {
                continue;
            }
            // A gap that the reads have on the side of a bound that faces the other site is a
            // signal of both.
            const size_t gap = use_run_gaps
                                   ? std::max(alone[i].run_end_gap, alone[next[i]].run_start_gap)
                                   : std::max(alone[i].end_gap, alone[next[i]].start_gap);
            if (unexplained_gap(gap)) {
                sig[i] = std::max(sig[i], gap_signal);
                sig[next[i]] = std::max(sig[next[i]], gap_signal);
            } else if (hifi_plegma) {
                string jseq;
                int jkind = repeat_junction_kind(graph, nodes_after[i], &jseq);
                double min_sig = (jkind == 1) ? 0.5 : 1.5;
                if (jkind == 0 && !jseq.empty() && jseq.size() <= 20) {
                    const char bc = fast_upper(jseq[0]);
                    const bool single_base =
                        (bc == 'A' || bc == 'C' || bc == 'G' || bc == 'T')
                        && std::all_of(jseq.begin(), jseq.end(), [bc](char c) {
                               return fast_upper(c) == bc;
                           });
                    if (single_base) {
                        auto pure_hp_side = [&](const StagedSite& st, bool from_end) {
                            const CandidateAlleles& ca = st.alleles;
                            if (ca.walks.size() < 2) {
                                return false;
                            }
                            const handle_t hs = parts.sites->get_site_start(st.net);
                            const handle_t he = parts.sites->get_site_end(st.net);
                            const size_t bl = graph.get_length(hs);
                            const size_t al = graph.get_length(he);
                            size_t min_l = std::numeric_limits<size_t>::max();
                            size_t max_l = 0;
                            for (size_t a = 0; a < ca.walks.size(); ++a) {
                                const string sp = ca.sequence(graph, a);
                                if (ca.walks[a].size() < 2 || ca.walks[a].front() != hs
                                    || ca.walks[a].back() != he || sp.size() < bl + al) {
                                    return false;
                                }
                                const std::string_view inner(sp.data() + bl, sp.size() - bl - al);
                                min_l = std::min(min_l, inner.size());
                                max_l = std::max(max_l, inner.size());
                                if (!inner.empty()) {
                                    const char edge =
                                        fast_upper(from_end ? inner.back() : inner.front());
                                    if (edge != bc) {
                                        return false;
                                    }
                                }
                            }
                            return min_l != max_l;
                        };
                        if (pure_hp_side(*snarls[i], true)
                            && pure_hp_side(*snarls[next[i]], false)) {
                            jkind = 1;
                            min_sig = 0.25;
                        }
                    }
                }
                if (jkind > 0) {
                    const bool has_run_gap =
                        (jkind == 1)
                        && (alone[i].run_start_gap >= 2 || alone[i].run_end_gap >= 2
                            || alone[next[i]].run_start_gap >= 2
                            || alone[next[i]].run_end_gap >= 2);
                    const bool has_signal =
                        alone[i].signal >= min_sig || alone[next[i]].signal >= min_sig
                        || gap >= 1 || has_run_gap
                        || alone[i].start_gap >= 2 || alone[i].end_gap >= 2
                        || alone[next[i]].start_gap >= 2 || alone[next[i]].end_gap >= 2;
                    if (has_signal) {
                        sig[i] = std::max(sig[i], threshold);
                        sig[next[i]] = std::max(sig[next[i]], threshold);
                    }
                }
            }
        }
        // Rule A (HiFi-only): if any top-level snarl inside a padded extension_interval (<=500 bp)
        // containing >=2 consecutive chain members is noisy, force all members in that interval to
        // be seeded so they merge into one repeat-complete run.
        if (hifi_ref_noisy && kEnableRuleA) {
            for (size_t i = 0; i < snarls.size(); ++i) {
                if (!can_join(i) || follows[i]) {
                    continue;
                }
                size_t at = i;
                while (at != none) {
                    const auto& rs = ref_spans[at];
                    if (rs.path_idx < 0 || rs.iv_idx < 0 || blocked[at]) {
                        at = next[at];
                        continue;
                    }
                    vector<size_t> group;
                    size_t cur = at;
                    while (cur != none && !blocked[cur]
                           && ref_spans[cur].path_idx == rs.path_idx
                           && ref_spans[cur].iv_idx == rs.iv_idx) {
                        group.push_back(cur);
                        cur = next[cur];
                    }
                    if (group.size() >= 2) {
                        bool any_noisy = false;
                        for (const size_t m : group) {
                            if (alone[m].can_disagree || alone[m].signal >= 1.0
                                || alone[m].start_gap >= 1 || alone[m].end_gap >= 1
                                || alone[m].run_start_gap >= 1 || alone[m].run_end_gap >= 1) {
                                any_noisy = true;
                                break;
                            }
                        }
                        if (any_noisy) {
                            for (const size_t m : group) {
                                sig[m] = std::max(sig[m], threshold);
                            }
                        }
                    }
                    at = cur;
                }
            }
        }
        // Rule B helper (HiFi-only): stop chaining across a clean >=30 bp repeat-free zero-gap
        // anchor unless both sides share a padded extension_interval.
        auto is_clean_ref_anchor = [&](size_t left, size_t right) -> bool {
            if (!hifi_ref_noisy || !kEnableRuleB) {
                return false;
            }
            const auto& rl = ref_spans[left];
            const auto& rr = ref_spans[right];
            if (rl.path_idx < 0 || rl.path_idx != rr.path_idx) {
                return false;
            }
            if (rl.iv_idx >= 0 && rl.iv_idx == rr.iv_idx) {
                return false;
            }
            if (alone[left].end_gap != 0 || alone[right].start_gap != 0
                || alone[left].run_end_gap != 0 || alone[right].run_start_gap != 0) {
                return false;
            }
            int j_beg = 0;
            int j_end = 0;
            if (rl.end <= rr.beg) {
                j_beg = rl.end;
                j_end = rr.beg;
            } else if (rr.end <= rl.beg) {
                j_beg = rr.end;
                j_end = rl.beg;
            } else {
                return false;
            }
            if (j_end - j_beg < kCleanAnchorMinLen) {
                return false;
            }
            return pgphase_noisy::has_uncovered_stretch(
                ref_paths[rl.path_idx].raw, j_beg, j_end, kCleanAnchorMinLen);
        };
        auto is_clean_long_junction = [&](size_t left, size_t right) -> bool {
            if (!hifi_plegma) {
                return false;
            }
            if (hifi_split) {
                if (ref_spans[left].iv_idx >= 0
                    && ref_spans[left].iv_idx == ref_spans[right].iv_idx) {
                    return false;
                }
                if (alone[left].end_gap != 0 || alone[right].start_gap != 0
                    || alone[left].run_end_gap != 0 || alone[right].run_start_gap != 0) {
                    return false;
                }
            }
            constexpr size_t kCleanJunctionMinBases = 250;
            constexpr size_t kCleanStretchMinBases =
                2 * static_cast<size_t>(pgphase_noisy::kDefaultSplitFlank);
            if (bases_after[left] < kCleanJunctionMinBases) {
                return false;
            }
            string jseq;
            if (repeat_junction_kind(graph, nodes_after[left], &jseq) != 0) {
                return false;
            }
            if (jseq.size() < kCleanJunctionMinBases) {
                return false;
            }
            const auto ivs = pgphase_noisy::extension_intervals(jseq);
            return pgphase_noisy::has_uncovered_stretch(
                ivs, 0, static_cast<int>(jseq.size()),
                static_cast<int>(kCleanStretchMinBases));
        };
        // A seed is an unclaimed site whose reads have `threshold` nats that nothing called
        // explains.
        auto is_seed = [&](size_t i) { return !blocked[i] && sig[i] >= threshold; };

        // A run begins and ends at a seed, and holds every site between two of its seeds. Two
        // seeds that follow each other are in one run where at most `run_max_junction` bases lie
        // between them, in the nodes of the junctions and in the sites that are no seeds, and the
        // run has no more bases between its outer bounds than `run_cap`. The
        // bases of a site are those of its longest called sequence. A run is tested where it has
        // two or more members.
        for (size_t i = 0; i < snarls.size(); ++i) {
            if (!can_join(i) || follows[i]) {
                continue;
            }
            Run run;
            size_t bases = 0;
            // The sites after the run's last seed, which are no seeds, and the bases after that
            // seed: theirs, and those of the junctions.
            vector<size_t> skipped;
            size_t between = 0;
            auto is_clean_non_repeat_junction = [&](size_t left, size_t right) -> bool {
                if (bases_after[left] < kCleanJunctionMinBases) {
                    return false;
                }
                if (alone[left].end_gap != 0 || alone[right].start_gap != 0
                    || alone[left].run_end_gap != 0 || alone[right].run_start_gap != 0) {
                    return false;
                }
                string jseq;
                if (repeat_junction_kind(graph, nodes_after[left], &jseq) != 0) {
                    return false;
                }
                if (jseq.size() < kCleanJunctionMinBases) {
                    return false;
                }
                if (jseq.size() > 200) {
                    const std::string_view head(jseq.data(), 100);
                    const std::string_view tail(jseq.data() + jseq.size() - 100, 100);
                    if (is_low_complexity_repeat(head) || is_low_complexity_repeat(tail)
                        || has_edge_repeat(head, false) || has_edge_repeat(tail, true)) {
                        return false;
                    }
                    const size_t edge_len = std::min<size_t>(jseq.size(), 150);
                    const auto head_ivs = pgphase_noisy::extension_intervals(
                        std::string_view(jseq.data(), edge_len));
                    const auto tail_ivs = pgphase_noisy::extension_intervals(
                        std::string_view(jseq.data() + jseq.size() - edge_len, edge_len));
                    const auto hw = pgphase_noisy::widen_interval(head_ivs, 0, 1);
                    if (hw.end >= pgphase_noisy::kDefaultSplitFlank) {
                        return false;
                    }
                    const int tlen = static_cast<int>(edge_len);
                    const auto tw = pgphase_noisy::widen_interval(tail_ivs, tlen - 1, tlen);
                    if (tlen - tw.beg >= pgphase_noisy::kDefaultSplitFlank) {
                        return false;
                    }
                } else {
                    const auto ivs = pgphase_noisy::extension_intervals(jseq);
                    const int jlen = static_cast<int>(jseq.size());
                    const int mid = pgphase_noisy::widest_gap_middle(ivs, 0, jlen);
                    if (mid < 0) {
                        return false;
                    }
                    if (jlen >= 2 * pgphase_noisy::kDefaultSplitFlank
                        && !pgphase_noisy::is_split_flank_clean(
                            ivs, mid, pgphase_noisy::kDefaultSplitFlank)) {
                        return false;
                    }
                }
                return true;
            };
            // Recursively split oversized HiFi runs (>950 bp interior span or >10 snarls) at the
            // most balanced clean non-repeat interior boundary (>=40 bp, zero boundary gaps).
            // Runs <=950 bp and <=10 snarls stay intact so 500-800 bp compound repeats do not
            // regress. Zero extra fetch_spanning calls and zero Pass-2 retry loop.
            function<void(Run)> emit_run = [&](Run candidate) {
                if (candidate.members.size() <= 1) {
                    return;
                }
                if (!hifi_split) {
                    out.push_back(std::move(candidate));
                    return;
                }
                const size_t n = candidate.members.size();
                size_t total_span = 0;
                vector<size_t> left_spans(n, 0);
                for (size_t idx = 0; idx < n; ++idx) {
                    total_span += alone[candidate.members[idx]].longest;
                    left_spans[idx] = total_span;
                    if (idx + 1 < n) {
                        total_span += bases_after[candidate.members[idx]];
                    }
                }
                if (total_span <= kOversizedRunMaxBases && n <= kOversizedRunMaxSnarls) {
                    out.push_back(std::move(candidate));
                    return;
                }
                // Tier-2 fallback (HiFi-only): when an oversized run contains an SV-sized member
                // (>=200 bp) merged with small sites (e.g. a poly-A/T indel merged into a >2 kb SV
                // window), split across a junction holding a >=60 bp repeat-free interior anchor
                // strictly between edge gaps. Dense small-variant clusters are left untouched.
                constexpr size_t kSvMemberMinBases = 200;
                bool has_sv_member = false;
                for (size_t m : candidate.members) {
                    if (alone[m].longest >= kSvMemberMinBases) {
                        has_sv_member = true;
                        break;
                    }
                }
                auto is_interior_clean_junction = [&](size_t left, size_t right) -> bool {
                    if (!has_sv_member) {
                        return false;
                    }
                    const size_t min_clean = 2 * static_cast<size_t>(pgphase_noisy::kDefaultSplitFlank);
                    const size_t left_gap = std::max(alone[left].end_gap, alone[left].run_end_gap);
                    const size_t right_gap = std::max(alone[right].start_gap, alone[right].run_start_gap);
                    if (bases_after[left] < left_gap + right_gap + min_clean) {
                        return false;
                    }
                    string jseq;
                    for (const handle_t& h : nodes_after[left]) {
                        jseq += graph.get_sequence(h);
                    }
                    if (jseq.size() < left_gap + right_gap + min_clean) {
                        return false;
                    }
                    const auto ivs = pgphase_noisy::extension_intervals(jseq);
                    return pgphase_noisy::has_uncovered_stretch(
                        ivs, static_cast<int>(left_gap),
                        static_cast<int>(jseq.size() - right_gap),
                        static_cast<int>(min_clean));
                };
                size_t best_k = none;
                size_t best_diff = std::numeric_limits<size_t>::max();
                size_t best_jlen = 0;
                for (int tier = 0; tier < 2 && best_k == none; ++tier) {
                    for (size_t k = 1; k < n; ++k) {
                        const size_t ml = candidate.members[k - 1];
                        const size_t mr = candidate.members[k];
                        const bool ok = (tier == 0) ? is_clean_non_repeat_junction(ml, mr)
                                                    : is_interior_clean_junction(ml, mr);
                        if (!ok) {
                            continue;
                        }
                        const size_t lspan = left_spans[k - 1];
                        const size_t jlen = bases_after[ml];
                        const size_t rspan = total_span > lspan + jlen ? total_span - lspan - jlen : 0;
                        const size_t diff = lspan > rspan ? lspan - rspan : rspan - lspan;
                        if (best_k == none || diff < best_diff
                            || (diff == best_diff && jlen > best_jlen)) {
                            best_k = k;
                            best_diff = diff;
                            best_jlen = jlen;
                        }
                    }
                }
                if (best_k == none) {
                    out.push_back(std::move(candidate));
                    return;
                }
                Run left_run;
                left_run.members.assign(candidate.members.begin(),
                                        candidate.members.begin() + best_k);
                left_run.junctions.assign(candidate.junctions.begin(),
                                          candidate.junctions.begin() + (best_k - 1));
                Run right_run;
                right_run.members.assign(candidate.members.begin() + best_k,
                                         candidate.members.end());
                right_run.junctions.assign(candidate.junctions.begin() + best_k,
                                           candidate.junctions.end());
                emit_run(std::move(left_run));
                emit_run(std::move(right_run));
            };
            auto close = [&]() {
                if (run.members.size() > 1) {
                    emit_run(std::move(run));
                }
                run = Run();
                bases = 0;
                skipped.clear();
                between = 0;
            };
            size_t before = none;
            for (size_t at = i; at != none; before = at, at = next[at]) {
                if (blocked[at]) {
                    close();
                    continue;
                }
                if (!run.members.empty()
                    && (is_clean_ref_anchor(before, at)
                        || is_clean_long_junction(before, at))) {
                    close();
                }
                if (!run.members.empty()) {
                    between += bases_after[before];
                }
                if (!is_seed(at)) {
                    if (!run.members.empty()) {
                        skipped.push_back(at);
                        between += alone[at].longest;
                    }
                    continue;
                }
                if (!run.members.empty()
                    && (between > options.run_max_junction
                        || bases + between + alone[at].longest > run_cap)) {
                    close();
                }
                if (!run.members.empty()) {
                    skipped.push_back(at);
                    for (const size_t member : skipped) {
                        run.junctions.push_back(nodes_after[run.members.back()]);
                        run.members.push_back(member);
                    }
                    bases += between;
                    skipped.clear();
                    between = 0;
                } else {
                    run.members.push_back(at);
                }
                bases += alone[at].longest;
            }
            close();
        }
    };
    const double seed_gain = options.effective_run_min_gain();
    vector<Run> tested;
    vector<char> claimed(snarls.size(), 0);
    collect_runs(seed_gain, true, claimed, tested);
    if (seed_gain > options.min_gain) {
        for (const Run& run : tested) {
            for (const size_t member : run.members) {
                claimed[member] = 1;
            }
        }
        collect_runs(options.min_gain, false, claimed, tested);
    }
    return tested;
}

namespace {

constexpr size_t kMaxRepeatExtBases = 400;
constexpr size_t kMaxNoisyRepeatExtBases = 700;
constexpr size_t kNoisyRepeatMaxLead = 16;
constexpr size_t kMaxRepeatExtNodes = 96;
constexpr size_t kMaxAnchorNodeLen = 400;

struct LinearRepeatExt {
    handle_t ext_start;
    handle_t ext_end;
    /// Handles from `ext_start` through `orig_start`, both included (empty if not extended left;
    /// `size() >= 2` when extended left).
    vector<handle_t> left_nodes;
    /// Handles from `orig_end` through `ext_end`, both included (empty if not extended right;
    /// `size() >= 2` when extended right).
    vector<handle_t> right_nodes;
    /// Sequence inserted between `ext_start` and original interior (empty if not extended).
    string left_seq;
    /// Sequence inserted between original interior and `ext_end` (empty if not extended).
    string right_seq;
    /// Flank sequence ending at `ext_start` (>= `min_flank` when linear chain allows).
    string ext_before;
    /// Flank sequence starting at `ext_end` (>= `min_flank` when linear chain allows).
    string ext_after;

    bool extended() const { return !left_nodes.empty() || !right_nodes.empty(); }
};

/// Detect shortest repeat period `p` in `1..6` at the start of `s` (requiring at least
/// `max(2*p, 4)` bases of exact period-`p` repetition), returning 0 if none.
size_t detect_leading_period(const string& s) {
    for (size_t p = 1; p <= 6; ++p) {
        const size_t need = std::max<size_t>(2 * p, 4);
        if (s.size() < need) {
            continue;
        }
        bool ok = true;
        for (size_t i = p; i < need; ++i) {
            if (fast_upper(s[i]) != fast_upper(s[i - p])) {
                ok = false;
                break;
            }
        }
        if (ok) {
            return p;
        }
    }
    return 0;
}

/// Detect a leading exact or compound tandem repeat in `s`.
/// Returns `{period, run_len}` where `period` is the initial repeat period (0 if none) and
/// `run_len` covers up to 4 chained exact tandem tracts (allowing a 1-2 bp anchor offset for
/// period 2..6 repeats so shifted STR junctions are widened whole).
std::pair<size_t, size_t> detect_leading_repeat(const string& s, bool* used_offset = nullptr) {
    if (used_offset != nullptr) {
        *used_offset = false;
    }
    size_t p = detect_leading_period(s);
    size_t start_off = 0;
    if (p == 0) {
        for (size_t off : {size_t(1), size_t(2)}) {
            if (s.size() <= off) {
                break;
            }
            for (size_t cand_p = 2; cand_p <= 6; ++cand_p) {
                const size_t need = std::max<size_t>(2 * cand_p, 8);
                if (off + need > s.size()) {
                    continue;
                }
                bool ok = true;
                for (size_t i = cand_p; i < need; ++i) {
                    if (fast_upper(s[off + i]) != fast_upper(s[off + i - cand_p])) {
                        ok = false;
                        break;
                    }
                }
                if (ok) {
                    p = cand_p;
                    start_off = off;
                    if (used_offset != nullptr) {
                        *used_offset = true;
                    }
                    break;
                }
            }
            if (p > 0) {
                break;
            }
        }
    }
    if (p == 0) {
        return {0, 0};
    }
    size_t run_len = start_off + p;
    while (run_len < s.size() && fast_upper(s[run_len]) == fast_upper(s[run_len - p])) {
        ++run_len;
    }
    // For period >= 2 repeats, tolerate a single 1-bp mismatch or interruption when >= 10 bp
    // of the same period-p repeat continues immediately after (low-complexity widening).
    // Keep initial period detection unchanged so `for_trigger`
    // stays selective.
    if (p >= 2 && run_len >= start_off + 2 * p
        && run_len < std::min(s.size(), kMaxRepeatExtBases)) {
        const size_t mm = run_len;
        // Case A: 1-bp substitution at `mm` (phase preserved; at `mm + p` compare to `mm - p`).
        size_t cont = mm + 1;
        while (cont < s.size()) {
            const size_t ref_idx = (cont == mm + p) ? (cont - 2 * p) : (cont - p);
            if (fast_upper(s[cont]) != fast_upper(s[ref_idx])) {
                break;
            }
            ++cont;
        }
        // Case B: 1-bp insertion/interruption at `mm` (period-p repeat resumes at `mm + 1`).
        if (cont < mm + 1 + 10 && mm + 1 + p < s.size()) {
            size_t cont_b = mm + 1 + p;
            while (cont_b < s.size() && fast_upper(s[cont_b]) == fast_upper(s[cont_b - p])) {
                ++cont_b;
            }
            if (cont_b >= mm + 1 + std::max<size_t>(10, 2 * p)) {
                cont = cont_b;
            }
        }
        if (cont >= mm + 1 + 10) {
            run_len = cont;
        }
    }
    // Continue across up to 3 additional chained tandem-repeat tracts (e.g. (TC)*(CCCT)*).
    for (int tract = 1; tract < 4 && run_len < std::min(s.size(), kMaxRepeatExtBases); ++tract) {
        size_t best_end = run_len;
        for (size_t delta : {size_t(0), size_t(1)}) {
            const size_t base_off = run_len + delta;
            if (base_off >= s.size()) {
                break;
            }
            for (size_t p2 = 1; p2 <= 6; ++p2) {
                const size_t need = std::max<size_t>(2 * p2, 8);
                if (base_off + need > s.size()) {
                    continue;
                }
                bool ok = true;
                for (size_t i = p2; i < need; ++i) {
                    if (fast_upper(s[base_off + i]) != fast_upper(s[base_off + i - p2])) {
                        ok = false;
                        break;
                    }
                }
                if (ok) {
                    size_t end2 = base_off + p2;
                    while (end2 < s.size() && fast_upper(s[end2]) == fast_upper(s[end2 - p2])) {
                        ++end2;
                    }
                    if (end2 > best_end) {
                        best_end = end2;
                    }
                }
            }
        }
        if (best_end <= run_len) {
            break;
        }
        run_len = best_end;
    }
    return {p, std::min(run_len, s.size())};
}

LinearRepeatExt extend_linear_repeat_bounds(const HandleGraph& graph, handle_t start,
                                            handle_t end, size_t min_flank,
                                            const unordered_set<nid_t>* snarl_bounds,
                                            size_t start_gap, size_t end_gap,
                                            bool for_trigger,
                                            bool use_noisy_intervals) {
    LinearRepeatExt ext;
    ext.ext_start = start;
    ext.ext_end = end;
    ext.ext_before = graph.get_sequence(start);
    ext.ext_after = graph.get_sequence(end);
    if (start == end) {
        return ext;
    }
    const size_t max_ext_bases = use_noisy_intervals ? kMaxNoisyRepeatExtBases : kMaxRepeatExtBases;

    auto step_linear = [&](handle_t cur, handle_t& out, bool is_left, handle_t forbid) -> bool {
        if (graph.get_degree(cur, is_left) != 1) {
            return false;
        }
        size_t seen = 0;
        graph.follow_edges(cur, is_left, [&](const handle_t& h) {
            out = h;
            ++seen;
        });
        return seen == 1 && graph.get_degree(out, !is_left) == 1 && out != forbid;
    };

    auto extend_side = [&](bool is_left, handle_t origin, handle_t other, size_t gap,
                           string& flank_out, vector<handle_t>& ext_nodes, string& ext_seq,
                           handle_t& ext_bound) {
        auto append_walked = [&](string& walked, const string& seq) {
            if (is_left) {
                walked.append(seq.rbegin(), seq.rend());
            } else {
                walked += seq;
            }
        };
        // Walk outward along unique linear nodes, building outward-oriented repeat text.
        {
            vector<handle_t> chain{origin};
            vector<size_t> node_end_off{flank_out.size()};
            string walked = is_left ? string(flank_out.rbegin(), flank_out.rend()) : flank_out;
            handle_t cur = origin;
            while (walked.size() < max_ext_bases && chain.size() < kMaxRepeatExtNodes) {
                handle_t nxt;
                if (!step_linear(cur, nxt, is_left, other)
                    || std::find(chain.begin(), chain.end(), nxt) != chain.end()) {
                    break;
                }
                append_walked(walked, graph.get_sequence(nxt));
                chain.push_back(nxt);
                node_end_off.push_back(walked.size());
                cur = nxt;
                if (snarl_bounds != nullptr && snarl_bounds->contains(graph.get_id(nxt))) {
                    break;
                }
            }
            bool used_off = false;
            auto [p, run_len] = detect_leading_repeat(walked, &used_off);
            if (use_noisy_intervals) {
                const size_t noisy_len =
                    noisy_leading_repeat_len(walked, for_trigger ? 1 : kNoisyRepeatMaxLead);
                if (!for_trigger && noisy_len > run_len) {
                    run_len = std::min(noisy_len, walked.size());
                    if (p == 0) {
                        p = 2;
                    }
                } else if (for_trigger && p == 0 && noisy_len >= 12) {
                    p = 2;
                    run_len = std::min(noisy_len, walked.size());
                }
            }
            const bool trigger_ok = !for_trigger || p == 1 || run_len >= (used_off ? 10 : 8);
            if (p > 0 && trigger_ok) {
                // Pick the node containing the first non-repeat base (offset `run_len`).
                size_t stop_idx = 0;
                while (stop_idx + 1 < chain.size() && run_len >= node_end_off[stop_idx]) {
                    ++stop_idx;
                }
                if (run_len < node_end_off[stop_idx]) {
                    // If `chain[stop_idx]` holds repeat bases at its inner end, step 1 node past
                    // it so the whole repeat tract (and any nearby indel) sits inside the site.
                    const bool anchor_has_repeat =
                        (stop_idx == 0) ? (run_len >= 4) : (run_len > node_end_off[stop_idx - 1]);
                    const bool can_step_past =
                        anchor_has_repeat
                        && graph.get_length(chain[stop_idx]) <= kMaxAnchorNodeLen
                        && (snarl_bounds == nullptr || stop_idx == 0
                            || !snarl_bounds->contains(graph.get_id(chain[stop_idx])));
                    if (can_step_past && node_end_off[stop_idx] <= max_ext_bases + kMaxAnchorNodeLen) {
                        if (stop_idx + 1 < chain.size()) {
                            ++stop_idx;
                        } else if (chain.size() < kMaxRepeatExtNodes) {
                            handle_t nxt;
                            if (step_linear(chain[stop_idx], nxt, is_left, other)
                                && std::find(chain.begin(), chain.end(), nxt) == chain.end()) {
                                append_walked(walked, graph.get_sequence(nxt));
                                chain.push_back(nxt);
                                node_end_off.push_back(walked.size());
                                ++stop_idx;
                            }
                        }
                    }
                }
                while (p >= 2 && stop_idx > 0 && snarl_bounds != nullptr
                       && snarl_bounds->contains(graph.get_id(chain[stop_idx]))) {
                    const string anchor_seq = graph.get_sequence(chain[stop_idx]);
                    string interior;
                    for (size_t i = stop_idx; i > 0 && interior.size() < 16; --i) {
                        const string seg = graph.get_sequence(chain[i - 1]);
                        interior = is_left ? (interior + seg) : (seg + interior);
                    }
                    if (boundary_ends_in_hp(anchor_seq, interior, is_left)
                        || (p == 1 && run_len >= node_end_off[stop_idx - 1])) {
                        --stop_idx;
                    } else {
                        break;
                    }
                }
                const bool bounded_str_stop =
                    stop_idx > 0 && p >= 2 && snarl_bounds != nullptr
                    && snarl_bounds->contains(graph.get_id(chain[stop_idx]))
                    && node_end_off[stop_idx - 1] >= 4;
                if (stop_idx > 0 && (run_len < node_end_off[stop_idx] || bounded_str_stop)) {
                    ext_bound = chain[stop_idx];
                    if (is_left) {
                        for (size_t i = stop_idx;; --i) {
                            ext_nodes.push_back(chain[i]);
                            if (i == 0) {
                                break;
                            }
                        }
                        for (size_t i = 1; i < ext_nodes.size(); ++i) {
                            ext_seq += graph.get_sequence(ext_nodes[i]);
                        }
                    } else {
                        for (size_t i = 0; i <= stop_idx; ++i) {
                            ext_nodes.push_back(chain[i]);
                        }
                        for (size_t i = 0; i + 1 < ext_nodes.size(); ++i) {
                            ext_seq += graph.get_sequence(ext_nodes[i]);
                        }
                    }
                    flank_out = graph.get_sequence(ext_bound);
                }
            }
        }
        // Gap-extension fallback when repeat detection found no extension.
        if (ext_nodes.empty() && gap >= 2 && graph.get_length(origin) <= kMaxAnchorNodeLen) {
            static constexpr size_t kMaxGapExtNodes = 64;
            const size_t want_extra = std::min<size_t>(gap + 8, 40);
            vector<handle_t> chain{origin};
            string acc = graph.get_sequence(origin);
            const size_t orig_len = acc.size();
            handle_t cur = origin;
            bool committed = false;
            while (chain.size() < kMaxGapExtNodes) {
                handle_t nxt;
                if (!step_linear(cur, nxt, is_left, other)
                    || std::find(chain.begin(), chain.end(), nxt) != chain.end()) {
                    break;
                }
                const string ns = graph.get_sequence(nxt);
                const bool hit_bound = (snarl_bounds != nullptr
                                        && snarl_bounds->contains(graph.get_id(nxt)));
                const bool in_hp = boundary_ends_in_hp(ns, acc, is_left);
                if (!in_hp && acc.size() - orig_len >= want_extra) {
                    chain.push_back(nxt);
                    committed = true;
                    break;
                }
                if (hit_bound || ns.size() > kMaxAnchorNodeLen
                    || acc.size() + ns.size() > max_ext_bases) {
                    if (!in_hp && acc.size() >= gap) {
                        chain.push_back(nxt);
                        committed = true;
                    }
                    break;
                }
                chain.push_back(nxt);
                acc = is_left ? (ns + acc) : (acc + ns);
                cur = nxt;
            }
            if (committed && chain.size() >= 2) {
                ext_bound = chain.back();
                if (is_left) {
                    ext_nodes.assign(chain.rbegin(), chain.rend());
                } else {
                    ext_nodes = std::move(chain);
                }
                ext_seq = std::move(acc);
                flank_out = graph.get_sequence(ext_bound);
            }
        }
    };

    extend_side(true, start, end, start_gap, ext.ext_before, ext.left_nodes, ext.left_seq,
                ext.ext_start);
    extend_side(false, end, start, end_gap, ext.ext_after, ext.right_nodes, ext.right_seq,
                ext.ext_end);

    // Gather at least `min_flank` sequence into `ext_before` / `ext_after` along unique linear
    // nodes without shifting `ext_start` / `ext_end`.
    auto gather_flank = [&](bool is_left, handle_t bound, handle_t forbid, string& flank) {
        if (flank.size() >= min_flank) {
            return;
        }
        vector<handle_t> seen{bound};
        handle_t cur = bound;
        while (flank.size() < min_flank && seen.size() < kMaxRepeatExtNodes) {
            handle_t nxt;
            if (!step_linear(cur, nxt, is_left, forbid)
                || std::find(seen.begin(), seen.end(), nxt) != seen.end()) {
                break;
            }
            const string ns = graph.get_sequence(nxt);
            flank = is_left ? (ns + flank) : (flank + ns);
            seen.push_back(nxt);
            cur = nxt;
        }
    };
    gather_flank(true, ext.ext_start, end, ext.ext_before);
    gather_flank(false, ext.ext_end, start, ext.ext_after);
    return ext;
}

bool linear_repeat_extends(const HandleGraph& graph, handle_t start, handle_t end,
                           const unordered_set<nid_t>* snarl_bounds,
                           bool use_noisy_intervals) {
    return extend_linear_repeat_bounds(graph, start, end, 0, snarl_bounds, 0, 0, true,
                                       use_noisy_intervals).extended();
}

vector<AlleleLikelihoodCalculator::SpanningRead> fetch_spanning_with_ext(
        const ReadConsensusStep::Parts& parts, const vector<StagedSite*>& snarls,
        const ReadConsensusStep::Run& run, const LinearRepeatExt& ext,
        size_t* start_flank_out = nullptr, size_t* end_flank_out = nullptr) {
    const HandleGraph& graph = *parts.graph;
    const size_t count = run.members.size();
    CandidateAlleles across;
    size_t most_walks = 0;
    for (const size_t i : run.members) {
        most_walks = std::max(most_walks, snarls[i]->alleles.walks.size());
    }
    for (size_t w = 0; w < most_walks; ++w) {
        Traversal walk;
        if (ext.left_nodes.size() >= 2) {
            walk.insert(walk.end(), ext.left_nodes.begin(), ext.left_nodes.end() - 1);
        }
        for (size_t m = 0; m < count; ++m) {
            const vector<Traversal>& walks = snarls[run.members[m]]->alleles.walks;
            const Traversal& part = walks[std::min(w, walks.size() - 1)];
            if (m == 0) {
                walk.insert(walk.end(), part.begin(), part.end());
                continue;
            }
            walk.insert(walk.end(), run.junctions[m - 1].begin() + 1, run.junctions[m - 1].end());
            walk.insert(walk.end(), part.begin() + 1, part.end());
        }
        if (ext.right_nodes.size() >= 2) {
            walk.insert(walk.end(), ext.right_nodes.begin() + 1, ext.right_nodes.end());
        }
        across.walks.push_back(std::move(walk));
    }
    const MaterializedSite view{ext.ext_start, graph.get_length(ext.ext_start), ext.ext_end, 0,
                                across};
    return parts.genotyper->calculator().spanning_reads(view, start_flank_out, end_flank_out);
}

string tail_flank(const string& s, size_t n) {
    return (n == 0 || s.size() <= n) ? (n == 0 ? "" : s) : s.substr(s.size() - n);
}

string head_flank(const string& s, size_t n) {
    return (n == 0 || s.size() <= n) ? (n == 0 ? "" : s) : s.substr(0, n);
}

optional<string> apply_keep_hp(const string& sequence, const string& backbone,
                               const ReadConsensusParams& params, const string& before,
                               const string& after) {
    if (!params.keep_homopolymer_lengths || params.homopolymer_min_run == 0) {
        return sequence;
    }
    const string left =
        before.substr(before.size() - std::min(before.size(), params.homopolymer_min_run));
    const string right = after.substr(0, params.homopolymer_min_run);
    optional<string> kept = keep_homopolymer_lengths(
        left + sequence + right, left + backbone + right, params.aligner,
        params.homopolymer_min_run);
    if (!kept || !kept->starts_with(left) || !kept->ends_with(right)
        || kept->size() < left.size() + right.size()) {
        return keep_homopolymer_lengths(sequence, backbone, params.aligner,
                                        params.homopolymer_min_run);
    }
    return kept->substr(left.size(), kept->size() - left.size() - right.size());
}

}  // namespace

vector<AlleleLikelihoodCalculator::SpanningRead> ReadConsensusStep::fetch_spanning(
        const Parts& parts, const vector<StagedSite*>& snarls, const Run& run,
        size_t* start_flank_out, size_t* end_flank_out) const {
    const HandleGraph& graph = *parts.graph;
    // The reads that span the run are those that span a snarl with the run's two outer bounds.
    // Its walks say which way the run reads each node: they are the members' walks, joined.
    CandidateAlleles across;
    size_t most_walks = 0;
    for (const size_t i : run.members) {
        most_walks = std::max(most_walks, snarls[i]->alleles.walks.size());
    }
    for (size_t w = 0; w < most_walks; ++w) {
        across.walks.push_back(*join_walks(snarls, run, [w](const StagedSite& member) {
            return optional<int>((int)std::min(w, member.alleles.walks.size() - 1));
        }));
    }
    const handle_t start = parts.sites->get_site_start(snarls[run.members.front()]->net);
    const handle_t end = parts.sites->get_site_end(snarls[run.members.back()]->net);
    const MaterializedSite view{start, graph.get_length(start), end, 0, across};
    return parts.genotyper->calculator().spanning_reads(view, start_flank_out, end_flank_out);
}

vector<int> ReadConsensusStep::strands_of(
        const Parts& parts, const vector<StagedSite*>& snarls, const Run& run,
        const vector<AlleleLikelihoodCalculator::SpanningRead>& reads,
        const bool (&crosses)[2], bool* phased_ok) const {
    // Put each read on the strand that its strand log-odds at the members, summed, favour.
    const bool one_strand = !crosses[0] || !crosses[1];
    vector<int> strand_of(reads.size(), one_strand ? (crosses[0] ? 0 : 1) : -1);
    if (!one_strand) {
        // Compute leave-run-out strand log-odds excluding every member of the run at once.
        // Summing per-member `read_strand_log_odds` counts outside evidence once per member and
        // leaks every other member's own log-odds back in.
        vector<size_t> member_keys;
        member_keys.reserve(run.members.size());
        for (const size_t i : run.members) {
            member_keys.push_back(snarls[i]->record_key);
        }
        const ReadStrandTable::ExcludedSites excluded =
            parts.read_strands->prepare_excluded_sites(member_keys);
        vector<double> favour(reads.size(), 0.0);
        for (size_t r = 0; r < reads.size(); ++r) {
            const double log_odds =
                parts.read_strands->read_strand_log_odds_excluding(excluded, reads[r].name);
            favour[r] = std::isfinite(log_odds) ? log_odds : 0.0;
        }
        size_t told = 0;
        for (size_t r = 0; r < reads.size(); ++r) {
            if (favour[r] != 0.0) {
                strand_of[r] = favour[r] > 0.0 ? 0 : 1;
                ++told;
            }
        }
        const bool ok = (2 * told >= reads.size());
        if (phased_ok != nullptr) {
            *phased_ok = ok;
        }
        if (!ok && phased_ok == nullptr) {
            std::ranges::fill(strand_of, 0);
        }
    } else if (phased_ok != nullptr) {
        *phased_ok = true;
    }
    return strand_of;
}

void ReadConsensusStep::test_strand(const Parts& parts,
                                    const vector<AlleleLikelihoodCalculator::SpanningRead>& reads,
                                    const vector<int>& strand_of, int strand,
                                    const string& called, const string& before,
                                    const string& after, RunFinding& found) const {
    const AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    RunFinding::Strand& on = found.strands[strand];
    // The strand's reads. Each gains one read's say at most.
    vector<string> bases;
    vector<bool> is_reverse;
    size_t strand_total = 0;
    size_t dropped_long = 0;
    for (size_t r = 0; r < reads.size(); ++r) {
        if (strand_of[r] != strand) {
            continue;
        }
        ++strand_total;
        if (reads[r].length > max_bases) {
            found.long_reads.note(0, reads[r].length, max_bases);
            ++dropped_long;
            continue;
        }
        bases.push_back(reads[r].bases);
        is_reverse.push_back(reads[r].is_reverse);
    }
    on.reads = bases.size();
    if (dropped_long > 0 && (dropped_long >= 2 || dropped_long * 10 >= strand_total)) {
        found.over_cap = true;
        return;
    }
    if (clamp * (double)bases.size() < options.min_gain) {
        return;
    }
    optional<string> consensus = read_consensus(bases, called, options.consensus, before, after,
                                                is_reverse);
    if (!consensus || *consensus == called) {
        return;
    }
    on.candidate = true;
    // The consensus becomes an allele where the reads gain `min_gain` nats by it. A read
    // is scored first against the one of the two whose length is nearer its own, and
    // against the other only as far as that can be within one read's say of the first:
    // below that, the difference is one read's say whatever the score.
    const double gain = score_candidate_gain(calculator, bases, is_reverse, called, *consensus,
                                             before, after);
    if (gain >= options.min_gain) {
        on.consensus = std::move(consensus);
    }
}

double ReadConsensusStep::score_candidate_gain(const AlleleLikelihoodCalculator& calculator,
                                               const vector<string>& bases,
                                               const vector<bool>& is_reverse,
                                               const string& called, const string& candidate,
                                               const string& before, const string& after,
                                               bool* is_hp_out) const {
    const HomopolymerModel* hp_model = calculator.hp_model();
    PureHomopolymerSite hp_site;
    if (hp_model != nullptr) {
        hp_site = detect_pure_homopolymer_site({called, candidate}, before, after, *hp_model);
    }
    if (is_hp_out != nullptr) {
        *is_hp_out = hp_site.active();
    }
    double gain = 0.0;
    for (size_t i = 0; i < bases.size(); ++i) {
        const string& read = bases[i];
        if (hp_site.active()) {
            const optional<int> obs_m = measure_pure_homopolymer_read(hp_site, read);
            if (obs_m.has_value()) {
                const int strand = is_reverse[i] ? HP_STRAND_REV : HP_STRAND_FWD;
                const double ll_cons = hp_model->ln_prob(
                    hp_site.base, hp_site.left, hp_site.right, hp_site.allele_lengths[1], *obs_m,
                    strand);
                const double ll_call = hp_model->ln_prob(
                    hp_site.base, hp_site.left, hp_site.right, hp_site.allele_lengths[0], *obs_m,
                    strand);
                gain += std::clamp(ll_cons - ll_call, -clamp, clamp);
                continue;
            }
        }
        auto apart = [&](const string& sequence) {
            return read.size() > sequence.size() ? read.size() - sequence.size()
                                                 : sequence.size() - read.size();
        };
        const bool consensus_first = apart(candidate) <= apart(called);
        const string& first = consensus_first ? candidate : called;
        const string& second = consensus_first ? called : candidate;
        const int strand = is_reverse[i] ? HP_STRAND_REV : HP_STRAND_FWD;
        const string* bf = (hp_model != nullptr) ? &before : nullptr;
        const string* af = (hp_model != nullptr) ? &after : nullptr;
        const optional<double> near =
            calculator.sequence_nats(read, first, std::nullopt, bf, af, strand);
        const optional<double> far =
            near ? calculator.sequence_nats(read, second, *near - clamp, bf, af, strand)
                 : std::nullopt;
        if (near && far) {
            const double more = std::clamp(*near - *far, -clamp, clamp);
            gain += consensus_first ? more : -more;
        }
    }
    return gain;
}

void ReadConsensusStep::drop_spelled(const Parts& parts, const StagedSite& site,
                                     RunFinding& found) const {
    const HandleGraph& graph = *parts.graph;
    const handle_t start = parts.sites->get_site_start(site.net);
    const handle_t end = parts.sites->get_site_end(site.net);
    const CandidateAlleles& own = site.alleles;
    for (size_t a = 0; a < own.walks.size(); ++a) {
        const optional<string> spelled = bases_between(own.sequence(graph, a),
                                                 graph.get_length(start),
                                                 graph.get_length(end));
        for (RunFinding::Strand& on : found.strands) {
            if (on.consensus && on.consensus == spelled) {
                on.consensus.reset();
            }
        }
    }
}

bool ReadConsensusStep::try_direct_hp_consensus(const Parts& parts,
                                                  const AlleleSplicer& splicer,
                                                  const vector<StagedSite*>& snarls,
                                                  const Run& run,
                                                  const string (&called)[2],
                                                  const bool (&crosses)[2],
                                                  handle_t orig_start, handle_t orig_end,
                                                  size_t& read_count, RunFinding& found) const {
    const StagedSite& first_site = *snarls[run.members.front()];
    bool handled_direct_hp = false;

    const HomopolymerModel* hp_model = parts.genotyper->calculator().hp_model();
    const bool single_site_hp = (run.members.size() == 1 && first_site.alleles.walks.size() >= 2);
    if (!options.consensus.keep_homopolymer_lengths
        && hp_model != nullptr && crosses[0] && crosses[1]
        && orig_start != orig_end && (single_site_hp || run.members.size() > 1)) {
        const size_t before_len = parts.graph->get_length(orig_start);
        const size_t after_len = parts.graph->get_length(orig_end);
        vector<string> interiors;
        bool walks_ok = true;
        if (single_site_hp) {
            interiors.reserve(first_site.alleles.walks.size());
            for (size_t a = 0; a < first_site.alleles.walks.size(); ++a) {
                const Traversal& walk = first_site.alleles.walks[a];
                const string spelled = first_site.alleles.sequence(*parts.graph, a);
                if (walk.size() < 2 || walk.front() != orig_start || walk.back() != orig_end
                    || spelled.size() < before_len + after_len) {
                    walks_ok = false;
                    break;
                }
                interiors.push_back(
                    spelled.substr(before_len, spelled.size() - before_len - after_len));
            }
        } else {
            interiors.push_back(called[0]);
            if (called[1] != called[0]) {
                interiors.push_back(called[1]);
            }
            const optional<Traversal> ref_walk =
                join_walks(snarls, run, [](const StagedSite& member) {
                    return optional<int>(std::max(member.alleles.ref_allele, 0));
                });
            if (!ref_walk || ref_walk->size() < 2 || ref_walk->front() != orig_start
                || ref_walk->back() != orig_end) {
                walks_ok = false;
            } else {
                string ref_bases;
                for (const handle_t& node : *ref_walk) {
                    ref_bases += parts.graph->get_sequence(node);
                }
                const optional<string> ref_int =
                    bases_between(ref_bases, before_len, after_len);
                if (!ref_int) {
                    walks_ok = false;
                } else if (std::ranges::find(interiors, *ref_int) == interiors.end()) {
                    interiors.push_back(*ref_int);
                }
            }
            if (interiors.size() < 2) {
                // Multi-site runs must have distinct called/ref interiors to qualify as a
                // pure-HP site here; otherwise let the regular path handle them.
                walks_ok = false;
            }
        }
        if (walks_ok) {
            const GraphHomopolymerSite hp_site =
                detect_graph_homopolymer_site(*parts.graph, orig_start, orig_end, interiors,
                                              *hp_model);
            if (hp_site.active() && (single_site_hp || !hp_site.extended())) {
                const optional<int> called_n0 =
                    measure_pure_homopolymer_read(hp_site.hp, called[0]);
                const optional<int> called_n1 =
                    measure_pure_homopolymer_read(hp_site.hp, called[1]);
                if (called_n0.has_value() && called_n1.has_value()) {
                    vector<AlleleLikelihoodCalculator::HpReadObs> obs;
                    vector<int> strand_of;
                    bool phased_ok = false;
                    if (single_site_hp) {
                        const MaterializedSite view{orig_start, before_len, orig_end, 0,
                                                    first_site.alleles};
                        obs = parts.genotyper->calculator().homopolymer_observations(view,
                                                                                     hp_site);
                        strand_of.assign(obs.size(), -1);
                        size_t told = 0;
                        const size_t key = first_site.record_key;
                        thread_local unordered_map<uint64_t, double> tl_own;
                        tl_own.clear();
                        const bool have_own =
                            parts.read_strands->site_own_strand_log_odds(key, tl_own);
                        for (size_t r = 0; r < obs.size(); ++r) {
                            const double log_odds = parts.read_strands->read_strand_log_odds(
                                key, obs[r].name, have_own ? &tl_own : nullptr);
                            if (std::isfinite(log_odds) && log_odds != 0.0) {
                                strand_of[r] = log_odds > 0.0 ? 0 : 1;
                                ++told;
                            }
                        }
                        phased_ok = (2 * told >= obs.size());
                    } else {
                        const vector<AlleleLikelihoodCalculator::SpanningRead> span_reads =
                            fetch_spanning(parts, snarls, run);
                        const vector<int> all_strands =
                            strands_of(parts, snarls, run, span_reads, crosses, &phased_ok);
                        obs.reserve(span_reads.size());
                        strand_of.reserve(span_reads.size());
                        size_t told = 0;
                        for (size_t r = 0; r < span_reads.size(); ++r) {
                            const optional<int> m =
                                measure_pure_homopolymer_read(hp_site.hp, span_reads[r].bases);
                            if (!m.has_value()) {
                                continue;
                            }
                            AlleleLikelihoodCalculator::HpReadObs o;
                            o.name = span_reads[r].name;
                            o.obs_m = *m;
                            o.strand = span_reads[r].is_reverse ? HP_STRAND_REV : HP_STRAND_FWD;
                            obs.push_back(std::move(o));
                            strand_of.push_back(all_strands[r]);
                            if (all_strands[r] == 0 || all_strands[r] == 1) {
                                ++told;
                            }
                        }
                        phased_ok = phased_ok && !obs.empty() && (2 * told >= obs.size());
                    }
                    const size_t total_span_reads =
                        single_site_hp && first_site.score != nullptr
                            ? (size_t)first_site.score->spans.reads
                            : obs.size();
                    const size_t non_hp_reads =
                        total_span_reads > obs.size() ? (total_span_reads - obs.size()) : 0;
                    const bool has_non_hp_alt =
                        single_site_hp
                        && non_hp_reads >= options.reads_needed(clamp)
                        && non_hp_reads * 5 >= total_span_reads;
                    if (!has_non_hp_alt && obs.size() >= options.reads_needed(clamp)) {
                        const int called_n[2] = {*called_n0, *called_n1};
                        // The run length chosen for each strand: what it is called as, until
                        // its reads gain enough by another.
                        int chosen_n[2] = {called_n[0], called_n[1]};
                        const int min_interior_n =
                            (int)(hp_site.hp.prefix_b + hp_site.hp.suffix_b);
                        static constexpr char kBaseChars[4] = {'A', 'C', 'G', 'T'};
                        const char bc = kBaseChars[hp_site.hp.base];

                        vector<int> obs_vals;
                        obs_vals.reserve(obs.size());
                        for (const auto& o : obs) {
                            obs_vals.push_back(o.obs_m);
                        }
                        std::sort(obs_vals.begin(), obs_vals.end());
                        const int min_obs = obs_vals.front();
                        const int max_obs = obs_vals.back();
                        const int med_obs = obs_vals[obs_vals.size() / 2];
                        const int lo = std::max({2, min_obs - 1, med_obs - 25});
                        const int hi = std::min({hp_model->max_n(), max_obs + 1, med_obs + 25});

                        vector<int> cands;
                        for (int n = lo; n <= hi; ++n) {
                            cands.push_back(n);
                        }
                        cands.push_back(called_n[0]);
                        cands.push_back(called_n[1]);
                        std::sort(cands.begin(), cands.end());
                        cands.erase(std::unique(cands.begin(), cands.end()), cands.end());

                        auto ll_of = [&](int n, size_t r) {
                            return hp_model->ln_prob(hp_site.hp.base, hp_site.hp.left,
                                                     hp_site.hp.right, n, obs[r].obs_m,
                                                     obs[r].strand);
                        };
                        auto log_mix = [](double a, double b) {
                            if (a == b) {
                                return a;
                            }
                            const double hi_v = std::max(a, b);
                            return hi_v + std::log(0.5 + 0.5 * std::exp(-std::abs(a - b)));
                        };

                        bool needs_ext_fallback = false;
                        if (phased_ok) {
                            int raw_best_n[2] = {called_n[0], called_n[1]};
                            bool strand_checked[2] = {false, false};
                            for (int strand = 0; strand < 2; ++strand) {
                                vector<size_t> s_idx;
                                for (size_t r = 0; r < obs.size(); ++r) {
                                    if (strand_of[r] == strand) {
                                        s_idx.push_back(r);
                                    }
                                }
                                found.strands[strand].reads = s_idx.size();
                                if (clamp * (double)s_idx.size() < options.min_gain) {
                                    continue;
                                }
                                int best_n = called_n[strand];
                                double best_ll = -std::numeric_limits<double>::infinity();
                                for (int n : cands) {
                                    double sum = 0.0;
                                    for (size_t r : s_idx) {
                                        sum += ll_of(n, r);
                                    }
                                    if (sum > best_ll) {
                                        best_ll = sum;
                                        best_n = n;
                                    }
                                }
                                if (best_n < min_interior_n) {
                                    needs_ext_fallback = true;
                                } else {
                                    raw_best_n[strand] = best_n;
                                    strand_checked[strand] = true;
                                    if (best_n != called_n[strand]) {
                                        double gain = 0.0;
                                        for (size_t r : s_idx) {
                                            gain += std::clamp(
                                                ll_of(best_n, r) - ll_of(called_n[strand], r),
                                                -clamp, clamp);
                                        }
                                        const bool is_het_refine =
                                            (called_n[0] != called_n[1])
                                            && (best_n != called_n[1 - strand]);
                                        const double cap_gain = is_het_refine ? 0.5 : 2.5;
                                        const double need_gain =
                                            (s_idx.size() >= 6)
                                                ? std::min(options.min_gain, cap_gain)
                                                : options.min_gain;
                                        if (gain >= need_gain) {
                                            chosen_n[strand] = best_n;
                                            found.strands[strand].candidate = true;
                                            found.strands[strand].consensus =
                                                hp_site.hp.common_prefix
                                                + string((size_t)(best_n - min_interior_n), bc)
                                                + hp_site.hp.common_suffix;
                                        }
                                    }
                                }
                            }
                            // Match plegma PHASED_TWO_LENGTHS_DB (5.0 dB = 1.1513 nats) on long
                            // homopolymers: collapse a weakly supported phased het back to the
                            // best shared homopolymer length so a 1-bp split on noisy long runs
                            // is not pinned (e.g. chr20:5137401, 8877973, 37310216).
                            // Only apply when both strands chose their own argmax (so
                            // dip_ll - best_hom_ll >= 0): if the per-strand need_gain guard kept
                            // the called het over a weak hom argmax (which gave dph < 0), do not
                            // bypass that guard (e.g. chr20:9017145, 35697445, 38541569).
                            static constexpr double kPhasedTwoLengthsNats = 5.0 * kDbToNats;
                            static constexpr int kLongHpHetMarginMinLen = 15;
                            if (!options.consensus.keep_homopolymer_lengths
                                && !needs_ext_fallback && chosen_n[0] != chosen_n[1]
                                && strand_checked[0] && strand_checked[1]
                                && chosen_n[0] == raw_best_n[0]
                                && chosen_n[1] == raw_best_n[1]
                                && std::max(chosen_n[0], chosen_n[1]) >= kLongHpHetMarginMinLen
                                && found.strands[0].reads >= 6
                                && found.strands[1].reads >= 6) {
                                int best_hom_n = chosen_n[0];
                                double best_hom_ll = -std::numeric_limits<double>::infinity();
                                for (int n : cands) {
                                    double sum = 0.0;
                                    for (size_t r = 0; r < obs.size(); ++r) {
                                        if (strand_of[r] == 0 || strand_of[r] == 1) {
                                            sum += ll_of(n, r);
                                        }
                                    }
                                    if (sum > best_hom_ll) {
                                        best_hom_ll = sum;
                                        best_hom_n = n;
                                    }
                                }
                                double dip_ll = 0.0;
                                for (size_t r = 0; r < obs.size(); ++r) {
                                    if (strand_of[r] == 0 || strand_of[r] == 1) {
                                        dip_ll += ll_of(chosen_n[strand_of[r]], r);
                                    }
                                }
                                const double dph = dip_ll - best_hom_ll;
                                if (best_hom_n >= min_interior_n
                                    && dph >= 0.0
                                    && dph < kPhasedTwoLengthsNats) {
                                    for (int strand = 0; strand < 2; ++strand) {
                                        chosen_n[strand] = best_hom_n;
                                        if (best_hom_n != called_n[strand]) {
                                            found.strands[strand].candidate = true;
                                            found.strands[strand].consensus =
                                                hp_site.hp.common_prefix
                                                + string((size_t)(best_hom_n - min_interior_n), bc)
                                                + hp_site.hp.common_suffix;
                                        } else {
                                            found.strands[strand].candidate = false;
                                            found.strands[strand].consensus.reset();
                                        }
                                    }
                                }
                            }
                        } else {
                            const size_t nc = cands.size();
                            const size_t nr = obs.size();
                            vector<vector<double>> ll(nc, vector<double>(nr));
                            size_t best_hom_c = 0;
                            double best_hom_ll = -std::numeric_limits<double>::infinity();
                            for (size_t c = 0; c < nc; ++c) {
                                double sum = 0.0;
                                for (size_t r = 0; r < nr; ++r) {
                                    ll[c][r] = ll_of(cands[c], r);
                                    sum += ll[c][r];
                                }
                                if (sum > best_hom_ll) {
                                    best_hom_ll = sum;
                                    best_hom_c = c;
                                }
                            }
                            size_t best_c0 = best_hom_c;
                            size_t best_c1 = best_hom_c;
                            double best_dip_ll = best_hom_ll;
                            for (size_t c0 = 0; c0 < nc; ++c0) {
                                for (size_t c1 = c0 + 1; c1 < nc; ++c1) {
                                    double sum = 0.0;
                                    for (size_t r = 0; r < nr; ++r) {
                                        sum += log_mix(ll[c0][r], ll[c1][r]);
                                    }
                                    if (sum > best_dip_ll) {
                                        best_dip_ll = sum;
                                        best_c0 = c0;
                                        best_c1 = c1;
                                    }
                                }
                            }
                            if (best_dip_ll - best_hom_ll < 3.5) {
                                best_c0 = best_hom_c;
                                best_c1 = best_hom_c;
                            }
                            int best_n[2] = {cands[best_c0], cands[best_c1]};
                            const int d_straight = std::abs(best_n[0] - called_n[0])
                                                   + std::abs(best_n[1] - called_n[1]);
                            const int d_swap = std::abs(best_n[0] - called_n[1])
                                               + std::abs(best_n[1] - called_n[0]);
                            if (d_swap < d_straight) {
                                std::swap(best_n[0], best_n[1]);
                            }
                            if (best_n[0] < min_interior_n || best_n[1] < min_interior_n) {
                                needs_ext_fallback = true;
                            } else if (best_n[0] != called_n[0] || best_n[1] != called_n[1]) {
                                double total_gain = 0.0;
                                for (size_t r = 0; r < nr; ++r) {
                                    const double new_m =
                                        log_mix(ll_of(best_n[0], r), ll_of(best_n[1], r));
                                    const double old_m =
                                        log_mix(ll_of(called_n[0], r), ll_of(called_n[1], r));
                                    total_gain += std::clamp(new_m - old_m, -clamp, clamp);
                                }
                                const double need_gain =
                                    (nr >= 6) ? std::min(options.min_gain, 2.5) : options.min_gain;
                                if (total_gain >= need_gain) {
                                    for (int strand = 0; strand < 2; ++strand) {
                                        if (best_n[strand] != called_n[strand]) {
                                            chosen_n[strand] = best_n[strand];
                                            found.strands[strand].candidate = true;
                                            found.strands[strand].reads = nr / 2;
                                            found.strands[strand].consensus =
                                                hp_site.hp.common_prefix
                                                + string((size_t)(best_n[strand] - min_interior_n),
                                                         bc)
                                                + hp_site.hp.common_suffix;
                                        }
                                    }
                                }
                            }
                        }

                        if (!needs_ext_fallback) {
                            handled_direct_hp = true;
                            found.fetched = true;
                            read_count = obs.size();
                            if (single_site_hp
                                && (found.strands[0].candidate || found.strands[1].candidate
                                    || obs.size() >= 12)) {
                                // Alleles the site has may already spell the chosen lengths.
                                // `drop_spelled` then leaves the site without a new allele, and
                                // the genotype the linkage model chose from the panel would
                                // stand against the reads, so the site takes these alleles.
                                // Also pin when the HP model confirmed the linkage-informed
                                // lengths (at sufficient depth) so the final pass does not revert
                                // them to a low-GQ raw-GL call.
                                found.homopolymer_genotype = homopolymer_alleles_of_lengths(
                                    hp_site.hp, interiors, chosen_n);
                            }
                            if (((phased_ok && found.strands[0].reads >= 6
                                  && found.strands[1].reads >= 6)
                                 || (!phased_ok && !single_site_hp && obs.size() >= 12))
                                && (found.strands[0].candidate || found.strands[1].candidate)) {
                                tl_phased_hp_strands = std::array<string, 2>{
                                    hp_site.hp.common_prefix
                                        + string((size_t)(chosen_n[0] - min_interior_n), bc)
                                        + hp_site.hp.common_suffix,
                                    hp_site.hp.common_prefix
                                        + string((size_t)(chosen_n[1] - min_interior_n), bc)
                                        + hp_site.hp.common_suffix};
                            }
                        } else {
                            for (RunFinding::Strand& on : found.strands) {
                                on.candidate = false;
                                on.consensus.reset();
                                on.reads = 0;
                            }
                        }
                    }
                }
            }
        }
    }

    return handled_direct_hp;
}

void ReadConsensusStep::run_plegma_diploid_consensus(
        const Parts& parts, const vector<StagedSite*>& snarls, const Run& run,
        const Run& effective_run, handle_t orig_start, handle_t orig_end,
        handle_t win_start, handle_t win_end, const bool (&crosses)[2],
        const string (&win_called)[2],
        vector<AlleleLikelihoodCalculator::SpanningRead>& reads, RunFinding& found,
        size_t bound_start_flank, size_t bound_end_flank,
        const string& bf_seq, const string& ef_seq,
        const optional<string>& win_ref) const {
    const StagedSite& first_site = *snarls[run.members.front()];
    const HomopolymerModel* hp_model = parts.genotyper->calculator().hp_model();
    bool phased_ok = false;
    const vector<int> strand_of = strands_of(parts, snarls, run, reads, crosses, &phased_ok);
    const size_t want_flank = std::max<size_t>(options.consensus.plegma_flank, 64);
    string win_before =
        linear_flank_before(*parts.graph, win_start, want_flank + bound_start_flank);
    if (bound_start_flank > 0 && win_before.size() >= bound_start_flank) {
        win_before.resize(win_before.size() - bound_start_flank);
    }
    string win_after =
        linear_flank_after(*parts.graph, win_end, want_flank + bound_end_flank);
    if (bound_end_flank > 0 && win_after.size() >= bound_end_flank) {
        win_after.erase(0, bound_end_flank);
    }
    const string flank_l = tail_flank(win_before, options.consensus.plegma_flank);
    const string flank_r = head_flank(win_after, options.consensus.plegma_flank);

    vector<string> read_bases;
    vector<bool> read_rev;
    vector<int> read_hap;
    read_bases.reserve(reads.size());
    read_rev.reserve(reads.size());
    read_hap.reserve(reads.size());
    size_t dropped_long = 0;
    for (size_t r = 0; r < reads.size(); ++r) {
        if (reads[r].length > max_bases) {
            found.long_reads.note(0, reads[r].length, max_bases);
            ++dropped_long;
            continue;
        }
        read_bases.push_back(std::move(reads[r].bases));
        read_rev.push_back(reads[r].is_reverse);
        read_hap.push_back(strand_of[r]);
    }
    if (dropped_long > 0 && (dropped_long >= 2 || dropped_long * 10 >= reads.size())) {
        found.over_cap = true;
        return;
    }

    const AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    if (!read_bases.empty()) {
        const float min_freq = options.consensus.keep_homopolymer_lengths ? 0.25f : 0.18f;
        auto has_hp5 = [](const string& a, const string& b, const string& c) -> bool {
            return has_homopolymer_run_parts(a, b, c, 5, true);
        };
        bool unanimous_called = false;
        size_t unan_support[2] = {0, 0};
        if (phased_ok
            && (options.consensus.keep_homopolymer_lengths
                || options.consensus.hp_model == nullptr
                || (!has_hp5(flank_l, win_called[0], flank_r)
                    && !has_hp5(flank_l, win_called[1], flank_r)))) {
            unanimous_called = true;
            for (size_t ri = 0; ri < read_bases.size(); ++ri) {
                const int h = read_hap[ri];
                if ((h != 0 && h != 1) || read_bases[ri] != win_called[h]) {
                    unanimous_called = false;
                    break;
                }
                ++unan_support[h];
            }
            if (unan_support[0] == 0 || unan_support[1] == 0) {
                unanimous_called = false;
            }
        }
        PlegmaDiploidResult res;
        if (unanimous_called) {
            res.strand[0] = win_called[0];
            res.strand[1] = win_called[1];
            res.read_cluster = read_hap;
        } else {
            res = phased_ok
                      ? plegma_phased_consensus_vg(read_bases, read_hap, read_rev, flank_l,
                                                   flank_r, options.consensus.max_reads,
                                                   options.consensus.hp_model.get())
                      : plegma_clustered_consensus_vg(
                            read_bases, read_rev, flank_l, flank_r,
                            options.consensus.max_reads, options.consensus.hp_model.get(), 2,
                            min_freq);
        }
        bool use_phased = phased_ok;
        // HiFi-only collapsed non-HP het fallback: when phased consensus returns
        // empty/single-part, or collapses a non-homopolymer heterozygous locus to a single
        // sequence S despite heterozygous read support (also catching scrambled-phase
        // collapses where S != win_called, guarded against 1-2 bp STR stutter splits), try
        // unphased clustering with the binomial unevenness check.
        // Collapsed non-HP het fallback stays HiFi-only (neutral/slightly noisy on ONT).
        if (use_phased && !options.consensus.keep_homopolymer_lengths) {
            const bool phased_empty = !res.strand[0] && !res.strand[1];
            const bool phased_single = res.strand[0].has_value() != res.strand[1].has_value();
            const bool phased_collapsed_called =
                res.strand[0] && res.strand[1] && *res.strand[0] == *res.strand[1]
                && win_called[0] == win_called[1] && *res.strand[0] == win_called[0]
                && collapsed_non_hp_het_reads(read_bases, win_called[0], flank_l, flank_r,
                                              (double)min_freq, 10);
            const bool phased_collapsed_het =
                phased_collapsed_called
                || (res.strand[0] && res.strand[1] && *res.strand[0] == *res.strand[1]
                    && collapsed_non_hp_het_reads(read_bases, *res.strand[0], flank_l, flank_r,
                                                  (double)min_freq, 10));
            if (phased_empty || phased_single || phased_collapsed_het) {
                PlegmaDiploidResult cl = plegma_clustered_consensus_vg(
                    read_bases, read_rev, flank_l, flank_r, options.consensus.max_reads,
                    options.consensus.hp_model.get(), 2, min_freq);
                if (cl.strand[0] && cl.strand[1]) {
                    size_t c0 = 0;
                    size_t c1 = 0;
                    for (int c : cl.read_cluster) {
                        if (c == 0) {
                            ++c0;
                        } else if (c == 1) {
                            ++c1;
                        }
                    }
                    const bool allow_collapsed_override =
                        !phased_collapsed_het
                        || collapsed_phased_override_allowed(phased_collapsed_called,
                                                             *cl.strand[0], *cl.strand[1]);
                    if (uneven_cluster_split(c0, c1)) {
                        cl = plegma_clustered_consensus_vg(
                            read_bases, read_rev, flank_l, flank_r,
                            options.consensus.max_reads, options.consensus.hp_model.get(), 1,
                            min_freq);
                    } else if (*cl.strand[0] != *cl.strand[1] && allow_collapsed_override
                               && !suppress_unphased_het_cluster(c0, read_bases.size())
                               && !suppress_unphased_het_cluster(c1, read_bases.size())) {
                        res = std::move(cl);
                        use_phased = false;
                    }
                }
                if (use_phased && phased_empty && cl.strand[0]) {
                    res = std::move(cl);
                    use_phased = false;
                }
            }
        }
        // When unphased clustering returns 2 clusters with P(Bin(a+b, 0.5) >= max(a, b))
        // < 0.01, re-run with max_clusters=1
        // so spurious minor error clusters cannot produce false hets.
        if (!phased_ok && res.strand[0] && res.strand[1]) {
            size_t c0 = 0;
            size_t c1 = 0;
            for (int c : res.read_cluster) {
                if (c == 0) {
                    ++c0;
                } else if (c == 1) {
                    ++c1;
                }
            }
            if (uneven_cluster_split(c0, c1)) {
                res = plegma_clustered_consensus_vg(
                    read_bases, read_rev, flank_l, flank_r, options.consensus.max_reads,
                    options.consensus.hp_model.get(), 1, min_freq);
            }
        }
        // Match returned consensus part(s) to strands 0 and 1.
        optional<string> cand[2];
        int part_for_strand[2] = {-1, -1};
        if (use_phased) {
            cand[0] = res.strand[0];
            cand[1] = res.strand[1];
            part_for_strand[0] = 0;
            part_for_strand[1] = 1;
        } else if (res.strand[0] && res.strand[1]) {
            auto len_diff = [](const string& a, const string& b) {
                return a.size() > b.size() ? a.size() - b.size() : b.size() - a.size();
            };
            const size_t d_straight = len_diff(*res.strand[0], win_called[0])
                                      + len_diff(*res.strand[1], win_called[1]);
            const size_t d_swap = len_diff(*res.strand[0], win_called[1])
                                  + len_diff(*res.strand[1], win_called[0]);
            const bool swap = d_swap < d_straight;
            part_for_strand[0] = swap ? 1 : 0;
            part_for_strand[1] = swap ? 0 : 1;
            cand[0] = res.strand[part_for_strand[0]];
            cand[1] = res.strand[part_for_strand[1]];
        } else if (res.strand[0]) {
            cand[0] = res.strand[0];
            cand[1] = res.strand[0];
            part_for_strand[0] = 0;
            part_for_strand[1] = 0;
        }

        for (int strand = 0; strand < 2; ++strand) {
            vector<string> s_bases;
            vector<bool> s_rev;
            for (size_t i = 0; i < read_bases.size(); ++i) {
                const bool take = use_phased ? (read_hap[i] == strand)
                                            : (!res.strand[1]
                                               || res.read_cluster[i] == part_for_strand[strand]);
                if (take) {
                    s_bases.push_back(read_bases[i]);
                    s_rev.push_back(read_rev[i]);
                }
            }
            found.strands[strand].reads = s_bases.size();
            // Min-AF floor: suppress an unphased het consensus allele supported by < 15% of
            // total spanning reads when depth >= 12.
            if (!use_phased && res.strand[1]
                && suppress_unphased_het_cluster(s_bases.size(), read_bases.size())) {
                continue;
            }
            if (cand[strand] && options.consensus.keep_homopolymer_lengths
                && options.consensus.homopolymer_min_run > 0) {
                cand[strand] = apply_keep_hp(*cand[strand], win_called[strand],
                                             options.consensus, win_before, win_after);
            }
            if (!cand[strand] || *cand[strand] == win_called[strand]
                || clamp * (double)s_bases.size() < options.min_gain) {
                continue;
            }
            found.strands[strand].candidate = true;
            bool is_hp = false;
            const double gain = score_candidate_gain(calculator, s_bases, s_rev,
                                                     win_called[strand], *cand[strand],
                                                     win_before, win_after, &is_hp);
            const bool is_phased_hp_ref_flip =
                use_phased && hp_model != nullptr && is_hp && win_called[0] != win_called[1]
                && *cand[strand] != win_called[1 - strand]
                && win_ref && win_called[strand] == *win_ref;
            const double hp_need = (use_phased && hp_model != nullptr)
                                       ? (is_phased_hp_ref_flip ? 2.0 : 0.2)
                                       : 2.0;
            const bool compound_hp =
                !options.consensus.keep_homopolymer_lengths && !is_hp
                && use_phased && hp_model != nullptr && s_bases.size() >= 6
                && (has_homopolymer_run(win_called[strand], 6)
                    || has_homopolymer_run(*cand[strand], 6));
            const double need_gain = (!options.consensus.keep_homopolymer_lengths && is_hp
                                      && s_bases.size() >= 6)
                                         ? std::min(options.min_gain, hp_need)
                                         : (compound_hp ? std::min(options.min_gain, 1.0)
                                                        : options.min_gain);
            if (gain < need_gain) {
                continue;
            }
            found.strands[strand].consensus = std::move(*cand[strand]);
        }
        const bool has_bound_flanks = (bound_start_flank > 0 || bound_end_flank > 0);
        auto strip_bound = [&](const string& seq) -> optional<string> {
            if (!has_bound_flanks) {
                return seq;
            }
            if (seq.size() < bf_seq.size() + ef_seq.size()
                || !seq.starts_with(bf_seq) || !seq.ends_with(ef_seq)) {
                return std::nullopt;
            }
            return seq.substr(bf_seq.size(), seq.size() - bf_seq.size() - ef_seq.size());
        };
        string inner_called[2] = {win_called[0], win_called[1]};
        if (has_bound_flanks) {
            for (int strand = 0; strand < 2; ++strand) {
                if (const optional<string> stripped = strip_bound(win_called[strand])) {
                    inner_called[strand] = *stripped;
                }
                if (found.strands[strand].consensus) {
                    if (optional<string> stripped = strip_bound(*found.strands[strand].consensus)) {
                        found.strands[strand].consensus = std::move(*stripped);
                        if (*found.strands[strand].consensus == inner_called[strand]) {
                            found.strands[strand].consensus.reset();
                        }
                    } else {
                        found.strands[strand].consensus.reset();
                    }
                }
            }
        }
        if (!options.consensus.keep_homopolymer_lengths && hp_model != nullptr
            && use_phased && found.treats()
            && found.strands[0].reads >= 6 && found.strands[1].reads >= 6) {
            tl_phased_hp_strands = std::array<string, 2>{
                found.strands[0].consensus ? *found.strands[0].consensus : inner_called[0],
                found.strands[1].consensus ? *found.strands[1].consensus : inner_called[1]};
        }
        if (!options.consensus.keep_homopolymer_lengths && hp_model != nullptr
            && effective_run.members.size() == 1 && !effective_run.extended()
            && found.treats() && first_site.alleles.walks.size() >= 2) {
            const std::array<string, 2> chosen = {
                found.strands[0].consensus ? *found.strands[0].consensus : inner_called[0],
                found.strands[1].consensus ? *found.strands[1].consensus : inner_called[1]
            };
            const std::array<int, 2> allele_idx =
                match_panel_genotype(*parts.graph, first_site, orig_start, orig_end, chosen);
            const bool changes_length =
                (chosen[0].size() != inner_called[0].size())
                || (chosen[1].size() != inner_called[1].size());
            if (allele_idx[0] >= 0 && allele_idx[1] >= 0 && changes_length) {
                vector<int> gt = {allele_idx[0], allele_idx[1]};
                if (!use_phased && gt[0] > gt[1]) {
                    std::swap(gt[0], gt[1]);
                }
                found.homopolymer_genotype = std::move(gt);
            }
        }
        if (!options.consensus.keep_homopolymer_lengths && hp_model != nullptr
            && use_phased && !found.treats() && !found.homopolymer_genotype
            && effective_run.members.size() == 1 && effective_run.extended()
            && first_site.ploidy == 2 && first_site.alleles.walks.size() >= 2
            && cand[0] && cand[1] && *cand[0] == win_called[0] && *cand[1] == win_called[1]
            && win_called[0].size() != win_called[1].size()
            && found.strands[0].reads >= 10 && found.strands[1].reads >= 10) {
            if (const PhaseCall* phase =
                    parts.phase_table->rendered(first_site.record_key);
                phase != nullptr && phase->ploidy == 2
                && phase->trav_first != phase->trav_second
                && phase->trav_first >= 0 && phase->trav_second >= 0) {
                found.homopolymer_genotype = vector<int>{phase->trav_first, phase->trav_second};
            }
        }
    }
}

ReadConsensusStep::RunFinding ReadConsensusStep::examine_run(const Parts& parts,
                                                             const AlleleSplicer& splicer,
                                                             const vector<StagedSite*>& snarls,
                                                             const Run& run,
                                                             Run* effective_run_out,
                                                             bool widen) const {
    RunFinding found;
    Run effective_run = run;
    // What each strand is called as across the run: its called sequence at each member, with
    // the junctions between them.
    string called[2];
    bool crosses[2] = {true, true};
    spell_called(parts, splicer, snarls, run, called, crosses);
    if (!crosses[0] && !crosses[1]) {
        return found;
    }
    for (int strand = 0; strand < 2; ++strand) {
        if (crosses[strand] && called[strand].size() > max_bases) {
            found.over_cap = true;
            return found;
        }
    }
    const StagedSite& first_site = *snarls[run.members.front()];
    const StagedSite& last_site = *snarls[run.members.back()];
    const handle_t orig_start = parts.sites->get_site_start(first_site.net);
    const handle_t orig_end = parts.sites->get_site_end(last_site.net);

    string win_called[2] = {called[0], called[1]};
    size_t read_count = 0;
    const bool handled_direct_hp = try_direct_hp_consensus(
        parts, splicer, snarls, run, called, crosses, orig_start, orig_end, read_count, found);

    if (!handled_direct_hp) {
    const bool use_plegma_diploid =
        options.consensus.method == ConsensusMethod::plegma && have_plegma()
        && crosses[0] && crosses[1];
    const bool is_hifi_ext = options.consensus.use_repeat_consensus_ext();
    const bool same_nested_parent =
        first_site.placement.level == last_site.placement.level
        && first_site.placement.parent_record_key == last_site.placement.parent_record_key;
    const bool is_nested_ext = is_hifi_ext && first_site.placement.level > 0 && same_nested_parent
                               && !parts.sites->is_edit(first_site.net)
                               && !parts.sites->is_merged_site(first_site.net)
                               && !parts.sites->is_edit(last_site.net)
                               && !parts.sites->is_merged_site(last_site.net);
    const bool allow_ext = widen && use_plegma_diploid && is_hifi_ext
                           && ((first_site.placement.level == 0 && last_site.placement.level == 0)
                               || is_nested_ext);
    auto on_ref_path = [&](handle_t h) -> bool {
        if (first_site.reference.no_reference) {
            return true;
        }
        if (!parts.graph->has_path(first_site.reference.path_name)) {
            return false;
        }
        const path_handle_t ref = parts.graph->get_path_handle(first_site.reference.path_name);
        bool found_step = false;
        parts.graph->for_each_step_on_handle(h, [&](const step_handle_t& step) {
            if (parts.graph->get_path_handle_of_step(step) == ref) {
                found_step = true;
            }
        });
        return found_step;
    };

    LinearRepeatExt ext;
    bool use_ext = false;
    size_t bound_start_flank = 0;
    size_t bound_end_flank = 0;
    const bool want_bound_flanks = !options.consensus.keep_homopolymer_lengths;
    size_t* sf_ptr = want_bound_flanks ? &bound_start_flank : nullptr;
    size_t* ef_ptr = want_bound_flanks ? &bound_end_flank : nullptr;
    vector<AlleleLikelihoodCalculator::SpanningRead> reads;
    if (allow_ext) {
        const unordered_set<nid_t>* bounds = snarl_bounds.empty() ? nullptr : &snarl_bounds;
        ext = extend_linear_repeat_bounds(*parts.graph, orig_start, orig_end,
                                          options.consensus.plegma_flank, bounds,
                                          first_site.score->spans.start_gap,
                                          last_site.score->spans.end_gap,
                                          false, true);
        bool intra_parent_ok = true;
        if (is_nested_ext && ext.extended()) {
            const net_handle_t first_parent =
                parts.sites->canonical(parts.sites->get_parent(parts.sites->canonical(first_site.net)));
            const net_handle_t last_parent =
                parts.sites->canonical(parts.sites->get_parent(parts.sites->canonical(last_site.net)));
            if (first_parent != last_parent || parts.sites->is_root(first_parent)) {
                intra_parent_ok = false;
            } else {
                // Collect enclosing parent snarl bound IDs so the extension never touches or
                // crosses them, and require every walked extension node to stay inside the same
                // parent chain (same holder in the snarl decomposition).
                nid_t parent_start_nid = std::numeric_limits<nid_t>::max();
                nid_t parent_end_nid = std::numeric_limits<nid_t>::max();
                const net_handle_t parent_snarl =
                    parts.sites->is_snarl(first_parent)
                        ? first_parent
                        : parts.sites->canonical(parts.sites->get_parent(first_parent));
                if (!parts.sites->is_root(parent_snarl) && parts.sites->is_snarl(parent_snarl)) {
                    parent_start_nid =
                        parts.graph->get_id(parts.sites->get_site_start(parent_snarl));
                    parent_end_nid =
                        parts.graph->get_id(parts.sites->get_site_end(parent_snarl));
                }
                auto node_in_same_parent = [&](handle_t h) -> bool {
                    const nid_t id = parts.graph->get_id(h);
                    if (id == parent_start_nid || id == parent_end_nid) {
                        return false;
                    }
                    const net_handle_t nh =
                        parts.sites->canonical(parts.sites->get_net(parts.graph->forward(h),
                                                                    parts.graph));
                    if (parts.sites->is_root(nh)) {
                        return false;
                    }
                    const net_handle_t holder =
                        parts.sites->canonical(parts.sites->get_parent(nh));
                    return holder == first_parent;
                };
                // Check every walked left node except orig_start (back) and every walked right
                // node except orig_end (front).
                for (size_t i = 0; intra_parent_ok && i + 1 < ext.left_nodes.size(); ++i) {
                    const nid_t id = parts.graph->get_id(ext.left_nodes[i]);
                    if (!node_in_same_parent(ext.left_nodes[i])
                        || (i >= 1 && snarl_bounds.contains(id))) {
                        intra_parent_ok = false;
                    }
                }
                for (size_t i = 1; intra_parent_ok && i < ext.right_nodes.size(); ++i) {
                    const nid_t id = parts.graph->get_id(ext.right_nodes[i]);
                    if (!node_in_same_parent(ext.right_nodes[i])
                        || (i + 1 < ext.right_nodes.size() && snarl_bounds.contains(id))) {
                        intra_parent_ok = false;
                    }
                }
            }
        }
        if (intra_parent_ok && ext.extended() && ext.ext_start != ext.ext_end
            && ext.ext_start != orig_end && ext.ext_end != orig_start
            && on_ref_path(ext.ext_start) && on_ref_path(ext.ext_end)
            && ext.left_seq.size() + called[0].size() + ext.right_seq.size() <= max_bases
            && ext.left_seq.size() + called[1].size() + ext.right_seq.size() <= max_bases) {
            Run candidate_run = run;
            candidate_run.left_nodes = ext.left_nodes;
            candidate_run.right_nodes = ext.right_nodes;
            vector<size_t> tmp_edits;
            const bool blocked_by_edits = edits_between(*parts.graph, *parts.phase_table,
                                                        edit_sites_on, candidate_run, tmp_edits);
            if (placed_alike(snarls, candidate_run)
                && (!blocked_by_edits || candidate_run.extended())) {
                reads = fetch_spanning_with_ext(parts, snarls, run, ext, sf_ptr, ef_ptr);
                if (reads.size() >= options.reads_needed(clamp)) {
                    use_ext = true;
                    effective_run = std::move(candidate_run);
                }
            }
        }
    }
    if (!use_ext) {
        bound_start_flank = 0;
        bound_end_flank = 0;
        reads = fetch_spanning(parts, snarls, run, sf_ptr, ef_ptr);
    }
    found.fetched = true;
    if (options.min_mapq > 0) {
        std::erase_if(reads, [&](const AlleleLikelihoodCalculator::SpanningRead& r) {
            return r.mapping_quality < options.min_mapq;
        });
    }

    read_count = reads.size();
    win_called[0] = use_ext ? (ext.left_seq + called[0] + ext.right_seq) : called[0];
    win_called[1] = use_ext ? (ext.left_seq + called[1] + ext.right_seq) : called[1];

    // Do not replace a large snarl/run with a consensus built from a severely depleted
    // spanning subset (e.g. 4 spanning reads in a 43x region across a 13 kb parent snarl):
    // the few spanning reads are length-biased toward the shortest allele and replacing a
    // parent snarl suppresses its nested child calls.
    const size_t max_called_len = std::max(crosses[0] ? win_called[0].size() : size_t(0),
                                           crosses[1] ? win_called[1].size() : size_t(0));
    if (max_called_len >= 1000) {
        size_t max_site_dp = 0;
        for (const size_t m : effective_run.members) {
            if (snarls[m]->score != nullptr) {
                max_site_dp = std::max(max_site_dp, snarls[m]->score->n_reads);
            }
        }
        if (max_site_dp >= 15 && read_count * 4 < max_site_dp) {
            found.over_cap = true;
            return found;
        }
    }

    if (use_plegma_diploid) {
        const handle_t win_start = use_ext ? ext.ext_start : orig_start;
        const handle_t win_end = use_ext ? ext.ext_end : orig_end;
        string bf_seq;
        string ef_seq;
        string plegma_called[2] = {win_called[0], win_called[1]};
        if (bound_start_flank > 0 || bound_end_flank > 0) {
            const string ws = parts.graph->get_sequence(win_start);
            const string we = parts.graph->get_sequence(win_end);
            if (bound_start_flank <= ws.size() && bound_end_flank <= we.size()) {
                bf_seq = ws.substr(ws.size() - bound_start_flank, bound_start_flank);
                ef_seq = we.substr(0, bound_end_flank);
                for (char& ch : bf_seq) {
                    ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                }
                for (char& ch : ef_seq) {
                    ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                }
                plegma_called[0] = bf_seq + win_called[0] + ef_seq;
                plegma_called[1] = bf_seq + win_called[1] + ef_seq;
            } else {
                bound_start_flank = 0;
                bound_end_flank = 0;
            }
        }
        optional<string> win_ref;
        if (!options.consensus.keep_homopolymer_lengths
            && parts.genotyper->calculator().hp_model() != nullptr) {
            const optional<Traversal> ref_walk =
                join_walks(snarls, run, [](const StagedSite& member) {
                    return optional<int>(std::max(member.alleles.ref_allele, 0));
                });
            if (ref_walk && ref_walk->size() >= 2 && ref_walk->front() == orig_start
                && ref_walk->back() == orig_end) {
                string ref_bases;
                for (const handle_t& node : *ref_walk) {
                    ref_bases += parts.graph->get_sequence(node);
                }
                if (optional<string> orig_ref = bases_between(
                        ref_bases, parts.graph->get_length(orig_start),
                        parts.graph->get_length(orig_end))) {
                    string wr = use_ext ? (ext.left_seq + *orig_ref + ext.right_seq)
                                        : std::move(*orig_ref);
                    if (bound_start_flank > 0 || bound_end_flank > 0) {
                        wr = bf_seq + wr + ef_seq;
                    }
                    for (char& ch : wr) {
                        ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                    }
                    win_ref = std::move(wr);
                }
            }
        }
        run_plegma_diploid_consensus(parts, snarls, run, effective_run, orig_start, orig_end,
                                     win_start, win_end, crosses, plegma_called, reads, found,
                                     bound_start_flank, bound_end_flank, bf_seq, ef_seq,
                                     win_ref);
    } else {
        const vector<int> strand_of = strands_of(parts, snarls, run, reads, crosses);
        const string fb = linear_flank_before(*parts.graph, orig_start, 64);
        const string fa = linear_flank_after(*parts.graph, orig_end, 64);
        for (int strand = 0; strand < 2; ++strand) {
            if (crosses[strand]) {
                test_strand(parts, reads, strand_of, strand, called[strand], fb, fa, found);
            }
        }
    }
    }  // if (!handled_direct_hp)
    auto leave_alone = [&]() {
        for (RunFinding::Strand& on : found.strands) {
            on.consensus.reset();
        }
    };
    if (found.over_cap) {
        leave_alone();
        return found;
    }
    if (!found.treats()) {
        return found;
    }

    if (effective_run.members.size() == 1 && !effective_run.extended()) {
        // A snarl on its own gains no consensus that one of its alleles spells.
        const optional<string> saved_consensus[2] = {
            found.strands[0].consensus, found.strands[1].consensus};
        drop_spelled(parts, *snarls[effective_run.members.front()], found);
        if (!options.consensus.keep_homopolymer_lengths && tl_phased_hp_strands && found.treats()) {
            // When one strand introduces a new allele so `build_site` rebuilds the site from
            // {ref, called, proposals}, retain the other strand's already-spelled consensus so
            // `treat_run` can match both phased HP alleles on the rebuilt site and pin them.
            for (int strand = 0; strand < 2; ++strand) {
                if (!found.strands[strand].consensus && saved_consensus[strand]) {
                    found.strands[strand].consensus = saved_consensus[strand];
                }
            }
        }
    }
    if (!found.treats()) {
        leave_alone();
        return found;
    }
    if (!can_merge(parts, snarls, effective_run, found)) {
        leave_alone();
        return found;
    }
    for (RunFinding::Strand& on : found.strands) {
        if (on.consensus && on.consensus->size() > max_bases) {
            on.consensus.reset();
            found.over_cap = true;
        }
    }
    const RunFinding::Strand* strands = found.strands;
    const size_t added = (strands[0].consensus ? 1 : 0)
                         + (strands[1].consensus && strands[1].consensus != strands[0].consensus
                                ? 1 : 0);
    if (added > 0
        && read_count * scored_alleles(parts, snarls, effective_run, win_called, crosses, found)
               > max_alignments) {
        found.over_cap = true;
        leave_alone();
        return found;
    }
    if (effective_run_out != nullptr && found.treats()) {
        *effective_run_out = std::move(effective_run);
    }
    return found;
}

size_t ReadConsensusStep::scored_alleles(const Parts& parts, const vector<StagedSite*>& snarls,
                                         const Run& run, const string called[2],
                                         const bool crosses[2], const RunFinding& found) {
    // The site `ProposalStep::build_site` makes of the run has the reference, what each strand
    // is called as, and each consensus, each spelled once, and the scorer aligns each spanning
    // read to every one of them.
    const HandleGraph& graph = *parts.graph;
    vector<string> spelled;
    auto add = [&](const string& bases) {
        if (std::ranges::find(spelled, bases) == spelled.end()) {
            spelled.push_back(bases);
        }
    };
    const optional<Traversal> base = join_walks(snarls, run, [](const StagedSite& member) {
        return optional<int>(std::max(member.alleles.ref_allele, 0));
    });
    if (base && !base->empty()) {
        if (const optional<string> interior = walk_interior(graph, *base)) {
            add(*interior);
        }
    }
    for (int strand = 0; strand < 2; ++strand) {
        if (crosses[strand]) {
            add(called[strand]);
        }
    }
    for (const RunFinding::Strand& on : found.strands) {
        if (on.consensus) {
            add(*on.consensus);
        }
    }
    return spelled.size();
}

bool ReadConsensusStep::can_merge(const Parts& parts, const vector<StagedSite*>& snarls,
                                  const Run& run, RunFinding& found) const {
    // The one site is placed on the reference as its first member is, and has a reference
    // allele where every member has one. An edit site inside a node between two members is no
    // member, and what is called at it is not in the strands' called sequences. The run is left
    // as it is where one has a change called.
    const bool blocked = edits_between(*parts.graph, *parts.phase_table, edit_sites_on, run,
                                       found.edits_between);
    const bool hifi_allow_edits = options.consensus.use_repeat_consensus_ext()
                                  && options.consensus.method == ConsensusMethod::plegma;
    return placed_alike(snarls, run) && (!blocked || run.extended() || hifi_allow_edits);
}

void ReadConsensusStep::index_edit_sites(const Parts& parts) {
    edit_sites_on.clear();
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (!site.dropped && parts.sites->is_edit(site.net) && !site.alleles.walks.empty()) {
            for (const handle_t& node : site.alleles.walks.front()) {
                edit_sites_on[parts.graph->get_id(node)].push_back(&site);
            }
        }
    });
}

void ReadConsensusStep::index_snarl_bounds(const Parts& parts) {
    snarl_bounds.clear();
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (!site.dropped && !parts.sites->is_edit(site.net)) {
            snarl_bounds.insert(parts.graph->get_id(parts.sites->get_site_start(site.net)));
            snarl_bounds.insert(parts.graph->get_id(parts.sites->get_site_end(site.net)));
        }
    });
}

vector<ReadConsensusStep::Work> ReadConsensusStep::order_work(
        const Parts& parts, const vector<StagedSite*>& snarls, const vector<Alone>& alone,
        const vector<Run>& tested, const vector<size_t>& run_of) const {
    const size_t none = std::numeric_limits<size_t>::max();
    vector<Work> work;
    for (size_t r = 0; r < tested.size(); ++r) {
        nid_t at = std::numeric_limits<nid_t>::max();
        for (const size_t i : tested[r].members) {
            at = std::min(at, parts.graph->get_id(parts.sites->get_site_start(snarls[i]->net)));
        }
        work.push_back(Work{at, false, r});
    }
    for (size_t i = 0; i < snarls.size(); ++i) {
        if (alone[i].can_disagree && run_of[i] == none) {
            work.push_back(
                Work{parts.graph->get_id(parts.sites->get_site_start(snarls[i]->net)), true, i});
        }
    }
    std::ranges::sort(work, {}, [](const Work& w) { return std::tie(w.at, w.alone, w.index); });
    return work;
}

std::pair<size_t, size_t> ReadConsensusStep::detect_leading_repeat_span(const string& s,
                                                                      bool* used_offset) {
    return detect_leading_repeat(s, used_offset);
}

bool ReadConsensusStep::suppress_unphased_het_cluster(size_t cluster_reads, size_t total_reads) {
    return total_reads >= 12 && cluster_reads * 20 < total_reads * 3;
}

vector<nid_t> ReadConsensusStep::widened_outer_bounds(const HandleGraph& graph, const Run& run) {
    vector<nid_t> outer;
    if (run.left_nodes.size() >= 2) {
        outer.push_back(graph.get_id(run.left_nodes.front()));
    }
    if (run.right_nodes.size() >= 2) {
        outer.push_back(graph.get_id(run.right_nodes.back()));
    }
    return outer;
}

vector<SiteProposals> ReadConsensusStep::treat_all(const Parts& parts,
                                                   const AlleleSplicer& splicer,
                                                   const vector<StagedSite*>& snarls,
                                                   const vector<Alone>& alone,
                                                   const vector<Run>& tested,
                                                   const vector<Work>& work,
                                                   const BuildSite& build) {
    vector<RunFinding> found_run(tested.size());
    vector<optional<SiteProposals>> proposed_run(tested.size());
    vector<RunFinding> found_alone(snarls.size());
    vector<optional<SiteProposals>> proposed_alone(snarls.size());
    // Test the site `i` on its own.
    auto treat_alone = [&](size_t i) {
        found_alone[i] = treat_run(parts, splicer, snarls, Run{{i}, {}}, proposed_alone[i], build);
    };
    // Do the work numbered `w`.
    auto treat = [&](size_t w) {
        const size_t index = work[w].index;
        if (work[w].alone) {
            treat_alone(index);
            return;
        }
        found_run[index] = treat_run(parts, splicer, snarls, tested[index], proposed_run[index],
                                     build);
        if (!found_run[index].treats()) {
            for (const size_t i : tested[index].members) {
                if (alone[i].can_disagree) {
                    treat_alone(i);
                }
            }
        }
    };
    // The work is in the order of its node IDs, so the work whose reads one fetch brings follows
    // one another. A source that fetches reads a window at a time fetches a window on one thread
    // while every thread that asks for it waits. Handed out one at a time in order, the work would
    // leave every thread waiting for the same window, one window after another. So it is handed out
    // a window at a time: one thread takes the first work of a window, which fetches the window,
    // and the rest of the window's work then goes to any thread. As many windows are fetched at
    // once as there are threads. What is found is filed by its index, so the order of the work does
    // not reach the output.
    vector<size_t> starts;
    for (size_t w = 0; w < work.size(); ++w) {
        if (w == 0 || (parts.read_source != nullptr
                       && !parts.read_source->fetched_together(work[starts.back()].at, work[w].at))) {
            starts.push_back(w);
        }
    }
    starts.push_back(work.size());
    if (starts.size() <= 2) {
        // One fetch brings the reads of all the work, or the reads are in memory.
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t w = 0; w < work.size(); ++w) {
            treat(w);
        }
    } else {
        // Sort each window batch by descending estimated cost so heavy multi-site runs and long
        // spans start first (the leader also fetches the window) and do not become tail
        // stragglers inside their taskgroup. `found_run`/`found_alone` are indexed by
        // `work[w].index`, so the output order is unchanged.
        auto work_cost = [&](const Work& item) -> size_t {
            if (item.alone) {
                return alone[item.index].longest;
            }
            const Run& r = tested[item.index];
            size_t span = 0;
            for (const size_t m : r.members) {
                span += alone[m].longest;
            }
            // Bias multi-site runs ahead of single sites of equal span.
            return (1ULL << 32) + r.members.size() * 1024 + span;
        };
        vector<size_t> order(work.size());
        for (size_t w = 0; w < work.size(); ++w) {
            order[w] = w;
        }
        for (size_t b = 0; b + 1 < starts.size(); ++b) {
            const size_t beg = starts[b];
            const size_t end = starts[b + 1];
            // Keep a lightweight single-site item in `order[beg]` so window prefetch completes
            // immediately before `#pragma omp taskgroup` launches heavy multi-site runs in parallel.
            if (beg + 1 < end && !work[order[beg]].alone) {
                for (size_t k = beg + 1; k < end; ++k) {
                    if (work[order[k]].alone) {
                        std::swap(order[beg], order[k]);
                        break;
                    }
                }
            }
            if (beg + 2 < end) {
                std::sort(order.begin() + static_cast<ptrdiff_t>(beg + 1),
                          order.begin() + static_cast<ptrdiff_t>(end),
                          [&](size_t a, size_t c) {
                              const size_t ca = work_cost(work[a]);
                              const size_t cc = work_cost(work[c]);
                              if (ca != cc) {
                                  return ca > cc;
                              }
                              return a < c;
                          });
            }
        }
#pragma omp parallel
#pragma omp single
        for (size_t b = 0; b + 1 < starts.size(); ++b) {
#pragma omp task firstprivate(b) default(shared)
            {
                const size_t beg = starts[b];
                const size_t end = starts[b + 1];
                treat(order[beg]);
#pragma omp taskgroup
                for (size_t pos = beg + 1; pos < end; ) {
                    const size_t w = order[pos];
                    if (!work[w].alone) {
                        ++pos;
#pragma omp task firstprivate(w) default(shared)
                        treat(w);
                    } else {
                        // Batch up to 4 single-site items per task to reduce libgomp task overhead.
                        size_t chunk_end = pos + 1;
                        while (chunk_end < end && chunk_end - pos < 4
                               && work[order[chunk_end]].alone) {
                            ++chunk_end;
                        }
#pragma omp task firstprivate(pos, chunk_end) default(shared)
                        for (size_t k = pos; k < chunk_end; ++k) {
                            treat(order[k]);
                        }
                        pos = chunk_end;
                    }
                }
            }
        }
    }
    // The runs that are treated: the runs of several sites with a consensus, and then each
    // site in none of those that has a consensus of its own, as a run of one.
    vector<SiteProposals> proposed;
    for (size_t r = 0; r < tested.size(); ++r) {
        counted.long_reads += found_run[r].long_reads;
        counted.runs_over_cap += found_run[r].over_cap ? 1 : 0;
        counted.deep_tail_edits += (found_run[r].strands[0].deep_tail_edit ? 1 : 0)
                                   + (found_run[r].strands[1].deep_tail_edit ? 1 : 0);
        if (found_run[r].treats()) {
            proposed.push_back(std::move(*proposed_run[r]));
        }
    }
    for (size_t i = 0; i < snarls.size(); ++i) {
        const RunFinding& found = found_alone[i];
        if (found.homopolymer_genotype && !found.treats()) {
            // The reads chose run lengths that alleles of the site spell.
            ProposalStep::pin_genotype(*snarls[i], *found.homopolymer_genotype);
            ++counted.homopolymer_genotypes;
        }
        counted.tested += found.fetched ? 1 : 0;
        counted.over_cap += found.over_cap ? 1 : 0;
        counted.long_reads += found.long_reads;
        counted.candidate_strands += (found.strands[0].candidate ? 1 : 0)
                                     + (found.strands[1].candidate ? 1 : 0);
        counted.deep_tail_edits += (found.strands[0].deep_tail_edit ? 1 : 0)
                                   + (found.strands[1].deep_tail_edit ? 1 : 0);
        if (found.treats()) {
            proposed.push_back(std::move(*proposed_alone[i]));
        }
    }
    // Guarantee widened extension interiors are pairwise disjoint and never swallow another
    // staged snarl boundary.
    unordered_set<nid_t> claimed_ext_interior;
    // The outer bounds of the widened sites kept so far. A widened site that has one of them
    // inside it, or has an outer bound inside one of those sites, overlaps that site: the two
    // would each write part of one event, at records that cross.
    unordered_set<nid_t> claimed_ext_outer;
    vector<SiteProposals> kept;
    kept.reserve(proposed.size());
    vector<nid_t> own_bounds;
    vector<nid_t> interior;
    vector<nid_t> outer;
    for (SiteProposals& p : proposed) {
        if (!p.run.extended()) {
            kept.push_back(std::move(p));
            continue;
        }
        own_bounds.clear();
        for (const size_t idx : p.run.members) {
            own_bounds.push_back(parts.graph->get_id(parts.sites->get_site_start(snarls[idx]->net)));
            own_bounds.push_back(parts.graph->get_id(parts.sites->get_site_end(snarls[idx]->net)));
        }
        interior.clear();
        for (size_t i = 1; i < p.run.left_nodes.size(); ++i) {
            interior.push_back(parts.graph->get_id(p.run.left_nodes[i]));
        }
        for (size_t i = 0; i + 1 < p.run.right_nodes.size(); ++i) {
            interior.push_back(parts.graph->get_id(p.run.right_nodes[i]));
        }
        outer.clear();
        if (p.run.left_nodes.size() >= 2) {
            outer.push_back(parts.graph->get_id(p.run.left_nodes.front()));
        }
        if (p.run.right_nodes.size() >= 2) {
            outer.push_back(parts.graph->get_id(p.run.right_nodes.back()));
        }
        bool conflict = false;
        for (const nid_t nid : interior) {
            if (claimed_ext_interior.contains(nid) || claimed_ext_outer.contains(nid)
                || (std::find(own_bounds.begin(), own_bounds.end(), nid) == own_bounds.end()
                    && snarl_bounds.contains(nid))) {
                conflict = true;
                break;
            }
        }
        for (const nid_t nid : outer) {
            conflict = conflict || claimed_ext_interior.contains(nid);
        }
        if (conflict) {
            if (p.site) {
                const_cast<EditSnarlDecompositionOverlay*>(parts.sites)->remove_merged_site(p.site->net);
            }
            // The run is treated again between its own bounds, which lie outside every other
            // site, so that it keeps the consensus its reads have there.
            Run narrow = p.run;
            narrow.left_nodes.clear();
            narrow.right_nodes.clear();
            optional<SiteProposals> again;
            if (treat_run(parts, splicer, snarls, narrow, again, build, false).treats() && again
                && !again->run.extended()) {
                kept.push_back(std::move(*again));
            }
            continue;
        }
        claimed_ext_interior.insert(interior.begin(), interior.end());
        claimed_ext_outer.insert(outer.begin(), outer.end());
        kept.push_back(std::move(p));
    }
    return kept;
}

void ReadConsensusStep::set_limits(const Parts& parts) {
    const AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    const AlleleLikelihoodCalculator::SequenceAlleleLimits limits =
        calculator.sequence_allele_limits();
    max_bases = limits.max_bases;
    max_alignments = limits.max_alignments;
    clamp = calculator.read_clamp();
}

bool ReadConsensusStep::spanned(const Parts& parts, const AlleleSplicer& splicer,
                                const StagedSite& site) {
    set_limits(parts);
    const Alone alone = measure(parts, splicer, site);
    return alone.measured && alone.longest <= max_bases;
}

ReadConsensusStep::Selection ReadConsensusStep::select(const Parts& parts,
                                                      const AlleleSplicer& splicer,
                                                      const vector<StagedSite*>& snarls) {
    set_limits(parts);
    index_snarl_bounds(parts);
    Selection selected;
    // What each site's span summary says of it on its own.
    selected.alone.resize(snarls.size());
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < snarls.size(); ++i) {
        selected.alone[i] = measure(parts, splicer, *snarls[i]);
    }

    // The runs of several sites that are tested. Each site is in at most one.
    selected.tested = find_runs(parts, snarls, selected.alone);
    const size_t none = std::numeric_limits<size_t>::max();
    vector<size_t> run_of(snarls.size(), none);
    for (size_t r = 0; r < selected.tested.size(); ++r) {
        for (const size_t i : selected.tested[r].members) {
            run_of[i] = r;
        }
    }
    // The work: each tested run, then, where it is not treated, its members that can disagree
    // on their own, one after another; and each site in no tested run that can disagree on its
    // own. They are taken in the order of the lowest node ID of a run's first bound, and of a
    // site's start bound, so that work on neighbouring sites is done together and finds their
    // reads cached.
    selected.work = order_work(parts, snarls, selected.alone, selected.tested, run_of);
    return selected;
}

vector<SiteProposals> ReadConsensusStep::propose(const Parts& parts, const AlleleSplicer& splicer,
                                                 const vector<StagedSite*>& snarls,
                                                 const Selection& selected,
                                                 const BuildSite& build) {
    counted = ReadConsensusCounts();
    counted.sites = snarls.size();
    // The edit sites inside each node, which a run is not made one site across where a change
    // is called at one.
    index_edit_sites(parts);
    index_snarl_bounds(parts);
    set_limits(parts);
    AlleleLikelihoodCalculator& calculator = parts.genotyper->calculator();
    calculator.set_counted_fetches(false);
    vector<SiteProposals> proposed = treat_all(parts, splicer, snarls, selected.alone,
                                               selected.tested, selected.work, build);
    calculator.set_counted_fetches(true);
    edit_sites_on.clear();
    snarl_bounds.clear();
    return proposed;
}

}

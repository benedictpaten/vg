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

inline char fast_upper(char c) {
    return (c >= 'a' && c <= 'z') ? static_cast<char>(c - 32) : c;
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
    const auto [period, run_len] = pgphase_noisy::leading_tandem_repeat(jseq, 6, 4);
    if (period != 0 && (jseq.size() >= 6 || period <= 2) && run_len == jseq.size()) {
        return 1;
    }
    // Compound low-complexity tandem junctions (e.g., (CCCT)*n (CTTC)*m).
    if (jseq.size() < 8 || jseq.size() > 200) {
        return 0;
    }
    const auto ivs = pgphase_noisy::tandem_repeat_intervals(
        jseq, 6, 6, 200, /*min_copies=*/2, /*pad=*/0);
    size_t cov = 0;
    for (const auto& iv : ivs) {
        cov += static_cast<size_t>(iv.size());
    }
    if (cov * 5 >= jseq.size() * 4) {
        return 1;
    }
    // Boundary-touching repeat run (e.g., leading A*14 followed by unique seq).
    const int jlen = static_cast<int>(jseq.size());
    const auto& edge_ivs =
        (jseq.size() <= 100)
            ? ivs
            : pgphase_noisy::tandem_repeat_intervals(
                  jseq, 6, 10, 200, /*min_copies=*/2, /*pad=*/0);
    if (!edge_ivs.empty() && (edge_ivs.front().beg == 0 || edge_ivs.back().end == jlen)) {
        return 2;
    }
    return 0;
}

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
                                            handle_t end,
                                            const unordered_set<nid_t>* snarl_bounds,
                                            size_t start_gap = 0, size_t end_gap = 0,
                                            bool for_trigger = false);
bool linear_repeat_extends(const HandleGraph& graph, handle_t start, handle_t end,
                           const unordered_set<nid_t>* snarl_bounds);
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
    };
    Strand strands[2];
    /// The record keys of the edit sites inside the nodes between the members.
    vector<size_t> edits_between;
    /// Whether the run's reads were fetched and compared with the called sequences.
    bool fetched = false;
    /// Whether a called sequence or a consensus has more bases between the bounds than the
    /// scorer aligns of a read, or the reads and alleles need more alignments than it makes.
    bool over_cap = false;
    /// Whether too few spanning reads remained (e.g. after MAPQ filtering).
    bool too_few_reads = false;
    /// Whether the window failed to produce a usable consensus (over cap, too few reads, or
    /// empty plegma output), as opposed to running and confirming the existing call.
    bool no_usable_answer = false;
    /// Strands reset because a consensus altered boundary flank bases.
    size_t flank_resets = 0;
    /// Spanning reads left out of a strand's consensus for having more bases between the bounds
    /// than the scorer aligns.
    LimitCount long_reads;
    /// At a pure homopolymer site, the alleles the site already has that spell the run lengths
    /// its reads choose for the two strands, one per strand, where those differ from what the
    /// site is called as. The site gains no allele then, and takes this genotype instead.
    optional<vector<int>> homopolymer_genotype;

    /// Return whether any strand has a consensus that the run is treated for.
    void merge_retry_counts(const RunFinding& prev) {
        long_reads += prev.long_reads;
        flank_resets += prev.flank_resets;
    }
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
            if (linear_repeat_extends(graph, start, end, bounds)) {
                alone.can_disagree = true;
            }
        }
    }
    return alone;
}

namespace {
thread_local optional<std::array<string, 2>> tl_phased_pin_strands;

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
    tl_phased_pin_strands.reset();
    Run effective_run = run;
    RunFinding found = examine_run(parts, splicer, snarls, run, &effective_run, widen);
    if (found.treats()) {
        proposed = proposals_of(parts, splicer, snarls, effective_run, found);
        build(*proposed);
        if (tl_phased_pin_strands && proposed && proposed->site
            && proposed->site->score != nullptr && proposed->site->ploidy == 2) {
            const StagedSite& site = *proposed->site;
            const std::array<int, 2> allele_idx = match_panel_genotype(
                *parts.graph, site, parts.sites->get_site_start(site.net),
                parts.sites->get_site_end(site.net), *tl_phased_pin_strands);
            if (allele_idx[0] >= 0 && allele_idx[1] >= 0) {
                ProposalStep::pin_genotype(*proposed->site, {allele_idx[0], allele_idx[1]});
            }
        }
    }
    tl_phased_pin_strands.reset();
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
    // Chain-sequence repeat-interval index used for noisy/tandem seed runs.
    // Built purely from each maximal joinable snarl chain's own graph sequence (no reference path).
    const bool use_noisy_seeds = options.consensus.use_repeat_consensus_ext()
                                && parts.graph != nullptr;
    constexpr int kChainNoisyFlank = 10;
    constexpr int kChainNoisyMaxLen = 500;
    constexpr size_t kChainNoisyContext = 30;
    struct ChainNoisySpan {
        int chain_id = -1;
        int iv_idx = -1;
    };
    vector<ChainNoisySpan> chain_spans(snarls.size());
    if (use_noisy_seeds) {
        auto shortest_interior = [&](const StagedSite& site) -> string {
            const CandidateAlleles& ca = site.alleles;
            const handle_t hs = parts.sites->get_site_start(site.net);
            const handle_t he = parts.sites->get_site_end(site.net);
            const size_t bl = graph.get_length(hs);
            const size_t al = graph.get_length(he);
            bool have = false;
            string best;
            for (size_t a = 0; a < ca.walks.size(); ++a) {
                if (ca.walks[a].size() < 2 || ca.walks[a].front() != hs
                    || ca.walks[a].back() != he) {
                    continue;
                }
                const string sp = ca.sequence(graph, a);
                if (sp.size() < bl + al) {
                    continue;
                }
                string inner = sp.substr(bl, sp.size() - bl - al);
                if (!have || inner.size() < best.size()
                    || (inner.size() == best.size() && inner < best)) {
                    best = std::move(inner);
                    have = true;
                }
            }
            return best;
        };
        int next_chain_id = 0;
        for (size_t i = 0; i < snarls.size(); ++i) {
            if (!can_join(i) || follows[i] || next[i] == none) {
                continue;
            }
            vector<size_t> chain;
            for (size_t cur = i; cur != none; cur = next[cur]) {
                chain.push_back(cur);
            }
            if (chain.size() < 2) {
                continue;
            }
            string chain_seq;
            const string start_seq =
                graph.get_sequence(parts.sites->get_site_start(snarls[chain.front()]->net));
            if (start_seq.size() > kChainNoisyContext) {
                chain_seq.append(start_seq, start_seq.size() - kChainNoisyContext,
                                 kChainNoisyContext);
            } else {
                chain_seq.append(start_seq);
            }
            vector<int> span_beg(chain.size(), 0);
            vector<int> span_end(chain.size(), 0);
            for (size_t k = 0; k < chain.size(); ++k) {
                const size_t m = chain[k];
                span_beg[k] = static_cast<int>(chain_seq.size());
                chain_seq.append(shortest_interior(*snarls[m]));
                span_end[k] = static_cast<int>(chain_seq.size());
                if (k + 1 < chain.size()) {
                    for (const handle_t& h : nodes_after[m]) {
                        chain_seq.append(graph.get_sequence(h));
                    }
                }
            }
            const string end_seq =
                graph.get_sequence(parts.sites->get_site_end(snarls[chain.back()]->net));
            chain_seq.append(end_seq, 0, std::min(end_seq.size(), kChainNoisyContext));
            if (chain_seq.empty()
                || chain_seq.size() > static_cast<size_t>(std::numeric_limits<int>::max())) {
                continue;
            }
            const int chain_len = static_cast<int>(chain_seq.size());
            const auto raw = pgphase_noisy::extension_intervals(chain_seq);
            vector<pgphase_noisy::Interval> padded;
            for (const auto& iv : raw) {
                const int pb = std::max(0, iv.beg - kChainNoisyFlank);
                const int pe = std::min(chain_len, iv.end + kChainNoisyFlank);
                if (pe - pb > kChainNoisyMaxLen) {
                    continue;
                }
                if (!padded.empty() && pb <= padded.back().end
                    && pe - padded.back().beg <= kChainNoisyMaxLen) {
                    padded.back().end = std::max(padded.back().end, pe);
                } else {
                    padded.push_back(pgphase_noisy::Interval{pb, pe});
                }
            }
            if (padded.empty()) {
                continue;
            }
            const int cid = next_chain_id++;
            for (size_t k = 0; k < chain.size(); ++k) {
                const int rbeg = span_beg[k];
                const int rend = span_end[k];
                int iv_idx = -1;
                auto ub = std::upper_bound(
                    padded.begin(), padded.end(), rbeg,
                    [](int val, const pgphase_noisy::Interval& iv) { return val < iv.beg; });
                for (ptrdiff_t pos = static_cast<ptrdiff_t>(ub - padded.begin()) - 1; pos >= 0;
                     --pos) {
                    if (rbeg - padded[pos].beg > kChainNoisyMaxLen) {
                        break;
                    }
                    if (padded[pos].beg <= rbeg && rend <= padded[pos].end) {
                        iv_idx = static_cast<int>(pos);
                        break;
                    }
                }
                chain_spans[chain[k]] = ChainNoisySpan{cid, iv_idx};
            }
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
        const bool use_plegma_ext = options.consensus.method == ConsensusMethod::plegma
                                    && options.consensus.use_repeat_consensus_ext();
        const bool keep_repeat_runs = use_plegma_ext && options.consensus.keep_repeat_interval_runs;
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
            } else if (use_plegma_ext) {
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
        // Rule A: if any top-level snarl inside a padded extension_interval (<=500 bp)
        // containing >=2 consecutive chain members is noisy, force all members in that interval to
        // be seeded so they merge into one repeat-complete run.
        if (use_noisy_seeds) {
            for (size_t i = 0; i < snarls.size(); ++i) {
                if (!can_join(i) || follows[i]) {
                    continue;
                }
                size_t at = i;
                while (at != none) {
                    const auto& cs = chain_spans[at];
                    if (cs.chain_id < 0 || cs.iv_idx < 0 || blocked[at]) {
                        at = next[at];
                        continue;
                    }
                    vector<size_t> group;
                    size_t cur = at;
                    while (cur != none && !blocked[cur]
                           && chain_spans[cur].chain_id == cs.chain_id
                           && chain_spans[cur].iv_idx == cs.iv_idx) {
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
        auto is_clean_long_junction = [&](size_t left, size_t right) -> bool {
            if (!use_plegma_ext) {
                return false;
            }
            if (keep_repeat_runs) {
                if (chain_spans[left].chain_id >= 0
                    && chain_spans[left].chain_id == chain_spans[right].chain_id
                    && chain_spans[left].iv_idx >= 0
                    && chain_spans[left].iv_idx == chain_spans[right].iv_idx) {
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
            auto close = [&]() {
                if (run.members.size() > 1) {
                    out.push_back(std::move(run));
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
                    && is_clean_long_junction(before, at)) {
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

    bool extended() const { return !left_nodes.empty() || !right_nodes.empty(); }
};

/// Detect shortest repeat period `p` in `1..6` at the start of `s` (requiring at least
/// `max(2*p, 4)` bases of exact period-`p` repetition), returning 0 if none.
LinearRepeatExt extend_linear_repeat_bounds(const HandleGraph& graph, handle_t start,
                                            handle_t end,
                                            const unordered_set<nid_t>* snarl_bounds,
                                            size_t start_gap, size_t end_gap,
                                            bool for_trigger) {
    LinearRepeatExt ext;
    ext.ext_start = start;
    ext.ext_end = end;
    string start_seq = graph.get_sequence(start);
    string end_seq = graph.get_sequence(end);
    if (start == end) {
        return ext;
    }
    const size_t max_ext_bases = kMaxNoisyRepeatExtBases;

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
            auto [p, run_len] = pgphase_noisy::leading_tandem_repeat(walked);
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
            const bool trigger_ok = !for_trigger || p == 1 || run_len >= 8;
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

    extend_side(true, start, end, start_gap, start_seq, ext.left_nodes, ext.left_seq,
                ext.ext_start);
    extend_side(false, end, start, end_gap, end_seq, ext.right_nodes, ext.right_seq,
                ext.ext_end);

    return ext;
}

bool linear_repeat_extends(const HandleGraph& graph, handle_t start, handle_t end,
                           const unordered_set<nid_t>* snarl_bounds) {
    return extend_linear_repeat_bounds(graph, start, end, snarl_bounds, 0, 0, true).extended();
}

string tail_flank(const string& s, size_t n) {
    return (n == 0 || s.size() <= n) ? (n == 0 ? "" : s) : s.substr(s.size() - n);
}

string head_flank(const string& s, size_t n) {
    return (n == 0 || s.size() <= n) ? (n == 0 ? "" : s) : s.substr(0, n);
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
    const handle_t start = run.left_nodes.size() >= 2
                               ? run.left_nodes.front()
                               : parts.sites->get_site_start(snarls[run.members.front()]->net);
    const handle_t end = run.right_nodes.size() >= 2
                             ? run.right_nodes.back()
                             : parts.sites->get_site_end(snarls[run.members.back()]->net);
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
        vector<double> favour(reads.size(), 0.0);
        if (options.consensus.use_repeat_consensus_ext()) {
            // Compute leave-run-out strand log-odds excluding every member of the run at once.
            vector<size_t> member_keys;
            member_keys.reserve(run.members.size());
            for (const size_t i : run.members) {
                member_keys.push_back(snarls[i]->record_key);
            }
            const ReadStrandTable::ExcludedSites excluded =
                parts.read_strands->prepare_excluded_sites(member_keys);
            for (size_t r = 0; r < reads.size(); ++r) {
                const double log_odds =
                    parts.read_strands->read_strand_log_odds_excluding(excluded, reads[r].name);
                favour[r] = std::isfinite(log_odds) ? log_odds : 0.0;
            }
        } else {
            for (const size_t i : run.members) {
                const size_t key = snarls[i]->record_key;
                unordered_map<uint64_t, double> own;
                const bool have_own = parts.read_strands->site_own_strand_log_odds(key, own);
                for (size_t r = 0; r < reads.size(); ++r) {
                    const double log_odds = parts.read_strands->read_strand_log_odds(
                        key, reads[r].name, have_own ? &own : nullptr);
                    favour[r] += std::isfinite(log_odds) ? log_odds : 0.0;
                }
            }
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
    if (options.consensus.use_repeat_consensus_ext()
        && dropped_long > 0 && (dropped_long >= 2 || dropped_long * 10 >= strand_total)) {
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
                const double ll_cons =
                    score_pure_homopolymer_allele(*hp_model, hp_site, 1, *obs_m, strand);
                const double ll_call =
                    score_pure_homopolymer_allele(*hp_model, hp_site, 0, *obs_m, strand);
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

void ReadConsensusStep::run_plegma_diploid_consensus(
        const Parts& parts, const vector<StagedSite*>& snarls, const Run& run,
        const Run& effective_run, handle_t orig_start, handle_t orig_end,
        handle_t win_start, handle_t win_end, const bool (&crosses)[2],
        const string (&win_called)[2],
        vector<AlleleLikelihoodCalculator::SpanningRead>& reads, RunFinding& found,
        size_t bound_start_flank, size_t bound_end_flank,
        const string& bf_seq, const string& ef_seq) const {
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
        constexpr float min_freq = 0.25f;
        bool unanimous_called = false;
        size_t unan_support[2] = {0, 0};
        if (phased_ok) {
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
        auto count_two_clusters = [](const vector<int>& clusters) {
            size_t a = 0, b = 0;
            for (int c : clusters) {
                if (c == 0) {
                    ++a;
                } else if (c == 1) {
                    ++b;
                }
            }
            return pair<size_t, size_t>{a, b};
        };
        bool use_phased = phased_ok;
        // When unphased clustering returns 2 clusters with P(Bin(a+b, 0.5) >= max(a, b))
        // < 0.01, re-run with max_clusters=1
        // so spurious minor error clusters cannot produce false hets.
        if (!phased_ok && res.strand[0] && res.strand[1]) {
            const auto [c0, c1] = count_two_clusters(res.read_cluster);
            if (uneven_cluster_split(c0, c1)) {
                res = plegma_clustered_consensus_vg(
                    read_bases, read_rev, flank_l, flank_r, options.consensus.max_reads,
                    options.consensus.hp_model.get(), 1, min_freq);
            }
        }
        if (!res.strand[0] && !res.strand[1]) {
            found.no_usable_answer = true;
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
            const bool swap = match_diploid_clusters(win_called, *res.strand[0], *res.strand[1]);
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

            if (cand[strand] && options.consensus.keep_homopolymer_lengths
                && options.consensus.homopolymer_min_run > 0) {
                cand[strand] = keep_homopolymer_lengths_with_flanks(
                    *cand[strand], win_called[strand], options.consensus, win_before, win_after);
            }
            if (!cand[strand] || *cand[strand] == win_called[strand]
                || clamp * (double)s_bases.size() < options.min_gain) {
                continue;
            }
            found.strands[strand].candidate = true;
            const double gain = score_candidate_gain(calculator, s_bases, s_rev,
                                                     win_called[strand], *cand[strand],
                                                     win_before, win_after);
            if (gain < options.min_gain) {
                continue;
            }
            found.strands[strand].consensus = std::move(*cand[strand]);
        }
        const bool has_bound_flanks = (bound_start_flank > 0 || bound_end_flank > 0);
        auto strip_bound = [&](const string& seq) -> optional<string> {
            if (!has_bound_flanks) {
                return seq;
            }
            return strip_bound_flank(seq, bf_seq, ef_seq);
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
                        ++found.flank_resets;
                    }
                }
            }
        }
        if (options.consensus.pin_phased_consensus && hp_model != nullptr
            && use_phased && found.treats()
            && found.strands[0].reads >= 6 && found.strands[1].reads >= 6) {
            tl_phased_pin_strands = std::array<string, 2>{
                found.strands[0].consensus ? *found.strands[0].consensus : inner_called[0],
                found.strands[1].consensus ? *found.strands[1].consensus : inner_called[1]};
        }
        if (options.consensus.pin_phased_consensus && hp_model != nullptr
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
        if (options.consensus.pin_phased_consensus && hp_model != nullptr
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
    spell_called(parts, splicer, snarls, run, called, crosses, &edit_sites_on);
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
    {
    const bool use_plegma_diploid =
        options.consensus.method == ConsensusMethod::plegma && have_plegma()
        && crosses[0] && crosses[1];
    const bool use_repeat_ext = options.consensus.use_repeat_consensus_ext();
    const bool same_nested_parent =
        first_site.placement.level == last_site.placement.level
        && first_site.placement.parent_record_key == last_site.placement.parent_record_key;
    const bool is_nested_ext = use_repeat_ext && first_site.placement.level > 0 && same_nested_parent
                               && !parts.sites->is_edit(first_site.net)
                               && !parts.sites->is_merged_site(first_site.net)
                               && !parts.sites->is_edit(last_site.net)
                               && !parts.sites->is_merged_site(last_site.net);
    const bool allow_ext = widen && use_plegma_diploid && use_repeat_ext
                           && ((first_site.placement.level == 0 && last_site.placement.level == 0)
                               || is_nested_ext);
    LinearRepeatExt ext;
    bool use_ext = false;
    size_t bound_start_flank = 0;
    size_t bound_end_flank = 0;
    const bool want_bound_flanks =
        use_plegma_diploid && use_repeat_ext && options.consensus.boundary_flanks;
    size_t* sf_ptr = want_bound_flanks ? &bound_start_flank : nullptr;
    size_t* ef_ptr = want_bound_flanks ? &bound_end_flank : nullptr;
    vector<AlleleLikelihoodCalculator::SpanningRead> reads;
    if (allow_ext) {
        const unordered_set<nid_t>* bounds = snarl_bounds.empty() ? nullptr : &snarl_bounds;
        ext = extend_linear_repeat_bounds(*parts.graph, orig_start, orig_end, bounds,
                                          first_site.score->spans.start_gap,
                                          last_site.score->spans.end_gap,
                                          false);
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
            && ext.left_seq.size() + called[0].size() + ext.right_seq.size() <= max_bases
            && ext.left_seq.size() + called[1].size() + ext.right_seq.size() <= max_bases) {
            Run candidate_run = run;
            candidate_run.left_nodes = ext.left_nodes;
            candidate_run.right_nodes = ext.right_nodes;
            vector<size_t> candidate_edits;
            const bool blocked_by_edits = edits_between(*parts.graph, *parts.phase_table,
                                                        edit_sites_on, candidate_run,
                                                        candidate_edits);
            if (placed_alike(snarls, candidate_run)
                && (!blocked_by_edits || candidate_run.extended())) {
                reads = fetch_spanning(parts, snarls, candidate_run, sf_ptr, ef_ptr);
                if (reads.size() >= options.reads_needed(clamp)) {
                    use_ext = true;
                    found.edits_between = std::move(candidate_edits);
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
    read_count = reads.size();
    if (read_count < options.reads_needed(clamp)) {
        found.too_few_reads = true;
        found.no_usable_answer = true;
        return found;
    }
    if (use_ext) {
        bool win_crosses[2] = {true, true};
        spell_called(parts, splicer, snarls, effective_run, win_called, win_crosses,
                     &edit_sites_on);
        crosses[0] = win_crosses[0];
        crosses[1] = win_crosses[1];
    } else {
        win_called[0] = called[0];
        win_called[1] = called[1];
    }

    // Do not replace a large snarl/run with a consensus built from a severely depleted
    // spanning subset (e.g. 4 spanning reads in a 43x region across a 13 kb parent snarl):
    // the few spanning reads are length-biased toward the shortest allele and replacing a
    // parent snarl suppresses its nested child calls.
    const size_t max_called_len = std::max(crosses[0] ? win_called[0].size() : size_t(0),
                                           crosses[1] ? win_called[1].size() : size_t(0));
    if (use_plegma_diploid && max_called_len >= 1000) {
        size_t max_site_dp = 0;
        for (const size_t m : effective_run.members) {
            if (snarls[m]->score != nullptr) {
                max_site_dp = std::max(max_site_dp, snarls[m]->score->n_reads);
            }
        }
        if (max_site_dp >= 15 && read_count * 4 < max_site_dp) {
            found.too_few_reads = true;
            found.no_usable_answer = true;
            if (effective_run.extended() && !run.extended()) {
                {
                RunFinding narrow =
                    examine_run(parts, splicer, snarls, run, effective_run_out, /*widen=*/false);
                narrow.merge_retry_counts(found);
                return narrow;
            }
            }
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
        run_plegma_diploid_consensus(parts, snarls, run, effective_run, orig_start, orig_end,
                                     win_start, win_end, crosses, plegma_called, reads, found,
                                     bound_start_flank, bound_end_flank, bf_seq, ef_seq);
    } else {
        const vector<int> strand_of = strands_of(parts, snarls, run, reads, crosses);
        const bool have_hp = parts.genotyper->calculator().hp_model() != nullptr;
        const string fb = have_hp ? linear_flank_before(*parts.graph, orig_start, 64)
                                  : parts.graph->get_sequence(orig_start);
        const string fa = have_hp ? linear_flank_after(*parts.graph, orig_end, 64)
                                  : parts.graph->get_sequence(orig_end);
        for (int strand = 0; strand < 2; ++strand) {
            if (crosses[strand]) {
                test_strand(parts, reads, strand_of, strand, called[strand], fb, fa, found);
            }
        }
    }
    }
    auto leave_alone = [&]() {
        for (RunFinding::Strand& on : found.strands) {
            on.consensus.reset();
        }
    };
    if (found.over_cap) {
        leave_alone();
        if (effective_run.extended() && !run.extended()) {
            {
                RunFinding narrow =
                    examine_run(parts, splicer, snarls, run, effective_run_out, /*widen=*/false);
                narrow.merge_retry_counts(found);
                return narrow;
            }
        }
        return found;
    }
    if (!found.treats()) {
        if (effective_run.extended() && !run.extended() && !found.homopolymer_genotype
            && found.no_usable_answer) {
            {
                RunFinding narrow =
                    examine_run(parts, splicer, snarls, run, effective_run_out, /*widen=*/false);
                narrow.merge_retry_counts(found);
                return narrow;
            }
        }
        return found;
    }

    if (effective_run.members.size() == 1 && !effective_run.extended()) {
        // A snarl on its own gains no consensus that one of its alleles spells.
        const optional<string> saved_consensus[2] = {
            found.strands[0].consensus, found.strands[1].consensus};
        drop_spelled(parts, *snarls[effective_run.members.front()], found);
        if (options.consensus.pin_phased_consensus && tl_phased_pin_strands && found.treats()) {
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
        if (effective_run.extended() && !run.extended()) {
            {
                RunFinding narrow =
                    examine_run(parts, splicer, snarls, run, effective_run_out, /*widen=*/false);
                narrow.merge_retry_counts(found);
                return narrow;
            }
        }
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
    // allele where every member has one. A run with a called edit on a junction node is left
    // unmerged unless it is widened or repeat-extension plegma consensus is active, in which case
    // `spell_called` splices called junction/extension edits per strand and
    // `ProposalStep::edit_covered_by_merged` verifies the merged site's called alleles cover them.
    const bool blocked = edits_between(*parts.graph, *parts.phase_table, edit_sites_on, run,
                                       found.edits_between);
    const bool allow_ext_edits = options.consensus.use_repeat_consensus_ext()
                                 && options.consensus.method == ConsensusMethod::plegma;
    return placed_alike(snarls, run) && (!blocked || run.extended() || allow_ext_edits);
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

bool ReadConsensusStep::match_diploid_clusters(const string (&called)[2], const string& part0,
                                               const string& part1) {
    auto len_diff = [](const string& a, const string& b) {
        return a.size() > b.size() ? a.size() - b.size() : b.size() - a.size();
    };
    const size_t d_straight = len_diff(part0, called[0]) + len_diff(part1, called[1]);
    const size_t d_swap = len_diff(part0, called[1]) + len_diff(part1, called[0]);
    if (d_swap != d_straight) {
        return d_swap < d_straight;
    }
    const int eq_straight = (part0 == called[0] ? 1 : 0) + (part1 == called[1] ? 1 : 0);
    const int eq_swap = (part0 == called[1] ? 1 : 0) + (part1 == called[0] ? 1 : 0);
    if (eq_swap != eq_straight) {
        return eq_swap > eq_straight;
    }
    auto hamming = [](const string& a, const string& b) {
        const size_t n = std::min(a.size(), b.size());
        size_t d = (a.size() > b.size() ? a.size() - b.size() : b.size() - a.size());
        for (size_t k = 0; k < n; ++k) {
            if (a[k] != b[k]) {
                ++d;
            }
        }
        return d;
    };
    const size_t h_straight = hamming(part0, called[0]) + hamming(part1, called[1]);
    const size_t h_swap = hamming(part0, called[1]) + hamming(part1, called[0]);
    return h_swap < h_straight;
}

optional<string> ReadConsensusStep::strip_bound_flank(const string& seq,
                                                      const string& bf_seq,
                                                      const string& ef_seq) {
    if (seq.size() < bf_seq.size() + ef_seq.size()
        || !seq.starts_with(bf_seq) || !seq.ends_with(ef_seq)) {
        return std::nullopt;
    }
    return seq.substr(bf_seq.size(), seq.size() - bf_seq.size() - ef_seq.size());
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
        if (proposed_alone[i] && proposed_alone[i]->run.extended()
            && (proposed_alone[i]->refused_low_span || proposed_alone[i]->refused_edit_loss)) {
            optional<SiteProposals> narrow_prop;
            RunFinding narrow_found = treat_run(parts, splicer, snarls, Run{{i}, {}}, narrow_prop,
                                                build, /*widen=*/false);
            if (!narrow_prop
                || (!narrow_prop->refused_low_span && !narrow_prop->refused_edit_loss)) {
                narrow_found.merge_retry_counts(found_alone[i]);
                found_alone[i] = std::move(narrow_found);
                proposed_alone[i] = std::move(narrow_prop);
            }
        }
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
        if (!found_run[index].treats()
            || (proposed_run[index]
                && (proposed_run[index]->refused_low_span
                    || proposed_run[index]->refused_edit_loss))) {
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
#pragma omp parallel
#pragma omp single
        for (size_t b = 0; b + 1 < starts.size(); ++b) {
#pragma omp task firstprivate(b) default(shared)
            {
                treat(starts[b]);
#pragma omp taskgroup
                for (size_t w = starts[b] + 1; w < starts[b + 1]; ++w) {
#pragma omp task firstprivate(w) default(shared)
                    treat(w);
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
        counted.too_few_reads += found_run[r].too_few_reads ? 1 : 0;
        counted.flank_resets += found_run[r].flank_resets;
        if (found_run[r].treats()) {
            proposed.push_back(std::move(*proposed_run[r]));
        }
    }
    for (size_t i = 0; i < snarls.size(); ++i) {
        const RunFinding& found = found_alone[i];
        if (found.homopolymer_genotype && !found.treats()) {
            // The reads chose run lengths that alleles of the site spell.
            ProposalStep::pin_genotype(*snarls[i], *found.homopolymer_genotype);
            if (parts.linker != nullptr) {
                parts.linker->refile(snarls[i]->record_key, *snarls[i]);
            }
            ++counted.homopolymer_genotypes;
        }
        counted.tested += found.fetched ? 1 : 0;
        counted.over_cap += found.over_cap ? 1 : 0;
        counted.long_reads += found.long_reads;
        counted.too_few_reads += found.too_few_reads ? 1 : 0;
        counted.flank_resets += found.flank_resets;
        counted.candidate_strands += (found.strands[0].candidate ? 1 : 0)
                                     + (found.strands[1].candidate ? 1 : 0);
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
        if (p.refused_low_span || p.refused_edit_loss) {
            kept.push_back(std::move(p));
            continue;
        }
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
        outer = widened_outer_bounds(*parts.graph, p.run);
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
                parts.sites->remove_merged_site(p.site->net);
            }
            // The run is treated again between its own bounds, which lie outside every other
            // site, so that it keeps the consensus its reads have there.
            Run narrow = p.run;
            narrow.left_nodes.clear();
            narrow.right_nodes.clear();
            optional<SiteProposals> again;
            RunFinding again_found =
                treat_run(parts, splicer, snarls, narrow, again, build, false);
            counted.long_reads += again_found.long_reads;
            counted.flank_resets += again_found.flank_resets;
            if (again_found.homopolymer_genotype && !again_found.treats()
                && narrow.members.size() == 1) {
                ProposalStep::pin_genotype(*snarls[narrow.members.front()],
                                           *again_found.homopolymer_genotype);
                if (parts.linker != nullptr) {
                    parts.linker->refile(snarls[narrow.members.front()]->record_key,
                                         *snarls[narrow.members.front()]);
                }
                ++counted.homopolymer_genotypes;
            } else if (again_found.treats() && again && !again->run.extended()
                       && !again->refused_low_span && !again->refused_edit_loss) {
                kept.push_back(std::move(*again));
            } else if (!again_found.treats() && !again_found.no_usable_answer
                       && (!again || (!again->refused_low_span && !again->refused_edit_loss))
                       && narrow.members.size() == 1) {
                // Narrow single-site retry ran and confirmed the existing alleles.
            } else {
                if (again && (again->refused_low_span || again->refused_edit_loss)) {
                    kept.push_back(std::move(*again));
                }
                if (narrow.members.size() > 1) {
                    for (const size_t member_idx : narrow.members) {
                        Run single;
                        single.members.push_back(member_idx);
                        optional<SiteProposals> single_prop;
                        RunFinding single_found =
                            treat_run(parts, splicer, snarls, single, single_prop, build, false);
                        counted.long_reads += single_found.long_reads;
                        counted.flank_resets += single_found.flank_resets;
                        if (single_found.homopolymer_genotype && !single_found.treats()) {
                            ProposalStep::pin_genotype(*snarls[member_idx],
                                                       *single_found.homopolymer_genotype);
                            if (parts.linker != nullptr) {
                                parts.linker->refile(snarls[member_idx]->record_key,
                                                     *snarls[member_idx]);
                            }
                            ++counted.homopolymer_genotypes;
                        } else if (single_found.treats() && single_prop
                                   && !single_prop->run.extended()) {
                            kept.push_back(std::move(*single_prop));
                        }
                    }
                }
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

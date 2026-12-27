/** \file sequence_allele_scoring.cpp
 *
 * Scores reads against the alleles of a snarl that has an allele given as a sequence rather
 * than a walk, by aligning the bases a read has between the snarl's bounds. Methods of
 * GraphAlignedAlleleLikelihoodCalculator.
 */

#include "allele_likelihood.hpp"
#include "allele_likelihood_internal.hpp"
#include "limit_counts.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

void GraphAlignedAlleleLikelihoodCalculator::SnarlBounds::set(const HandleGraph& graph,
                                                             const MaterializedSite& site) {
    start = graph.get_id(site.start);
    start_backward = graph.get_is_reverse(site.start);
    end = graph.get_id(site.end);
    end_backward = graph.get_is_reverse(site.end);
}

size_t GraphAlignedAlleleLikelihoodCalculator::SnarlBounds::longest_gap(const ReadStep& step) {
    const Mapping& mapping = *step.mapping;
    auto inserts = [&](int i) {
        return mapping.edit(i).from_length() == 0 && mapping.edit(i).to_length() > 0;
    };
    int from = 0;
    int to = mapping.edit_size();
    while (from < to && inserts(from)) {
        ++from;
    }
    while (to > from && inserts(to - 1)) {
        --to;
    }
    size_t longest = 0;
    for (int i = from; i < to; ++i) {
        const Edit& edit = mapping.edit(i);
        if (edit.from_length() != edit.to_length()) {
            longest = std::max(longest, (size_t)std::max(edit.from_length(), edit.to_length()));
        }
    }
    return longest;
}

size_t GraphAlignedAlleleLikelihoodCalculator::SnarlBounds::gap_beyond(
    const HandleGraph& graph, const Path& path, int64_t at, bool back, size_t reach) {
    auto node_of = [&](int64_t i) {
        const Position& position = path.mapping((int)i).position();
        return graph.get_handle(position.node_id(), position.is_reverse());
    };
    // Every walk takes a node from the bound where it is the only node on that side of the
    // one before it, has only that one before it, and only one node after it.
    if (graph.get_degree(node_of(at), back) != 1) {
        return 0;
    }
    size_t longest = 0;
    const Mapping& bound = path.mapping((int)at);
    const int64_t step = back ? -1 : 1;
    for (int64_t e = back ? 0 : bound.edit_size() - 1;
         e >= 0 && e < bound.edit_size() && bound.edit((int)e).from_length() == 0; e -= step) {
        longest = std::max(longest, (size_t)bound.edit((int)e).to_length());
    }
    size_t bases = 0;
    for (int64_t i = at + step; i >= 0 && i < path.mapping_size() && bases < reach; i += step) {
        if (graph.get_degree(node_of(i), !back) != 1 || graph.get_degree(node_of(i), back) != 1) {
            break;
        }
        for (const Edit& edit : path.mapping((int)i).edit()) {
            if (edit.from_length() != edit.to_length()) {
                longest = std::max(longest,
                                   (size_t)std::max(edit.from_length(), edit.to_length()));
            }
            bases += (size_t)edit.from_length();
        }
    }
    return longest;
}

/// The nats below a read's best score at which the read's entry for an allele is taken as 0.
/// The entry, e^(score - best), is then below 2^-150, which is 0 as a float, as read phasing
/// keeps it (`PhaseReadEvidence::rel` in read_phasing.hpp, and `AnchorSiteEvidence::rel` in
/// anchor_pins.hpp), and far below what the chance that the read is mismapped adds to it.
static constexpr double SEQUENCE_ALLELE_MARGIN = 104.0;
static_assert(std::is_same_v<decltype(PhaseReadEvidence::rel)::value_type, float>
                  && std::is_same_v<decltype(AnchorSiteEvidence::rel)::value_type, float>,
              "SEQUENCE_ALLELE_MARGIN assumes read phasing keeps an entry as a float");
static_assert(SEQUENCE_ALLELE_MARGIN
                  >= -(numeric_limits<float>::min_exponent - numeric_limits<float>::digits - 1)
                         * 0.6931471805599453,
              "e^-SEQUENCE_ALLELE_MARGIN must round to 0 as a float");

/// Return the costs that make the string aligner find the alignment of a read's bases to a
/// sequence that `scorer` scores highest (see `score_spanned`).
static StringAlignerParams sequence_aligner(const EditAlignmentScorer& scorer) {
    StringAlignerParams aligner;
    aligner.mismatch = 2 * ((int32_t)scorer.match + (int32_t)scorer.mismatch);
    aligner.gap_open = 2 * std::max(0, (int32_t)scorer.gap_open - (int32_t)scorer.gap_extension);
    aligner.gap_extend = 2 * (int32_t)scorer.gap_extension + (int32_t)scorer.match;
    aligner.long_gaps = false;
    aligner.wavefront = true;
    return aligner;
}

GraphAlignedAlleleLikelihoodCalculator::SequenceAlleles::SequenceAlleles(
    const HandleGraph& graph, const MaterializedSite& site, const EditAlignmentScorer& scorer,
    bool align_panel_indels) {
    const CandidateAlleles& alleles = site.alleles;
    bool found = false;
    for (size_t a = 0; a < alleles.walks.size(); ++a) {
        found = found || !alleles.spelled_by_walk(a);
    }
    const bool panel_candidate = !found && align_panel_indels
                                 && alleles.walks.size() >= 2 && alleles.walks.size() <= 16;
    if ((!found && !panel_candidate) || site.bounds_inside_nodes(graph)) {
        return;
    }
    has_sequence = found;
    if (found) {
        for (size_t a = 0; a < alleles.walks.size(); ++a) {
            is_sequence.push_back(!alleles.spelled_by_walk(a));
        }
    }
    set(graph, site);
    if (start == end) {
        return;
    }
    const size_t before = graph.get_length(site.start);
    const size_t after = graph.get_length(site.end);
    start_len = before;
    end_len = after;
    size_t min_len = numeric_limits<size_t>::max();
    size_t max_len = 0;
    for (size_t a = 0; a < alleles.walks.size(); ++a) {
        const Traversal& walk = alleles.walks[a];
        const string spelled = alleles.sequence(graph, a);
        if (walk.size() < 2 || walk.front() != site.start || walk.back() != site.end
            || spelled.size() < before + after) {
            interiors.clear();
            return;
        }
        string inner = spelled.substr(before, spelled.size() - before - after);
        for (char& b : inner) {
            b = (char)toupper(b);
        }
        min_len = std::min(min_len, inner.size());
        max_len = std::max(max_len, inner.size());
        interiors.push_back(std::move(inner));
    }
    if (panel_candidate && (min_len == max_len || max_len > 1500)) {
        interiors.clear();
        return;
    }
    aligned = true;
}



void GraphAlignedAlleleLikelihoodCalculator::SequenceAlleles::widen_flanks(
    const HandleGraph& graph, const MaterializedSite& site,
    size_t new_start_flank, size_t new_end_flank) {
    if (!aligned) {
        return;
    }
    const size_t sf = std::min(new_start_flank, start_len);
    const size_t ef = std::min(new_end_flank, end_len);
    if (sf == start_flank && ef == end_flank) {
        return;
    }
    string prefix = sf > 0 ? graph.get_sequence(site.start).substr(start_len - sf, sf) : string();
    string suffix = ef > 0 ? graph.get_sequence(site.end).substr(0, ef) : string();
    upper_inplace(prefix);
    upper_inplace(suffix);
    for (string& inner : interiors) {
        const size_t core_len = inner.size() - start_flank - end_flank;
        inner = prefix + inner.substr(start_flank, core_len) + suffix;
    }
    start_flank = sf;
    end_flank = ef;
}

void collect_hp_extra_nodes(const HandleGraph& graph, const GraphHomopolymerSite& hp_site,
                            GraphAlignedAlleleLikelihoodCalculator::NodeSet& out) {
    if (!hp_site.active() || !hp_site.extended()) {
        return;
    }
    for (size_t i = 0; i + 1 < hp_site.left_chain.size(); ++i) {
        out.insert(graph.get_id(hp_site.left_chain[i]));
    }
    for (size_t i = 1; i < hp_site.right_chain.size(); ++i) {
        out.insert(graph.get_id(hp_site.right_chain[i]));
    }
}

optional<int> measure_hp_read(const HandleGraph& graph, const GraphHomopolymerSite& hp_site,
                              const Alignment& aln, const Mapping* first_map,
                              const Mapping* last_map, size_t first_off, size_t last_off,
                              size_t from, size_t to) {
    if (hp_site.extended()) {
        return measure_graph_homopolymer_read(graph, hp_site, aln, first_map, last_map, first_off,
                                              last_off, from, to);
    }
    return measure_pure_homopolymer_read(hp_site.hp, aln.sequence().substr(from, to - from));
}

void build_effective_flanks(const string& before_flank, const string& after_flank,
                            const string& ref_interior, size_t start_trim, size_t end_trim,
                            string& eff_before, string& eff_after) {
    const size_t s0 = ref_interior.size();
    const size_t pre_take = std::min(start_trim, s0);
    const size_t suf_take = std::min(end_trim, s0);
    eff_before.reserve(before_flank.size() + pre_take);
    eff_before.append(before_flank);
    eff_before.append(ref_interior, 0, pre_take);
    eff_after.reserve(suf_take + after_flank.size());
    eff_after.append(ref_interior, s0 - suf_take, suf_take);
    eff_after.append(after_flank);
}

size_t required_flank_support(const vector<size_t>& counts, size_t min_support) {
    size_t cum = 0;
    for (size_t req = counts.size(); req > 1; --req) {
        cum += counts[req - 1];
        if (cum >= min_support) {
            return req - 1;
        }
    }
    return 0;
}

string boundary_indel_seq(const Edit& edit, const string& rseq, const string& node_seq,
                          size_t npos, size_t rpos, size_t fl, size_t tl) {
    if (fl != 0) {
        return node_seq.substr(npos, fl);
    }
    string seq = !edit.sequence().empty() ? edit.sequence()
                                          : (rpos + tl <= rseq.size() ? rseq.substr(rpos, tl) : string());
    upper_inplace(seq);
    return seq;
}

/// Return true if `a` and `b` are cyclic rotations of each other (same length > 0).
bool is_cyclic_rotation(const string& a, const string& b) {
    if (a.empty() || a.size() != b.size()) {
        return false;
    }
    const size_t k = a.size();
    for (size_t shift = 0; shift < k; ++shift) {
        bool ok = true;
        for (size_t i = 0; i < k; ++i) {
            if (a[(i + shift) % k] != b[i]) {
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

/// Collect pure-indel sequences distinguishing pairs of candidate allele interiors.
/// For each pair `(a, b)` where one allele is strictly formed by inserting `diff` into the other
/// (matching common prefix and suffix cover the entire shorter allele), records `diff`.
vector<string> pure_allele_indel_diffs(const vector<string>& interiors) {
    vector<string> diffs;
    for (size_t a = 0; a < interiors.size(); ++a) {
        for (size_t b = a + 1; b < interiors.size(); ++b) {
            const string& s1 = interiors[a];
            const string& s2 = interiors[b];
            if (s1.size() == s2.size()) {
                continue;
            }
            const string& longer = s1.size() > s2.size() ? s1 : s2;
            const string& shorter = s1.size() > s2.size() ? s2 : s1;
            const size_t diff_len = longer.size() - shorter.size();
            size_t p = 0;
            while (p < shorter.size() && shorter[p] == longer[p]) {
                ++p;
            }
            size_t s = 0;
            while (p + s < shorter.size()
                   && shorter[shorter.size() - 1 - s] == longer[longer.size() - 1 - s]) {
                ++s;
            }
            if (p + s == shorter.size()) {
                string d = longer.substr(p, diff_len);
                if (std::find(diffs.begin(), diffs.end(), d) == diffs.end()) {
                    diffs.push_back(std::move(d));
                }
            }
        }
    }
    return diffs;
}

/// Return true if walking `handle` away from the snarl edge (`on_start` walks backward from
/// `site.start` tail; otherwise forward from `site.end` head) along any path in `graph`
/// yields at least `limit` consecutive periodic bases matching `indel_seq`.
bool edge_has_long_repeat(const HandleGraph& graph, handle_t handle, const string& indel_seq,
                          bool on_start, size_t limit, size_t initial_matched) {
    const size_t k = indel_seq.size();
    if (k == 0 || limit == 0) {
        return false;
    }
    if (initial_matched >= limit) {
        return true;
    }
    struct Frame {
        handle_t h;
        size_t matched;
        size_t hops;
    };
    vector<Frame> stack;
    stack.push_back({handle, initial_matched, 0});
    size_t visited = 0;
    static constexpr size_t MAX_HOPS = 8;
    static constexpr size_t MAX_VISITED = 24;
    while (!stack.empty() && visited < MAX_VISITED) {
        const Frame cur = stack.back();
        stack.pop_back();
        ++visited;
        string seq = graph.get_sequence(cur.h);
        size_t matched = cur.matched;
        bool mismatch = false;
        if (on_start) {
            for (size_t i = seq.size(); i > 0; --i) {
                const char b = (char)toupper((unsigned char)seq[i - 1]);
                if (b != indel_seq[k - 1 - (matched % k)]) {
                    mismatch = true;
                    break;
                }
                ++matched;
                if (matched >= limit) {
                    return true;
                }
            }
        } else {
            for (size_t i = 0; i < seq.size(); ++i) {
                const char b = (char)toupper((unsigned char)seq[i]);
                if (b != indel_seq[matched % k]) {
                    mismatch = true;
                    break;
                }
                ++matched;
                if (matched >= limit) {
                    return true;
                }
            }
        }
        if (!mismatch && cur.hops < MAX_HOPS) {
            graph.follow_edges(cur.h, on_start, [&](const handle_t& next) {
                if (stack.size() < MAX_VISITED) {
                    stack.push_back({next, matched, cur.hops + 1});
                }
                return true;
            });
        }
    }
    return false;
}

/// Return true if a pure boundary indel `indel_seq` (uppercase, non-empty) separated from the
/// snarl junction by `intervening` (uppercase) is a repeat-shifted copy of one of the site's
/// pure allele indel differences.
/// `on_start` is true for the tail of `site.start`, false for the head of `site.end`.
static bool boundary_indel_is_periodic(const string& indel_seq, const string& intervening,
                                       bool on_start) {
    const size_t k = indel_seq.size();
    if (k == 0) {
        return false;
    }
    // `intervening` must be a periodic repetition of `indel_seq` up to the snarl junction.
    if (on_start) {
        for (size_t i = 0; i < intervening.size(); ++i) {
            if (intervening[intervening.size() - 1 - i] != indel_seq[k - 1 - (i % k)]) {
                return false;
            }
        }
    } else {
        for (size_t i = 0; i < intervening.size(); ++i) {
            if (intervening[i] != indel_seq[i % k]) {
                return false;
            }
        }
    }
    return true;
}

bool boundary_indel_matches_site(const string& indel_seq, const string& intervening,
                                 bool on_start, const vector<string>& allele_diffs) {
    if (!boundary_indel_is_periodic(indel_seq, intervening, on_start)) {
        return false;
    }
    const size_t k = indel_seq.size();
    // Must match the length AND (up to cyclic rotation) sequence of a pure allele indel diff.
    for (const string& diff : allele_diffs) {
        if (diff.size() == k && is_cyclic_rotation(indel_seq, diff)) {
            return true;
        }
    }
    return false;
}

static size_t min_inward_repeat(const vector<string>& interiors, const string& indel_seq,
                                bool on_start) {
    const size_t k = indel_seq.size();
    if (k == 0 || interiors.empty()) {
        return 0;
    }
    size_t min_rep = numeric_limits<size_t>::max();
    for (const string& s : interiors) {
        size_t rep = 0;
        if (on_start) {
            for (size_t i = 0; i < s.size(); ++i) {
                const char b = (char)toupper((unsigned char)s[i]);
                if (b != indel_seq[i % k]) {
                    break;
                }
                ++rep;
            }
        } else {
            for (size_t i = 0; i < s.size(); ++i) {
                const char b = (char)toupper((unsigned char)s[s.size() - 1 - i]);
                if (b != indel_seq[k - 1 - (i % k)]) {
                    break;
                }
                ++rep;
            }
        }
        min_rep = std::min(min_rep, rep);
        if (min_rep == 0) {
            return 0;
        }
    }
    return min_rep == numeric_limits<size_t>::max() ? 0 : min_rep;
}

static void bump_flank_req(vector<size_t>& counts, size_t req) {
    if (req == 0) {
        return;
    }
    if (counts.size() <= req) {
        counts.resize(req + 1, 0);
    }
    ++counts[req];
}

void BoundaryFlankScanner::init(const HandleGraph& g, handle_t s, handle_t e,
                                const vector<string>& allele_interiors,
                                bool match_site_alleles, bool require_anchor,
                                bool check_inward_repeat) {
    graph = &g;
    start = s;
    end = e;
    interiors = &allele_interiors;
    require_site_allele_match = match_site_alleles;
    require_outer_anchor = require_anchor;
    count_inward_repeat = check_inward_repeat;
    start_req_counts.clear();
    end_req_counts.clear();
    if (require_site_allele_match) {
        allele_diffs = pure_allele_indel_diffs(allele_interiors);
        enabled = !allele_diffs.empty();
    } else {
        allele_diffs.clear();
        enabled = true;
    }
    if (enabled) {
        start_seq = g.get_sequence(s);
        upper_inplace(start_seq);
        end_seq = g.get_sequence(e);
        upper_inplace(end_seq);
        start_len = start_seq.size();
        end_len = end_seq.size();
    }
}

void BoundaryFlankScanner::observe_read(const Alignment& aln, const BoundaryReadStep& first,
                                        const BoundaryReadStep& last) {
    if (!active() || first.mapping == nullptr || last.mapping == nullptr) {
        return;
    }
    const string& rseq = aln.sequence();

    // Check tail of `site.start` (skip trailing pure insertions already handled by
    // `SnarlBounds::bases_between`).
    int64_t last_non_ins = first.mapping->edit_size() - 1;
    while (last_non_ins >= 0
           && first.mapping->edit((int)last_non_ins).from_length() == 0
           && first.mapping->edit((int)last_non_ins).to_length() > 0) {
        --last_non_ins;
    }
    size_t npos = (size_t)first.mapping->position().offset();
    size_t rpos = first.read_offset;
    size_t read_start_req = 0;
    for (int64_t i = 0; i <= last_non_ins; ++i) {
        const Edit& edit = first.mapping->edit((int)i);
        const size_t fl = (size_t)edit.from_length();
        const size_t tl = (size_t)edit.to_length();
        if ((fl == 0) != (tl == 0) && npos + fl <= start_len
            && (!require_outer_anchor || npos >= BOUNDARY_FLANK_PAD)) {
            const size_t dist = start_len - (npos + fl);
            if (dist <= MAX_EDGE_DIST) {
                const string indel_seq =
                    boundary_indel_seq(edit, rseq, start_seq, npos, rpos, fl, tl);
                if (!indel_seq.empty()) {
                    const string intervening = start_seq.substr(npos + fl, dist);
                    const size_t rep_limit =
                        indel_seq.size() == 1 ? 4 : std::max<size_t>(5, 2 * indel_seq.size() + 1);
                    const size_t inward =
                        count_inward_repeat ? min_inward_repeat(*interiors, indel_seq, true) : 0;
                    const bool matches = require_site_allele_match
                                             ? boundary_indel_matches_site(indel_seq, intervening,
                                                                           true, allele_diffs)
                                             : boundary_indel_is_periodic(indel_seq, intervening,
                                                                          true);
                    if (matches
                        && !edge_has_long_repeat(*graph, start, indel_seq, true, rep_limit,
                                                 inward)) {
                        read_start_req = std::max(
                            read_start_req,
                            std::min(start_len, (start_len - npos) + BOUNDARY_FLANK_PAD));
                    }
                }
            }
        }
        npos += fl;
        rpos += tl;
    }
    bump_flank_req(start_req_counts, read_start_req);

    // Check head of `site.end` (skip leading pure insertions already handled by
    // `SnarlBounds::bases_between`).
    npos = (size_t)last.mapping->position().offset();
    rpos = last.read_offset;
    bool past_leading_ins = (npos > 0);
    size_t read_end_req = 0;
    for (int64_t i = 0; i < last.mapping->edit_size(); ++i) {
        const Edit& edit = last.mapping->edit((int)i);
        const size_t fl = (size_t)edit.from_length();
        const size_t tl = (size_t)edit.to_length();
        if (!past_leading_ins && fl == 0 && tl > 0) {
            rpos += tl;
            continue;
        }
        past_leading_ins = true;
        if ((fl == 0) != (tl == 0) && npos <= MAX_EDGE_DIST && npos + fl <= end_len
            && (!require_outer_anchor || npos + fl + BOUNDARY_FLANK_PAD <= end_len)) {
            const string indel_seq =
                boundary_indel_seq(edit, rseq, end_seq, npos, rpos, fl, tl);
            if (!indel_seq.empty()) {
                const string intervening = end_seq.substr(0, npos);
                const size_t rep_limit =
                    indel_seq.size() == 1 ? 4 : std::max<size_t>(5, 2 * indel_seq.size() + 1);
                const size_t inward =
                    count_inward_repeat ? min_inward_repeat(*interiors, indel_seq, false) : 0;
                const bool matches = require_site_allele_match
                                         ? boundary_indel_matches_site(indel_seq, intervening,
                                                                       false, allele_diffs)
                                         : boundary_indel_is_periodic(indel_seq, intervening,
                                                                      false);
                if (matches
                    && !edge_has_long_repeat(*graph, end, indel_seq, false, rep_limit, inward)) {
                    read_end_req = std::max(
                        read_end_req,
                        std::min(end_len, npos + fl + BOUNDARY_FLANK_PAD));
                }
            }
        }
        npos += fl;
        rpos += tl;
    }
    bump_flank_req(end_req_counts, read_end_req);
}

size_t BoundaryFlankScanner::needed_start_flank(size_t min_support) const {
    return required_flank_support(start_req_counts, min_support);
}

size_t BoundaryFlankScanner::needed_end_flank(size_t min_support) const {
    return required_flank_support(end_req_counts, min_support);
}

bool slice_read_with_flanks(const Alignment& aln, const BoundaryReadStep& first,
                            const BoundaryReadStep& last,
                            size_t start_len, size_t need_start_flank, size_t need_end_flank,
                            size_t& out_from, size_t& out_to) {
    const string& seq = aln.sequence();
    if (need_start_flank == 0) {
        out_from = first.read_offset + first.read_length;
        for (int64_t i = first.mapping->edit_size() - 1; i >= 0; --i) {
            const Edit& ed = first.mapping->edit((int)i);
            if (ed.from_length() != 0 || ed.to_length() <= 0) {
                break;
            }
            out_from -= (size_t)ed.to_length();
        }
    } else {
        const size_t start_split = start_len - need_start_flank;
        size_t npos = (size_t)first.mapping->position().offset();
        size_t rpos = first.read_offset;
        if (npos > start_split) {
            return false;
        }
        bool found_split = false;
        for (int64_t i = 0; i < first.mapping->edit_size(); ++i) {
            const Edit& ed = first.mapping->edit((int)i);
            const size_t fl = (size_t)ed.from_length();
            const size_t tl = (size_t)ed.to_length();
            if (rpos + tl > seq.size()) {
                return false;
            }
            if (npos >= start_split) {
                out_from = rpos;
                found_split = true;
                break;
            }
            if (npos + fl <= start_split) {
                rpos += tl;
                npos += fl;
            } else if (fl == tl) {
                out_from = rpos + (start_split - npos);
                found_split = true;
                break;
            } else {
                return false;
            }
        }
        if (!found_split) {
            if (npos < start_split) {
                return false;
            }
            out_from = rpos;
        }
    }
    if (need_end_flank == 0) {
        out_to = last.read_offset;
        for (int64_t i = 0; i < last.mapping->edit_size(); ++i) {
            const Edit& ed = last.mapping->edit((int)i);
            if (ed.from_length() != 0 || ed.to_length() <= 0) {
                break;
            }
            out_to += (size_t)ed.to_length();
        }
    } else {
        size_t npos = (size_t)last.mapping->position().offset();
        size_t rpos = last.read_offset;
        if (npos > 0) {
            return false;
        }
        bool found_split = false;
        for (int64_t i = 0; i < last.mapping->edit_size(); ++i) {
            const Edit& ed = last.mapping->edit((int)i);
            const size_t fl = (size_t)ed.from_length();
            const size_t tl = (size_t)ed.to_length();
            if (rpos + tl > seq.size()) {
                return false;
            }
            if (npos < need_end_flank) {
                if (npos + fl <= need_end_flank) {
                    rpos += tl;
                    npos += fl;
                    continue;
                }
                if (fl == tl) {
                    out_to = rpos + (need_end_flank - npos);
                    found_split = true;
                    break;
                }
                return false;
            }
            if (npos == need_end_flank && fl == 0 && tl > 0) {
                rpos += tl;
                continue;
            }
            out_to = rpos;
            found_split = true;
            break;
        }
        if (!found_split) {
            if (npos < need_end_flank) {
                return false;
            }
            out_to = rpos;
        }
    }
    return out_from <= out_to && out_to <= seq.size();
}


bool GraphAlignedAlleleLikelihoodCalculator::SnarlBounds::spanned_by(
    const vector<GraphAlignedAlleleLikelihoodCalculator::ReadStep>& read_steps) const {
    if (read_steps.size() < 2 || read_steps.front().node_id != start
        || read_steps.front().backward != start_backward || read_steps.back().node_id != end
        || read_steps.back().backward != end_backward) {
        return false;
    }
    for (size_t i = 1; i < read_steps.size(); ++i) {
        const ReadStep& step = read_steps[i];
        if (step.read_offset != read_steps[i - 1].read_offset + read_steps[i - 1].read_length) {
            return false;
        }
        if (i + 1 < read_steps.size() && (step.node_id == start || step.node_id == end)) {
            return false;
        }
    }
    return true;
}

void GraphAlignedAlleleLikelihoodCalculator::SequenceAlleles::fill_unaligned(
    vector<double>& row) const {
    double fill = -numeric_limits<double>::infinity();
    if (aligned) {
        for (size_t a = 0; a < row.size(); ++a) {
            if (!is_sequence[a]) {
                fill = std::max(fill, row[a]);
            }
        }
    }
    for (size_t a = 0; a < row.size(); ++a) {
        if (is_sequence[a]) {
            row[a] = fill;
        }
    }
}

optional<GraphAlignedAlleleLikelihoodCalculator::SpannedBases>
GraphAlignedAlleleLikelihoodCalculator::spanned_bases(
    const Alignment& aln, const vector<GraphAlignedAlleleLikelihoodCalculator::ReadStep>& read_steps,
    const EditAlignmentScorer& read_scorer, int read_strand,
    size_t start_len, size_t start_flank, size_t end_flank) const {
    const ReadStep& first = read_steps.front();
    const ReadStep& last = read_steps.back();
    const string& seq = aln.sequence();
    const string& qual = aln.quality();
    double nats = 0.0;
    int32_t score = 0;
    size_t from = 0;
    size_t to = 0;
    size_t start_trim = 0;
    size_t end_trim = 0;

    auto score_edit_slice = [&](size_t rpos, size_t len, bool is_exact) {
        auto begin = seq.begin() + rpos;
        auto end = begin + len;
        auto qbegin = qual.empty() ? seq.begin() : qual.begin() + rpos;
        if (is_exact) {
            score += read_scorer.score_exact_match(begin, end, qbegin);
        } else {
            score += read_scorer.score_mismatch(begin, end, qbegin);
        }
    };

    auto score_edit = [&](const Edit& edit, size_t rpos, size_t from_len, size_t to_len) {
        if (from_len == to_len) {
            score_edit_slice(rpos, to_len, edit.sequence().empty());
        } else if (from_len > to_len) {
            score += read_scorer.score_gap(from_len - to_len);
        } else {
            score += read_scorer.score_gap(to_len - from_len);
            nats += params.insertion_gap_nats;
        }
    };

    if (start_flank == 0) {
        score += score_shared_node(aln, first, read_scorer, nats);
        from = first.read_offset + first.read_length;
        for (int64_t i = first.mapping->edit_size() - 1; i >= 0; --i) {
            const Edit& edit = first.mapping->edit(i);
            if (edit.from_length() != 0 || edit.to_length() <= 0) {
                break;
            }
            const size_t moved = (size_t)edit.to_length();
            score -= read_scorer.score_gap(moved);
            nats -= params.insertion_gap_nats;
            from -= moved;
        }
    } else {
        const size_t start_split = start_len - start_flank;
        size_t node_pos = (size_t)first.mapping->position().offset();
        size_t read_pos = first.read_offset;
        if (node_pos > start_split) {
            start_trim = node_pos - start_split;
            from = read_pos;
        } else {
            bool split_found = false;
            for (int64_t i = 0; i < first.mapping->edit_size(); ++i) {
                const Edit& edit = first.mapping->edit(i);
                const size_t to_len = (size_t)edit.to_length();
                const size_t from_len = (size_t)edit.from_length();
                if (read_pos + to_len > seq.size()) {
                    return std::nullopt;
                }
                if (node_pos >= start_split) {
                    from = read_pos;
                    split_found = true;
                    break;
                }
                if (node_pos + from_len <= start_split) {
                    score_edit(edit, read_pos, from_len, to_len);
                    read_pos += to_len;
                    node_pos += from_len;
                } else if (from_len == to_len) {
                    const size_t head_len = start_split - node_pos;
                    score_edit_slice(read_pos, head_len, edit.sequence().empty());
                    from = read_pos + head_len;
                    split_found = true;
                    break;
                } else {
                    return std::nullopt;
                }
            }
            if (!split_found) {
                from = read_pos;
            }
        }
    }

    if (end_flank == 0) {
        score += score_shared_node(aln, last, read_scorer, nats);
        to = last.read_offset;
        for (int64_t i = 0; i < last.mapping->edit_size(); ++i) {
            const Edit& edit = last.mapping->edit(i);
            if (edit.from_length() != 0 || edit.to_length() <= 0) {
                break;
            }
            const size_t moved = (size_t)edit.to_length();
            score -= read_scorer.score_gap(moved);
            nats -= params.insertion_gap_nats;
            to += moved;
        }
    } else {
        size_t node_pos = (size_t)last.mapping->position().offset();
        size_t read_pos = last.read_offset;
        if (node_pos > 0) {
            return std::nullopt;
        }
        bool split_found = false;
        for (int64_t i = 0; i < last.mapping->edit_size(); ++i) {
            const Edit& edit = last.mapping->edit(i);
            const size_t to_len = (size_t)edit.to_length();
            const size_t from_len = (size_t)edit.from_length();
            if (read_pos + to_len > seq.size()) {
                return std::nullopt;
            }
            if (!split_found) {
                if (node_pos < end_flank) {
                    if (node_pos + from_len <= end_flank) {
                        read_pos += to_len;
                        node_pos += from_len;
                        continue;
                    }
                    if (from_len == to_len) {
                        const size_t flank_len = end_flank - node_pos;
                        to = read_pos + flank_len;
                        score_edit_slice(read_pos + flank_len, to_len - flank_len,
                                         edit.sequence().empty());
                        split_found = true;
                        read_pos += to_len;
                        node_pos += from_len;
                        continue;
                    }
                    return std::nullopt;
                }
                if (node_pos == end_flank && from_len == 0 && to_len > 0) {
                    read_pos += to_len;
                    continue;
                }
                to = read_pos;
                split_found = true;
            }
            score_edit(edit, read_pos, from_len, to_len);
            read_pos += to_len;
            node_pos += from_len;
        }
        if (!split_found) {
            to = read_pos;
            if (node_pos < end_flank) {
                end_trim = end_flank - node_pos;
            }
        }
    }

    if (to < from || to > seq.size()) {
        return std::nullopt;
    }
    if (to - from > params.sequence_allele_max_bases) {
        count_limit(Limit::seq_span_bases, 0, to - from, params.sequence_allele_max_bases);
        return std::nullopt;
    }
    SpannedBases spanned{seq.substr(from, to - from),
                         read_scorer.get_log_base() * (double)score + nats, read_strand,
                         start_trim, end_trim};
    for (char& b : spanned.bases) {
        b = (char)toupper((unsigned char)b);
    }
    return spanned;
}

bool GraphAlignedAlleleLikelihoodCalculator::score_spanned(const SpannedBases& spanned,
                                                           const SequenceAlleles& sequences,
                                                           vector<double>& row) const {
    // The alleles in order of how near their length is to the read's, which the read is
    // likeliest to fit best. Each after the first is aligned only as far as it can score within
    // `SEQUENCE_ALLELE_MARGIN` nats of the best so far: below that, its entry of the matrix,
    // e^(score - best), is 0 as a float, and it is stored as 0.
    const bool trimmed = spanned.start_trim > 0 || spanned.end_trim > 0;
    vector<size_t> order(row.size());
    std::iota(order.begin(), order.end(), 0);
    std::ranges::stable_sort(order, {}, [&](size_t a) {
        const size_t raw_len = sequences.interiors[a].size();
        const size_t trim_total = spanned.start_trim + spanned.end_trim;
        const size_t length = trimmed && raw_len >= trim_total ? raw_len - trim_total : raw_len;
        return length > spanned.bases.size() ? length - spanned.bases.size()
                                             : spanned.bases.size() - length;
    });
    string trimmed_allele;
    string eff_before;
    string eff_after;
    const bool use_hp = params.hp_model != nullptr;
    if (trimmed) {
        size_t max_len = 0;
        for (const size_t a : order) {
            max_len = std::max(max_len, sequences.interiors[a].size());
        }
        const size_t trim_total = spanned.start_trim + spanned.end_trim;
        if (max_len > trim_total) {
            trimmed_allele.reserve(max_len - trim_total);
        }
    }
    if (use_hp && trimmed) {
        build_effective_flanks(sequences.before_flank, sequences.after_flank,
                               sequences.interiors[0], spanned.start_trim, spanned.end_trim,
                               eff_before, eff_after);
    }
    vector<double> aligned(row.size());
    double best = -numeric_limits<double>::infinity();
    for (const size_t a : order) {
        const string& raw = sequences.interiors[a];
        const string* target = &raw;
        if (trimmed) {
            const size_t trim_total = spanned.start_trim + spanned.end_trim;
            if (raw.size() < trim_total) {
                return false;
            }
            trimmed_allele.assign(raw, spanned.start_trim, raw.size() - trim_total);
            target = &trimmed_allele;
        }
        const optional<double> interior = sequence_nats(
            spanned.bases, *target,
            std::isfinite(best) ? optional<double>(best - SEQUENCE_ALLELE_MARGIN - spanned.boundary)
                                : std::nullopt,
            use_hp ? (trimmed ? &eff_before : &sequences.before_flank) : nullptr,
            use_hp ? (trimmed ? &eff_after : &sequences.after_flank) : nullptr,
            spanned.read_strand);
        if (!interior) {
            return false;
        }
        aligned[a] = spanned.boundary + *interior;
        best = std::max(best, aligned[a]);
    }
    row = std::move(aligned);
    return true;
}

optional<double> GraphAlignedAlleleLikelihoodCalculator::sequence_nats(
    const string& bases, const string& sequence, optional<double> at_least,
    const string* before_flank, const string* after_flank, int read_strand) const {
    const bool use_hp = (params.hp_model != nullptr && before_flank != nullptr
                         && after_flank != nullptr);
    StringAlignerParams aligner = sequence_aligner(plain_scorer);
    if (bases == sequence) {
        double nats =
            plain_scorer.get_log_base() * (double)plain_scorer.match * (double)bases.size();
        if (use_hp) {
            nats += hp_alignment_nats_delta(sequence, bases, {}, *before_flank, *after_flank,
                                            read_strand, *params.hp_model,
                                            plain_scorer.get_log_base(), plain_scorer.match,
                                            aligner, params.insertion_gap_nats);
        }
        return nats;
    }
    // Each unit of cost takes this much from the score at least: an insertion gap gives back
    // `insertion_gap_nats`, and costs what a gap of one base does or more.
    const size_t apart = bases.size() > sequence.size() ? bases.size() - sequence.size()
                                                        : sequence.size() - bases.size();
    const bool relax_prune = use_hp && apart <= 50;
    const double per_cost = 0.5 * plain_scorer.get_log_base()
                            - std::max(params.insertion_gap_nats, 0.0)
                                  / (double)aligner.gap_cost(1);
    if (at_least && per_cost > 0.0 && !relax_prune) {
        const double matched = 0.5 * plain_scorer.get_log_base() * (double)plain_scorer.match
                               * (double)(sequence.size() + bases.size());
        aligner.max_cost = (int64_t)std::ceil(std::max(matched - *at_least, 0.0) / per_cost);
        // Every alignment has a gap of the bases one of the two has more than the other.
        if (aligner.gap_cost(apart) > aligner.max_cost) {
            return -numeric_limits<double>::infinity();
        }
    }
    // The cost of the alignment, and its gaps of read bases: runs of bases the read has and
    // the sequence lacks.
    optional<StringAlignment> alignment = align_global(sequence, bases, aligner);
    if (!alignment) {
        return aligner.max_cost < 0 ? std::nullopt
                                    : optional<double>(-numeric_limits<double>::infinity());
    }
    // The gaps are counted with each as far left as it goes, where gaps that touch are one, so
    // that the count is the same whichever alignment of the least cost was found.
    left_align_gaps(sequence, bases, alignment->runs);
    const int64_t cost = alignment->cost;
    const size_t gaps = (size_t)std::ranges::count(alignment->runs, AlignmentOp::Insertion,
                                                   &AlignmentRun::op);
    const double interior = 0.5 * ((double)plain_scorer.match
                                       * (double)(sequence.size() + bases.size())
                                   - (double)cost);
    double nats =
        plain_scorer.get_log_base() * interior + params.insertion_gap_nats * (double)gaps;
    if (use_hp) {
        nats += hp_alignment_nats_delta(sequence, bases, alignment->runs, *before_flank,
                                        *after_flank, read_strand, *params.hp_model,
                                        plain_scorer.get_log_base(), plain_scorer.match, aligner,
                                        params.insertion_gap_nats);
    }
    return nats;
}

}

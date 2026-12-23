#include <algorithm>
#include <cctype>

#include "edit_site_placer.hpp"
#include "limit_counts.hpp"
#include "../src/utility.hpp"

namespace vg::multipass {

/// Make the outcome of a candidate, saying where it was placed, or why it was not.
EditOutcome unplaced_outcome(const EditCandidate& c, const string& why) {
    EditOutcome outcome;
    outcome.kind = c.kind;
    outcome.placed = why;
    return outcome;
}

static bool hp_indel_touches_branch(const HandleGraph& graph, const EditCandidate& c);
static bool str_indel_touches_branch(const HandleGraph& graph, const EditCandidate& c);

/// Merge 2+ admitted indels anchored at the same `(node, offset)` into a single multi-allelic
/// 'M' candidate whose `sequence` starts at the anchor base. Returns false if walks are
/// incompatible, a member touches a branching repeat snarl, or fewer than 2 distinct ALTs remain.
static bool merge_anchor_indels(const HandleGraph& graph, const vector<EditCandidate>& indels,
                                EditCandidate& out) {
    if (indels.size() < 2) {
        return false;
    }
    const nid_t node = indels.front().node;
    const uint32_t offset = indels.front().offset;
    const vector<nid_t>* longest_walk = &indels.front().walk;
    size_t max_del = 0;
    for (const EditCandidate& c : indels) {
        if (!c.is_indel() || c.node != node || c.offset != offset || c.walk.empty()
            || c.walk.front() != node) {
            return false;
        }
        if (hp_indel_touches_branch(graph, c) || str_indel_touches_branch(graph, c)) {
            return false;
        }
        if (c.walk.size() > longest_walk->size()) {
            longest_walk = &c.walk;
        }
        if (c.kind == 'D') {
            max_del = std::max(max_del, c.sequence.size());
        }
    }
    for (const EditCandidate& c : indels) {
        if (!std::equal(c.walk.begin(), c.walk.end(), longest_walk->begin())) {
            return false;
        }
    }
    string walk_seq;
    for (nid_t id : *longest_walk) {
        if (!graph.has_node(id)) {
            return false;
        }
        walk_seq += graph.get_sequence(graph.get_handle(id));
    }
    for (char& ch : walk_seq) {
        ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
    }
    const size_t span = max_del + 1;
    if ((size_t)offset + span > walk_seq.size()) {
        return false;
    }
    const string ref_seq = walk_seq.substr(offset, span);
    const char anchor = ref_seq[0];
    vector<string> alts;
    alts.reserve(indels.size());
    uint32_t alt_sum = 0;
    uint32_t ref_min = indels.front().ref_fragments;
    uint32_t total_max = 0;
    uint32_t disc_max = 0;
    uint32_t max_hp = 0;
    double mapq_sum = 0.0;
    for (const EditCandidate& c : indels) {
        string seq_up = c.sequence;
        for (char& ch : seq_up) {
            ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        }
        string alt;
        if (c.kind == 'I') {
            alt = string(1, anchor) + seq_up + ref_seq.substr(1);
        } else {
            if (seq_up.size() > max_del) {
                return false;
            }
            alt = string(1, anchor) + ref_seq.substr(1 + seq_up.size());
        }
        if (alt != ref_seq && std::find(alts.begin(), alts.end(), alt) == alts.end()) {
            alts.push_back(std::move(alt));
        }
        alt_sum += c.alt_fragments;
        ref_min = std::min(ref_min, c.ref_fragments);
        total_max = std::max(total_max, c.alt_fragments + c.ref_fragments + c.other_fragments);
        disc_max = std::max(disc_max, c.discordant_fragments);
        max_hp = std::max(max_hp, c.homopolymer);
        mapq_sum += (double)c.mean_alt_mapq * (double)c.alt_fragments;
    }
    if (alts.size() < 2) {
        return false;
    }
    out = EditCandidate{};
    out.node = node;
    out.offset = offset;
    out.ref = anchor;
    out.alt = 0;
    out.kind = 'M';
    out.sequence = ref_seq;
    out.alts = std::move(alts);
    out.walk = *longest_walk;
    out.span = static_cast<uint32_t>(span);
    out.homopolymer = max_hp;
    out.alt_fragments = alt_sum;
    out.ref_fragments = ref_min;
    out.other_fragments = total_max > alt_sum + ref_min ? total_max - alt_sum - ref_min : 0;
    out.discordant_fragments = disc_max;
    out.mean_alt_mapq = alt_sum == 0 ? 0.0f : static_cast<float>(mapq_sum / (double)alt_sum);
    return true;
}

vector<EditCandidate> EditSitePlacer::admitted(const vector<EditCandidate>& candidates) const {
    // The candidates of each base, substitutions and indels separately, are consecutive.
    // On ONT (suppress_branch_hp_edits == false), keep one candidate per (node, offset, is_indel).
    // On HiFi (--hp-model, suppress_branch_hp_edits == true), merge the top 2 admitted indels at
    // the same anchor into a multi-allelic 'M' candidate so compound hets (1|2) are preserved.
    vector<EditCandidate> chosen;
    size_t i = 0;
    while (i < candidates.size()) {
        if (!bar.admits(candidates[i])) {
            ++i;
            continue;
        }
        const nid_t node = candidates[i].node;
        const uint32_t offset = candidates[i].offset;
        const bool is_indel = candidates[i].is_indel();
        vector<EditCandidate> group;
        group.push_back(candidates[i]);
        size_t j = i + 1;
        while (j < candidates.size() && candidates[j].node == node
               && candidates[j].offset == offset && candidates[j].is_indel() == is_indel) {
            if (bar.admits(candidates[j])) {
                group.push_back(candidates[j]);
            }
            ++j;
        }
        i = j;
        if (is_indel && parts.suppress_branch_hp_edits && parts.graph != nullptr
            && group.size() >= 2) {
            std::stable_sort(group.begin(), group.end(),
                             [](const EditCandidate& a, const EditCandidate& b) {
                                 if (a.alt_fragments != b.alt_fragments) {
                                     return a.alt_fragments > b.alt_fragments;
                                 }
                                 if (a.fraction() != b.fraction()) {
                                     return a.fraction() > b.fraction();
                                 }
                                 if (a.kind != b.kind) {
                                     return a.kind < b.kind;
                                 }
                                 return a.sequence < b.sequence;
                             });
            // On HiFi, keep up to 6 admitted indels when all members are pure homopolymer indels
            // of the same base so long-HP stutter does not evict the true length mode.
            size_t max_merged = 2;
            if (bar.indel_min_qual > 0.0 && group.size() > 2) {
                char hp_base = 0;
                bool all_pure_hp = true;
                for (const EditCandidate& c : group) {
                    if (c.sequence.empty()) {
                        all_pure_hp = false;
                        break;
                    }
                    const char bc = static_cast<char>(
                        std::toupper(static_cast<unsigned char>(c.sequence[0])));
                    if (bc != 'A' && bc != 'C' && bc != 'G' && bc != 'T') {
                        all_pure_hp = false;
                        break;
                    }
                    if (hp_base == 0) {
                        hp_base = bc;
                    } else if (bc != hp_base) {
                        all_pure_hp = false;
                        break;
                    }
                    for (char ch : c.sequence) {
                        if (static_cast<char>(std::toupper(static_cast<unsigned char>(ch)))
                            != bc) {
                            all_pure_hp = false;
                            break;
                        }
                    }
                    if (!all_pure_hp) {
                        break;
                    }
                }
                if (all_pure_hp) {
                    max_merged = 6;
                }
            }
            if (group.size() > max_merged) {
                group.resize(max_merged);
            }
            EditCandidate merged;
            if (merge_anchor_indels(*parts.graph, group, merged)) {
                chosen.push_back(std::move(merged));
            } else {
                chosen.push_back(std::move(group.front()));
            }
            continue;
        }
        EditCandidate best = std::move(group.front());
        for (size_t k = 1; k < group.size(); ++k) {
            if (group[k].alt_fragments > best.alt_fragments) {
                best = std::move(group[k]);
            }
        }
        chosen.push_back(std::move(best));
    }
    return chosen;
}

/// Get the ALTs of an edit candidate, along the forward strand of its node.
static vector<string> alts_of(const EditCandidate& c) {
    switch (c.kind) {
    case 'M':
        return c.alts;
    case 'S':
        return {string(1, c.alt)};
    case 'I':
        return {c.sequence};
    default:
        return {""};
    }
}


/// Return whether `c` is a pure homopolymer indel whose tract reaches a graph branch continuing
/// the same homopolymer base (so a neighboring panel snarl already spans the full run).
static bool hp_indel_touches_branch(const HandleGraph& graph, const EditCandidate& c) {
    if (!c.is_indel() || c.sequence.empty() || c.walk.empty()) {
        return false;
    }
    if (c.homopolymer != 0 && c.homopolymer < 2) {
        return false;
    }
    const char bc = static_cast<char>(std::toupper(static_cast<unsigned char>(c.sequence[0])));
    if (bc != 'A' && bc != 'C' && bc != 'G' && bc != 'T') {
        return false;
    }
    for (char ch : c.sequence) {
        if (static_cast<char>(std::toupper(static_cast<unsigned char>(ch))) != bc) {
            return false;
        }
    }
    const handle_t front_h = graph.get_handle(c.walk.front());
    if (c.offset >= graph.get_length(front_h)) {
        return false;
    }
    const auto is_bc = [bc](char ch) {
        return static_cast<char>(std::toupper(static_cast<unsigned char>(ch))) == bc;
    };
    const auto seq_starts_bc = [&](handle_t h) {
        const string s = graph.get_sequence(h);
        return !s.empty() && is_bc(s.front());
    };
    const auto seq_ends_bc = [&](handle_t h) {
        const string s = graph.get_sequence(h);
        return !s.empty() && is_bc(s.back());
    };
    const auto all_bc = [&](const string& s) {
        return !s.empty() && std::all_of(s.begin(), s.end(), is_bc);
    };
    const auto has_out_hp_branch = [&](handle_t u) {
        if (graph.get_degree(u, false) <= 1) {
            return false;
        }
        size_t bc_branches = 0;
        graph.follow_edges(u, false, [&](const handle_t& nxt) {
            if (seq_starts_bc(nxt)) {
                ++bc_branches;
            }
            return true;
        });
        return bc_branches >= 2;
    };
    const auto has_in_hp_branch = [&](handle_t v) {
        if (graph.get_degree(v, true) <= 1) {
            return false;
        }
        size_t bc_in = 0;
        bool has_skip_bc = false;
        graph.follow_edges(v, true, [&](const handle_t& prv) {
            if (seq_ends_bc(prv)) {
                ++bc_in;
            } else if (graph.get_degree(prv, false) > 1) {
                graph.follow_edges(prv, false, [&](const handle_t& alt) {
                    if (alt != v && seq_starts_bc(alt)) {
                        has_skip_bc = true;
                        return false;
                    }
                    return true;
                });
            }
            return true;
        });
        return bc_in >= 2 || (bc_in >= 1 && has_skip_bc);
    };

    string walk_seq;
    vector<int64_t> node_end;
    node_end.reserve(c.walk.size());
    for (nid_t nid : c.walk) {
        walk_seq += graph.get_sequence(graph.get_handle(nid));
        node_end.push_back(static_cast<int64_t>(walk_seq.size()));
    }

    int64_t l = static_cast<int64_t>(c.offset);
    while (l >= 0 && is_bc(walk_seq[l])) {
        --l;
    }
    int64_t r = static_cast<int64_t>(c.offset) + 1
                + (c.kind == 'D' ? static_cast<int64_t>(c.sequence.size()) : 0);
    while (r < static_cast<int64_t>(walk_seq.size()) && is_bc(walk_seq[r])) {
        ++r;
    }
    if (c.homopolymer == 0 && (r - (l + 1)) < 2) {
        return false;
    }

    // Check internal node boundaries inside `c.walk` overlapped by the `bc` tract `[l + 1, r]`.
    for (size_t k = 0; k + 1 < c.walk.size(); ++k) {
        if (l + 1 <= node_end[k] && node_end[k] <= r) {
            const handle_t u = graph.get_handle(c.walk[k]);
            const handle_t v = graph.get_handle(c.walk[k + 1]);
            if (has_out_hp_branch(u) || has_in_hp_branch(v)) {
                return true;
            }
        }
    }

    static constexpr size_t kMaxLinearHops = 16;

    // Walk forward if the run reached the right end of `c.walk.back()`.
    if (r == static_cast<int64_t>(walk_seq.size())) {
        handle_t cur = graph.get_handle(c.walk.back());
        for (size_t hop = 0; hop < kMaxLinearHops; ++hop) {
            const size_t out_deg = graph.get_degree(cur, false);
            if (out_deg == 0) {
                break;
            }
            if (out_deg > 1) {
                if (has_out_hp_branch(cur)) {
                    return true;
                }
                break;
            }
            handle_t nxt;
            graph.follow_edges(cur, false, [&](const handle_t& h) {
                nxt = h;
                return false;
            });
            if (graph.get_degree(nxt, true) > 1) {
                if (seq_starts_bc(nxt) && has_in_hp_branch(nxt)) {
                    return true;
                }
                break;
            }
            if (!all_bc(graph.get_sequence(nxt))) {
                break;
            }
            cur = nxt;
        }
    }

    // Walk backward if the run reached the left end of `c.walk.front()`.
    if (l < 0) {
        handle_t cur = graph.get_handle(c.walk.front());
        for (size_t hop = 0; hop < kMaxLinearHops; ++hop) {
            const size_t in_deg = graph.get_degree(cur, true);
            if (in_deg == 0) {
                break;
            }
            if (in_deg > 1) {
                if (has_in_hp_branch(cur)) {
                    return true;
                }
                break;
            }
            handle_t prv;
            graph.follow_edges(cur, true, [&](const handle_t& h) {
                prv = h;
                return false;
            });
            if (graph.get_degree(prv, false) > 1) {
                if (has_out_hp_branch(prv)) {
                    return true;
                }
                break;
            }
            if (!all_bc(graph.get_sequence(prv))) {
                break;
            }
            cur = prv;
        }
    }
    return false;
}

/// Return the smallest primitive repeat period in [2, 6] if `seq` is a pure tandem repeat of
/// a motif of that length (all A/C/G/T, case-insensitive), or 0 otherwise.
static size_t primitive_str_period(const string& seq) {
    if (seq.size() < 2) {
        return 0;
    }
    for (char ch : seq) {
        const char u = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        if (u != 'A' && u != 'C' && u != 'G' && u != 'T') {
            return 0;
        }
    }
    // Exclude pure homopolymers (period 1); those are handled by `hp_indel_touches_branch`.
    bool all_same = true;
    const char f = static_cast<char>(std::toupper(static_cast<unsigned char>(seq[0])));
    for (size_t i = 1; i < seq.size(); ++i) {
        if (static_cast<char>(std::toupper(static_cast<unsigned char>(seq[i]))) != f) {
            all_same = false;
            break;
        }
    }
    if (all_same) {
        return 0;
    }
    const size_t max_p = std::min<size_t>(6, seq.size());
    for (size_t p = 2; p <= max_p; ++p) {
        if (seq.size() % p != 0) {
            continue;
        }
        bool ok = true;
        for (size_t i = p; i < seq.size(); ++i) {
            const char a = static_cast<char>(std::toupper(static_cast<unsigned char>(seq[i])));
            const char b = static_cast<char>(std::toupper(static_cast<unsigned char>(seq[i % p])));
            if (a != b) {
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

/// Return whether `c` is a pure STR indel (primitive motif length 2..6) whose repeat tract
/// straddles a node boundary into a branching repeat snarl continuing the same cyclic motif.
static bool str_indel_touches_branch(const HandleGraph& graph, const EditCandidate& c) {
    if (!c.is_indel() || c.sequence.empty() || c.walk.empty()) {
        return false;
    }
    const size_t p = primitive_str_period(c.sequence);
    if (p == 0) {
        return false;
    }
    string motif;
    motif.reserve(p);
    for (size_t i = 0; i < p; ++i) {
        motif.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c.sequence[i]))));
    }
    const handle_t front_h = graph.get_handle(c.walk.front());
    if (c.offset >= graph.get_length(front_h)) {
        return false;
    }
    const auto upper = [](char ch) {
        return static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
    };
    const auto prefix_matches = [&](const string& s, size_t phase) {
        if (s.empty()) {
            return false;
        }
        const size_t k = std::min(p, s.size());
        for (size_t i = 0; i < k; ++i) {
            if (upper(s[i]) != motif[(phase + i) % p]) {
                return false;
            }
        }
        return true;
    };
    const auto suffix_matches = [&](const string& s, size_t end_phase) {
        if (s.empty()) {
            return false;
        }
        const size_t k = std::min(p, s.size());
        for (size_t i = 0; i < k; ++i) {
            const size_t m_idx = (end_phase + p - 1 - i) % p;
            if (upper(s[s.size() - 1 - i]) != motif[m_idx]) {
                return false;
            }
        }
        return true;
    };
    const auto all_motif_fwd = [&](const string& s, size_t phase) {
        if (s.empty()) {
            return false;
        }
        for (size_t i = 0; i < s.size(); ++i) {
            if (upper(s[i]) != motif[(phase + i) % p]) {
                return false;
            }
        }
        return true;
    };
    const auto all_motif_bwd = [&](const string& s, size_t end_phase) {
        if (s.empty()) {
            return false;
        }
        for (size_t i = 0; i < s.size(); ++i) {
            const size_t m_idx = (end_phase + p - 1 - i) % p;
            if (upper(s[s.size() - 1 - i]) != motif[m_idx]) {
                return false;
            }
        }
        return true;
    };
    const auto has_out_str_branch = [&](handle_t u, size_t phase_after_u) {
        if (graph.get_degree(u, false) <= 1) {
            return false;
        }
        size_t matching = 0;
        bool has_multi_base = false;
        graph.follow_edges(u, false, [&](const handle_t& nxt) {
            const string ns = graph.get_sequence(nxt);
            if (prefix_matches(ns, phase_after_u)) {
                ++matching;
                if (ns.size() >= 2) {
                    has_multi_base = true;
                }
            }
            return true;
        });
        return matching >= 2 && has_multi_base;
    };
    const auto has_in_str_branch = [&](handle_t v, size_t phase_before_v) {
        if (graph.get_degree(v, true) <= 1) {
            return false;
        }
        size_t in_match = 0;
        bool has_skip_match = false;
        bool has_multi_base = false;
        graph.follow_edges(v, true, [&](const handle_t& prv) {
            const string ps = graph.get_sequence(prv);
            if (suffix_matches(ps, phase_before_v)) {
                ++in_match;
                if (ps.size() >= 2) {
                    has_multi_base = true;
                }
            } else if (graph.get_degree(prv, false) > 1) {
                graph.follow_edges(prv, false, [&](const handle_t& alt) {
                    if (alt != v) {
                        const string as = graph.get_sequence(alt);
                        if (prefix_matches(as, phase_before_v)) {
                            has_skip_match = true;
                            if (as.size() >= 2) {
                                has_multi_base = true;
                            }
                            return false;
                        }
                    }
                    return true;
                });
            }
            return true;
        });
        return has_multi_base && (in_match >= 2 || (in_match >= 1 && has_skip_match));
    };

    string walk_seq;
    vector<int64_t> node_end;
    node_end.reserve(c.walk.size());
    for (nid_t nid : c.walk) {
        walk_seq += graph.get_sequence(graph.get_handle(nid));
        node_end.push_back(static_cast<int64_t>(walk_seq.size()));
    }

    // For deletions, `c.sequence` sits at walk_seq[offset + 1 .. offset + seq.size()].
    // For insertions, `c.sequence` is inserted after `offset` (so phase 0 begins at offset + 1).
    const int64_t phase_origin = static_cast<int64_t>(c.offset) + 1;
    const auto phase_at = [&](int64_t pos) -> size_t {
        const int64_t diff = (pos - phase_origin) % static_cast<int64_t>(p);
        return static_cast<size_t>(diff < 0 ? diff + static_cast<int64_t>(p) : diff);
    };

    int64_t l = static_cast<int64_t>(c.offset);
    while (l >= 0 && upper(walk_seq[l]) == motif[phase_at(l)]) {
        --l;
    }
    int64_t r = static_cast<int64_t>(c.offset) + 1
                + (c.kind == 'D' ? static_cast<int64_t>(c.sequence.size()) : 0);
    while (r < static_cast<int64_t>(walk_seq.size()) && upper(walk_seq[r]) == motif[phase_at(r)]) {
        ++r;
    }

    // Check internal node boundaries inside `c.walk` overlapped by the repeat tract `[l + 1, r]`.
    for (size_t k = 0; k + 1 < c.walk.size(); ++k) {
        if (l + 1 <= node_end[k] && node_end[k] <= r) {
            const size_t boundary_phase = phase_at(node_end[k]);
            const handle_t u = graph.get_handle(c.walk[k]);
            const handle_t v = graph.get_handle(c.walk[k + 1]);
            if (has_out_str_branch(u, boundary_phase) || has_in_str_branch(v, boundary_phase)) {
                return true;
            }
        }
    }

    static constexpr size_t kMaxLinearHops = 16;

    // Walk forward if the repeat tract reached the right end of `c.walk.back()`.
    if (r == static_cast<int64_t>(walk_seq.size())) {
        handle_t cur = graph.get_handle(c.walk.back());
        size_t phase = phase_at(static_cast<int64_t>(walk_seq.size()));
        for (size_t hop = 0; hop < kMaxLinearHops; ++hop) {
            const size_t out_deg = graph.get_degree(cur, false);
            if (out_deg == 0) {
                break;
            }
            if (out_deg > 1) {
                if (has_out_str_branch(cur, phase)) {
                    return true;
                }
                break;
            }
            handle_t nxt;
            graph.follow_edges(cur, false, [&](const handle_t& h) {
                nxt = h;
                return false;
            });
            const string ns = graph.get_sequence(nxt);
            if (graph.get_degree(nxt, true) > 1) {
                if (prefix_matches(ns, phase) && has_in_str_branch(nxt, phase)) {
                    return true;
                }
                break;
            }
            if (!all_motif_fwd(ns, phase)) {
                break;
            }
            phase = (phase + ns.size()) % p;
            cur = nxt;
        }
    }

    // Walk backward if the repeat tract reached the left end of `c.walk.front()`.
    if (l < 0) {
        handle_t cur = graph.get_handle(c.walk.front());
        size_t phase = phase_at(0);
        for (size_t hop = 0; hop < kMaxLinearHops; ++hop) {
            const size_t in_deg = graph.get_degree(cur, true);
            if (in_deg == 0) {
                break;
            }
            if (in_deg > 1) {
                if (has_in_str_branch(cur, phase)) {
                    return true;
                }
                break;
            }
            handle_t prv;
            graph.follow_edges(cur, true, [&](const handle_t& h) {
                prv = h;
                return false;
            });
            if (graph.get_degree(prv, false) > 1) {
                if (has_out_str_branch(prv, phase)) {
                    return true;
                }
                break;
            }
            const string ps = graph.get_sequence(prv);
            if (!all_motif_bwd(ps, phase)) {
                break;
            }
            phase = (phase + p - (ps.size() % p)) % p;
            cur = prv;
        }
    }
    return false;
}

/// Count the bases that each ALT of an edit candidate replaces.
static size_t replaced_length(const EditCandidate& c) {
    switch (c.kind) {
    case 'M':
        return c.span;
    case 'S':
        return 1;
    case 'D':
        return c.sequence.size();
    default:
        return 0;
    }
}

bool EditSitePlacer::walk_in_one_site(const EditCandidate& c, const NodePlacement& where) const {
    const net_handle_t holder = parts.sites->canonical(where.site);
    for (nid_t id : c.walk) {
        if (parts.sites->canonical(parts.descent_policy->placement_of(id).site) != holder) {
            return false;
        }
    }
    return true;
}

bool EditSitePlacer::reference_reads_whole_walk(const EditCandidate& c) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    size_t on_reference = 0;
    // The position the next node must have on the reference, or -1 if the last node was not on
    // it.
    int64_t expected = -1;
    for (nid_t id : c.walk) {
        const handle_t h = graph.get_handle(id);
        size_t steps = 0;
        // The position of the node on the reference, or -2 if the reference reads it backward.
        int64_t position = -1;
        graph.for_each_step_on_handle(h, [&](const step_handle_t& step) {
            const path_handle_t path = graph.get_path_handle_of_step(step);
            if (parts.ref_paths->contains(graph.get_path_name(path))) {
                ++steps;
                position = graph.get_is_reverse(graph.get_handle_of_step(step))
                               ? -2
                               : (int64_t)graph.get_position_of_step(step);
            }
        });
        if (steps > 1 || position == -2 || (expected >= 0 && steps == 1 && position != expected)) {
            return false;
        }
        on_reference += steps;
        expected = steps == 1 ? position + (int64_t)graph.get_length(h) : -1;
    }
    return on_reference == 0 || on_reference == c.walk.size();
}

net_handle_t EditSitePlacer::add_edit(const EditSite& site) const {
    const Traversal& walk = site.alleles.walks.front();
    // The site runs from its first base to the end of its walk.
    return parts.sites->add_edit(walk.front(), site.start_offset, walk.back(),
                                 parts.graph->get_length(walk.back()));
}

bool EditSitePlacer::edit_site_of(const EditCandidate& c, handle_t read_as,
                                 const NodePlacement& where, EditSite& out) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    vector<string> alts = alts_of(c);
    const size_t length = replaced_length(c);
    if (c.kind == 'S' || (c.kind == 'M' && c.walk.size() == 1)) {
        // The edit lies inside one node. Read it as `read_as` reads the node.
        const bool backward = graph.get_is_reverse(read_as);
        for (string& alt : alts) {
            alt = backward ? reverse_complement(alt) : alt;
        }
        out = edit_site(graph, {read_as}, backward ? c.offset + length - 1 : c.offset,
                        backward ? graph.get_length(read_as) - c.offset - length : c.offset, length,
                        alts);
        return true;
    }
    if (graph.get_is_reverse(read_as)) {
        return false;
    }
    // The record is spelled along the walk, and placed where a reference path reads the first
    // node of the walk.
    if (!walk_in_one_site(c, where) || !reference_reads_whole_walk(c)) {
        return false;
    }
    Traversal steps;
    for (nid_t id : c.walk) {
        steps.push_back(graph.get_handle(id));
    }
    out = edit_site(graph, steps, c.offset, c.kind == 'M' ? c.offset : c.offset + 1, length, alts);
    return true;
}

/// Find the handle a site's walks read node `node` by.
///
/// Prefer the reference walk, then the walks in order. If no walk visits the node, read it
/// forward.
static handle_t read_as_in_walks(const HandleGraph& graph, const vector<Traversal>& walks,
                                 int ref_trav_idx, nid_t node) {
    auto visit_in = [&](const Traversal& walk) -> const handle_t* {
        for (const handle_t& h : walk) {
            if (graph.get_id(h) == node) {
                return &h;
            }
        }
        return nullptr;
    };
    if (ref_trav_idx >= 0 && ref_trav_idx < (int)walks.size()) {
        if (const handle_t* h = visit_in(walks[ref_trav_idx])) {
            return *h;
        }
    }
    for (size_t w = 0; w < walks.size(); ++w) {
        if ((int)w == ref_trav_idx) {
            continue;
        }
        if (const handle_t* h = visit_in(walks[w])) {
            return *h;
        }
    }
    return graph.get_handle(node);
}

vector<HeldEdit> EditSitePlacer::held_by(const net_handle_t& site,
                                         const vector<Traversal>& walks, int ref_trav_idx) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    // Collect the nodes the walks visit.
    vector<nid_t> nodes;
    for (const Traversal& walk : walks) {
        for (const handle_t& h : walk) {
            nodes.push_back(graph.get_id(h));
        }
    }
    std::sort(nodes.begin(), nodes.end());
    nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
    vector<EditCandidate> found;
    const nid_t start = graph.get_id(parts.sites->get_site_start(site));
    const nid_t end = graph.get_id(parts.sites->get_site_end(site));
    // Leave out the candidates on the bounds, which are in the parent's chain. The site's own read
    // query counted the rest.
    parts.edit_source->for_each_edit_candidate(nodes, [&](const EditCandidate& c) {
        if (c.node != start && c.node != end) {
            found.push_back(c);
        }
    });
    vector<HeldEdit> held;
    if (found.empty()) {
        return held;
    }
    const net_handle_t holder = parts.sites->canonical(site);
    for (const EditCandidate& c : admitted(found)) {
        // Only the innermost site holding the node holds the edit.
        NodePlacement where = parts.descent_policy->placement_of(c.node);
        if (parts.sites->canonical(where.site) != holder) {
            continue;
        }
        if (parts.suppress_branch_hp_edits && hp_indel_touches_branch(graph, c)) {
            if (parts.edit_outcomes != nullptr) {
                parts.edit_outcomes->add(unplaced_outcome(c, "hp_touches_branch"));
            }
            continue;
        }
        const bool allow_strong_str =
            parts.suppress_branch_hp_edits && !c.sequence.empty()
            && primitive_str_period(c.sequence) > 0
            && c.alt_fragments >= 10 && c.fraction() >= 0.30;
        if (parts.suppress_branch_hp_edits && !allow_strong_str && str_indel_touches_branch(graph, c)) {
            if (parts.edit_outcomes != nullptr) {
                parts.edit_outcomes->add(unplaced_outcome(c, "str_touches_branch"));
            }
            continue;
        }
        EditSite site;
        if (!edit_site_of(c, read_as_in_walks(graph, walks, ref_trav_idx, c.node), where, site)) {
            parts.edit_outcomes->add(unplaced_outcome(c, "walk_leaves_site"));
            continue;
        }
        HeldEdit edit;
        edit.candidate = c;
        edit.net = add_edit(site);
        edit.alleles = std::move(site.alleles);
        held.push_back(std::move(edit));
    }
    return held;
}

void EditSitePlacer::free_nodes_along_reference(nid_t bound, vector<nid_t>& out) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    // Bound the work per site.
    const size_t limit = 64;
    graph.for_each_step_on_handle(graph.get_handle(bound), [&](const step_handle_t& step) {
        if (!parts.ref_paths->contains(graph.get_path_name(graph.get_path_handle_of_step(step)))) {
            return true;
        }
        for (bool forward : {true, false}) {
            step_handle_t at = step;
            size_t k = 0;
            for (; k < limit; ++k) {
                if (forward ? !graph.has_next_step(at) : !graph.has_previous_step(at)) {
                    break;
                }
                at = forward ? graph.get_next_step(at) : graph.get_previous_step(at);
                const nid_t node = graph.get_id(graph.get_handle_of_step(at));
                if (!parts.sites->is_root(parts.descent_policy->placement_of(node).site)) {
                    // A site holds the node.
                    break;
                }
                out.push_back(node);
            }
            if (k == limit) {
                // The search stopped at the limit, with free nodes perhaps beyond it.
                count_limit(Limit::edit_free_steps, 0, limit, limit);
            }
        }
        // One reference step is enough.
        return false;
    });
}

vector<vector<EditCandidate>> EditSitePlacer::group_unclaimed(vector<EditCandidate> candidates) {
    vector<EditCandidate> left;
    for (EditCandidate& c : candidates) {
        if (!free_edit_nodes.count(c.node)) {
            left.push_back(std::move(c));
        }
    }
    // Group the candidates by node, since each node's are placed together.
    vector<vector<EditCandidate>> by_node;
    for (EditCandidate& c : admitted(left)) {
        if (by_node.empty() || by_node.back().front().node != c.node) {
            by_node.emplace_back();
        }
        by_node.back().push_back(std::move(c));
    }
    after_pass_nodes = by_node.size();
    return by_node;
}

void EditSitePlacer::place_free_edits(vector<EditCandidate> candidates,
                                      const function<void(const HeldEdit& edit)>& genotype) {
    if (candidates.empty()) {
        return;
    }
    {
        // Genotype each node's once. A site may be visited again as the child of a failed site
        // under RecurseOnFail.
        std::scoped_lock lock(free_edit_mutex);
        if (!free_edit_nodes.insert(candidates.front().node).second) {
            return;
        }
    }
    const PathPositionHandleGraph& graph = *parts.graph;
    const vector<EditCandidate> chosen = admitted(candidates);
    for (size_t i = 0; i < chosen.size(); ++i) {
        const EditCandidate& c = chosen[i];
        NodePlacement where = parts.descent_policy->placement_of(c.node);
        if (!parts.sites->is_root(where.site)) {
            // A site holds it, so that site's descent placed it, if anything did.
            continue;
        }
        if (parts.suppress_branch_hp_edits && hp_indel_touches_branch(graph, c)) {
            if (parts.edit_outcomes != nullptr) {
                parts.edit_outcomes->add(unplaced_outcome(c, "hp_touches_branch"));
            }
            continue;
        }
        const bool allow_strong_str =
            parts.suppress_branch_hp_edits && !c.sequence.empty()
            && primitive_str_period(c.sequence) > 0
            && c.alt_fragments >= 10 && c.fraction() >= 0.30;
        if (parts.suppress_branch_hp_edits && !allow_strong_str && str_indel_touches_branch(graph, c)) {
            if (parts.edit_outcomes != nullptr) {
                parts.edit_outcomes->add(unplaced_outcome(c, "str_touches_branch"));
            }
            continue;
        }
        // Read the node as a reference path does.
        handle_t read_as = graph.get_handle(c.node);
        graph.for_each_step_on_handle(read_as, [&](const step_handle_t& step) {
            const string name = graph.get_path_name(graph.get_path_handle_of_step(step));
            if (parts.ref_paths->contains(name)) {
                read_as = graph.get_handle_of_step(step);
                return false;
            }
            return true;
        });
        EditSite site;
        if (!edit_site_of(c, read_as, where, site)) {
            parts.edit_outcomes->add(unplaced_outcome(c, "walk_leaves_site"));
            continue;
        }
        HeldEdit edit;
        edit.candidate = c;
        edit.net = add_edit(site);
        edit.alleles = std::move(site.alleles);
        genotype(edit);
    }
}

}

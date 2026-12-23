#include "plegma_consensus.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>

#ifdef VG_PLEGMA
#include "plegma.h"
#endif

namespace vg {

double binomial_upper_tail_half(size_t a, size_t b) {
    const size_t n = a + b;
    if (n == 0) {
        return 1.0;
    }
    const size_t k = std::max(a, b);
    static constexpr double kLn2 = 0.693147180559945309417232121458176568;
    const double lgamma_n1 = std::lgamma((double)n + 1.0);
    const double n_ln2 = (double)n * kLn2;
    // Log-sum-exp over i in [k, n] for numerical stability across any n.
    double max_lp = -std::numeric_limits<double>::infinity();
    for (size_t i = k; i <= n; ++i) {
        const double lp = lgamma_n1 - std::lgamma((double)i + 1.0)
                          - std::lgamma((double)(n - i) + 1.0) - n_ln2;
        if (lp > max_lp) {
            max_lp = lp;
        }
    }
    double sum = 0.0;
    for (size_t i = k; i <= n; ++i) {
        const double lp = lgamma_n1 - std::lgamma((double)i + 1.0)
                          - std::lgamma((double)(n - i) + 1.0) - n_ln2;
        sum += std::exp(lp - max_lp);
    }
    const double prob = std::exp(max_lp) * sum;
    return std::clamp(prob, 0.0, 1.0);
}

bool uneven_cluster_split(size_t a, size_t b) {
    static constexpr double kUnevenP = 0.01;
    return binomial_upper_tail_half(a, b) < kUnevenP;
}

bool is_homopolymer_region(const string& seq, size_t flank) {
    const size_t n = seq.size();
    if (n < 2 * flank || n > 2 * flank + 50 || flank == 0) {
        return false;
    }
    auto is_acgt = [](char c) {
        const char u = (char)(c & 0xDF);
        return u == 'A' || u == 'C' || u == 'G' || u == 'T';
    };
    auto upper = [](char c) -> char { return (char)(c & 0xDF); };
    size_t hp_len = 0;
    const size_t end = n - flank + 1;
    for (size_t i = flank - 1; i < end; ++i) {
        if (i > 0 && is_acgt(seq[i]) && upper(seq[i]) == upper(seq[i - 1])) {
            ++hp_len;
        } else {
            if (hp_len >= 5) {
                return true;
            }
            hp_len = 0;
        }
    }
    return hp_len >= 5;
}

bool collapsed_non_hp_het_reads(const vector<string>& reads, const string& called,
                                const string& flank_left, const string& flank_right,
                                double min_af, size_t hp_flank) {
    if (reads.size() < 2) {
        return false;
    }
    string ref_ctx;
    ref_ctx.reserve(flank_left.size() + called.size() + flank_right.size());
    ref_ctx += flank_left;
    ref_ctx += called;
    ref_ctx += flank_right;
    if (is_homopolymer_region(ref_ctx, hp_flank)) {
        return false;
    }
    size_t disagree = 0;
    for (const string& r : reads) {
        if (r != called) {
            ++disagree;
        }
    }
    return disagree >= 2 && (double)disagree >= min_af * (double)reads.size();
}

bool collapsed_phased_override_allowed(bool matched_called, const string& cand0,
                                       const string& cand1) {
    if (matched_called) {
        return true;
    }
    const size_t len_diff = cand0.size() > cand1.size() ? cand0.size() - cand1.size()
                                                        : cand1.size() - cand0.size();
    return len_diff == 0 || len_diff >= 3;
}

bool has_homopolymer_run(const string& seq, size_t min_len) {
    if (min_len == 0 || seq.size() < min_len) {
        return false;
    }
    auto is_acgt = [](char c) {
        const char u = (char)(c & 0xDF);
        return u == 'A' || u == 'C' || u == 'G' || u == 'T';
    };
    size_t run = 0;
    char prev = 0;
    for (char ch : seq) {
        if (is_acgt(ch)) {
            const char u = (char)(ch & 0xDF);
            run = (u == prev) ? (run + 1) : 1;
            prev = u;
            if (run >= min_len) {
                return true;
            }
        } else {
            run = 0;
            prev = 0;
        }
    }
    return false;
}

using namespace std;

#ifdef VG_PLEGMA

struct PlegmaModel {
    plegma_model* handle = nullptr;

    explicit PlegmaModel(plegma_model* model) : handle(model) {}
    ~PlegmaModel() {
        if (handle != nullptr) {
            plegma_model_free(handle);
        }
    }
    PlegmaModel(const PlegmaModel&) = delete;
    PlegmaModel& operator=(const PlegmaModel&) = delete;
};

namespace {

plegma_scratch* thread_scratch() {
    struct ScratchFree {
        void operator()(plegma_scratch* scratch) const { plegma_scratch_free(scratch); }
    };
    thread_local unique_ptr<plegma_scratch, ScratchFree> scratch(plegma_scratch_create());
    return scratch.get();
}

plegma_options make_vg_plegma_options() {
    plegma_options options;
    plegma_options_init(&options);
    // Match pgphaseMojo's msa.mojo:_options: unpinned, with pgphase's two-piece scoring
    // (MATCH=2, MISMATCH=6, GAP_OPEN1=6, GAP_EXT1=2, GAP_OPEN2=24, GAP_EXT2=1).
    options.pinned = 0;
    options.match = PLEGMA_VG_MATCH;
    options.mismatch = PLEGMA_VG_MISMATCH;
    options.gap_open1 = PLEGMA_VG_GAP_OPEN1;
    options.gap_extend1 = PLEGMA_VG_GAP_EXT1;
    options.gap_open2 = PLEGMA_VG_GAP_OPEN2;
    options.gap_extend2 = PLEGMA_VG_GAP_EXT2;
    return options;
}

optional<string> strip_flanks(const string& seq, const string& left, const string& right) {
    if (seq.size() < left.size() + right.size() || !seq.starts_with(left)
        || !seq.ends_with(right)) {
        return std::nullopt;
    }
    return seq.substr(left.size(), seq.size() - left.size() - right.size());
}

PlegmaDiploidResult extract_diploid_result(plegma_result* result,
                                           const vector<size_t>& orig_indices,
                                           size_t total_reads, const string& flank_left,
                                           const string& flank_right, bool strip, bool& ok) {
    PlegmaDiploidResult out;
    out.read_cluster.assign(total_reads, -1);
    ok = false;
    const size_t parts = plegma_result_parts(result);
    if (parts == 0 || parts > 2) {
        return out;
    }
    for (size_t p = 0; p < parts; ++p) {
        size_t len = 0;
        const uint8_t* bases = plegma_result_sequence(result, p, &len);
        if (bases == nullptr) {
            PlegmaDiploidResult fail;
            fail.read_cluster.assign(total_reads, -1);
            return fail;
        }
        string raw(reinterpret_cast<const char*>(bases), len);
        if (strip) {
            optional<string> stripped = strip_flanks(raw, flank_left, flank_right);
            if (!stripped) {
                PlegmaDiploidResult fail;
                fail.read_cluster.assign(total_reads, -1);
                return fail;
            }
            out.strand[p] = std::move(*stripped);
        } else {
            out.strand[p] = std::move(raw);
        }
        const int32_t* members = nullptr;
        const size_t n_mem = plegma_result_members(result, p, &members);
        if (members != nullptr) {
            for (size_t m = 0; m < n_mem; ++m) {
                const int32_t idx = members[m];
                if (idx >= 0 && (size_t)idx < orig_indices.size()) {
                    out.read_cluster[orig_indices[(size_t)idx]] = (int)p;
                }
            }
        }
    }
    ok = true;
    return out;
}

vector<size_t> pick_longest_evenly(const vector<size_t>& pool, const vector<string>& reads,
                                   size_t limit) {
    if (pool.size() <= limit) {
        return pool;
    }
    vector<size_t> sorted = pool;
    std::stable_sort(sorted.begin(), sorted.end(), [&](size_t a, size_t b) {
        return reads[a].size() > reads[b].size();
    });
    vector<size_t> chosen;
    chosen.reserve(limit);
    for (size_t i = 0; i < limit; ++i) {
        chosen.push_back(sorted[(i * sorted.size()) / limit]);
    }
    return chosen;
}

vector<size_t> pick_evenly(const vector<size_t>& pool, size_t limit) {
    if (pool.size() <= limit) {
        return pool;
    }
    vector<size_t> chosen;
    chosen.reserve(limit);
    for (size_t i = 0; i < limit; ++i) {
        chosen.push_back(pool[(i * pool.size()) / limit]);
    }
    return chosen;
}

}  // namespace

bool have_plegma() {
    return true;
}

shared_ptr<const PlegmaModel> load_plegma_model(const string& path, string& error_out) {
    char error_buf[512] = {};
    plegma_model* loaded = plegma_model_load(path.c_str(), error_buf, sizeof(error_buf));
    if (loaded == nullptr) {
        error_out = error_buf[0] != '\0' ? string(error_buf)
                                             : "failed to load plegma homopolymer model: " + path;
        return nullptr;
    }
    error_out.clear();
    return make_shared<const PlegmaModel>(loaded);
}

optional<string> plegma_consensus(const vector<const string*>& reads,
                                  const vector<int32_t>* strands,
                                  const PlegmaModel* model) {
    plegma_options options = make_vg_plegma_options();

    vector<const uint8_t*> sequences;
    vector<size_t> lengths;
    sequences.reserve(reads.size());
    lengths.reserve(reads.size());
    for (const string* read : reads) {
        sequences.push_back(reinterpret_cast<const uint8_t*>(read->data()));
        lengths.push_back(read->size());
    }
    const int32_t* strand_data = (model != nullptr && strands != nullptr
                                  && strands->size() == reads.size())
                                     ? strands->data()
                                     : nullptr;
    const plegma_model* model_handle = model != nullptr ? model->handle : nullptr;
    plegma_result* result = plegma_consensus_with_scratch(
        thread_scratch(), reads.size(), sequences.data(), lengths.data(), nullptr, strand_data,
        model_handle, &options);
    optional<string> consensus;
    if (plegma_result_parts(result) == 1) {
        size_t length = 0;
        const uint8_t* bases = plegma_result_sequence(result, 0, &length);
        consensus.emplace(reinterpret_cast<const char*>(bases), length);
    }
    plegma_result_free(result);
    return consensus;
}

PlegmaDiploidResult plegma_phased_consensus_vg(const vector<string>& reads,
                                               const vector<int>& haplotypes,
                                               const vector<bool>& is_reverse,
                                               const string& flank_left,
                                               const string& flank_right,
                                               size_t max_per_hap,
                                               const PlegmaModel* model,
                                               const vector<int32_t>* anchors) {
    PlegmaDiploidResult empty;
    empty.read_cluster.assign(reads.size(), -1);
    if (reads.empty() || haplotypes.size() != reads.size() || max_per_hap == 0) {
        return empty;
    }

    const plegma_model* model_handle = model != nullptr ? model->handle : nullptr;
    plegma_options options = make_vg_plegma_options();
    // Match plegma/region.mojo PHASED_TWO_LENGTHS_DB.
    options.two_lengths_db = 5.0f;

    auto run_once = [&](bool padded, bool& ok) -> PlegmaDiploidResult {
        ok = false;
        vector<size_t> h0, h1, hu;
        for (size_t i = 0; i < reads.size(); ++i) {
            if (!padded && reads[i].empty()) {
                continue;
            }
            if (haplotypes[i] == 0) {
                h0.push_back(i);
            } else if (haplotypes[i] == 1) {
                h1.push_back(i);
            } else {
                hu.push_back(i);
            }
        }
        const size_t cap_total = max_per_hap * 2;
        vector<size_t> chosen;
        const vector<size_t> chosen0 = pick_longest_evenly(h0, reads, max_per_hap);
        const vector<size_t> chosen1 = pick_longest_evenly(h1, reads, max_per_hap);
        chosen.reserve(cap_total);
        for (size_t idx : chosen0) {
            chosen.push_back(idx);
        }
        for (size_t idx : chosen1) {
            chosen.push_back(idx);
        }
        // Match plegma/region.mojo phased_region: only top up with unlabelled reads when a
        // haplotype has fewer than MIN_LABELLED_PER_HAP (8) labelled reads.
        static constexpr size_t kMinLabelledPerHap = 8;
        if (chosen.size() < cap_total && !hu.empty()
            && std::min(chosen0.size(), chosen1.size()) < kMinLabelledPerHap) {
            for (size_t idx : pick_longest_evenly(hu, reads, cap_total - chosen.size())) {
                chosen.push_back(idx);
            }
        }
        if (chosen.empty()) {
            return empty;
        }
        vector<int32_t> haps;
        vector<int32_t> strands;
        haps.reserve(chosen.size());
        strands.reserve(chosen.size());
        const bool use_strands = (model != nullptr && is_reverse.size() == reads.size());
        for (size_t idx : chosen) {
            haps.push_back((haplotypes[idx] == 0 || haplotypes[idx] == 1) ? haplotypes[idx] : -1);
            if (use_strands) {
                strands.push_back(is_reverse[idx] ? PLEGMA_READ_STRAND_REVERSE
                                                  : PLEGMA_READ_STRAND_FORWARD);
            }
        }
        const int32_t* strand_data = use_strands ? strands.data() : nullptr;
        vector<string> buf;
        vector<const uint8_t*> ptrs;
        vector<size_t> lens;
        ptrs.reserve(chosen.size());
        lens.reserve(chosen.size());
        if (padded) {
            buf.reserve(chosen.size());
            for (size_t idx : chosen) {
                string s;
                s.reserve(flank_left.size() + reads[idx].size() + flank_right.size());
                s += flank_left;
                s += reads[idx];
                s += flank_right;
                buf.push_back(std::move(s));
            }
            for (const string& s : buf) {
                ptrs.push_back(reinterpret_cast<const uint8_t*>(s.data()));
                lens.push_back(s.size());
            }
        } else {
            for (size_t idx : chosen) {
                ptrs.push_back(reinterpret_cast<const uint8_t*>(reads[idx].data()));
                lens.push_back(reads[idx].size());
            }
        }
        vector<int32_t> chosen_anchors;
        const int32_t* anchor_data = nullptr;
        if (anchors != nullptr && anchors->size() == reads.size()) {
            chosen_anchors.reserve(chosen.size());
            for (size_t idx : chosen) {
                chosen_anchors.push_back((*anchors)[idx]);
            }
            anchor_data = chosen_anchors.data();
        }
        plegma_result* result = plegma_phased_consensus_with_scratch(
            thread_scratch(), chosen.size(), ptrs.data(), lens.data(), anchor_data, strand_data,
            haps.data(), model_handle, &options);
        PlegmaDiploidResult out = extract_diploid_result(
            result, chosen, reads.size(), flank_left, flank_right, padded, ok);
        plegma_result_free(result);
        return out;
    };

    bool ok = false;
    if (!flank_left.empty() || !flank_right.empty()) {
        PlegmaDiploidResult out = run_once(true, ok);
        if (ok) {
            return out;
        }
    }
    PlegmaDiploidResult out = run_once(false, ok);
    return ok ? out : empty;
}

PlegmaDiploidResult plegma_clustered_consensus_vg(const vector<string>& reads,
                                                  const vector<bool>& is_reverse,
                                                  const string& flank_left,
                                                  const string& flank_right,
                                                  size_t max_per_hap,
                                                  const PlegmaModel* model,
                                                  int max_clusters,
                                                  float min_freq,
                                                  const vector<int32_t>* anchors) {
    PlegmaDiploidResult empty;
    empty.read_cluster.assign(reads.size(), -1);
    if (reads.empty() || max_per_hap == 0 || max_clusters < 1) {
        return empty;
    }
    const plegma_model* model_handle = model != nullptr ? model->handle : nullptr;
    plegma_options options = make_vg_plegma_options();
    // Match plegma/region.mojo CLUSTERED_TWO_LENGTHS_DB.
    options.two_lengths_db = 18.0f;

    auto run_once = [&](bool padded, bool& ok) -> PlegmaDiploidResult {
        ok = false;
        vector<size_t> all;
        all.reserve(reads.size());
        for (size_t i = 0; i < reads.size(); ++i) {
            if (padded || !reads[i].empty()) {
                all.push_back(i);
            }
        }
        const size_t cap = max_per_hap * (size_t)std::max(1, max_clusters);
        vector<size_t> chosen = pick_longest_evenly(all, reads, cap);
        if (chosen.empty()) {
            return empty;
        }
        vector<int32_t> strands;
        const bool use_strands = (model != nullptr && is_reverse.size() == reads.size());
        if (use_strands) {
            strands.reserve(chosen.size());
            for (size_t idx : chosen) {
                strands.push_back(is_reverse[idx] ? PLEGMA_READ_STRAND_REVERSE
                                                  : PLEGMA_READ_STRAND_FORWARD);
            }
        }
        const int32_t* strand_data = use_strands ? strands.data() : nullptr;
        vector<string> buf;
        vector<const uint8_t*> ptrs;
        vector<size_t> lens;
        ptrs.reserve(chosen.size());
        lens.reserve(chosen.size());
        if (padded) {
            buf.reserve(chosen.size());
            for (size_t idx : chosen) {
                string s;
                s.reserve(flank_left.size() + reads[idx].size() + flank_right.size());
                s += flank_left;
                s += reads[idx];
                s += flank_right;
                buf.push_back(std::move(s));
            }
            for (const string& s : buf) {
                ptrs.push_back(reinterpret_cast<const uint8_t*>(s.data()));
                lens.push_back(s.size());
            }
        } else {
            for (size_t idx : chosen) {
                ptrs.push_back(reinterpret_cast<const uint8_t*>(reads[idx].data()));
                lens.push_back(reads[idx].size());
            }
        }
        vector<int32_t> chosen_anchors;
        const int32_t* anchor_data = nullptr;
        if (anchors != nullptr && anchors->size() == reads.size()) {
            chosen_anchors.reserve(chosen.size());
            for (size_t idx : chosen) {
                chosen_anchors.push_back((*anchors)[idx]);
            }
            anchor_data = chosen_anchors.data();
        }
        plegma_result* result = plegma_clustered_consensus_with_scratch(
            thread_scratch(), chosen.size(), ptrs.data(), lens.data(), anchor_data, strand_data,
            model_handle, &options, max_clusters, min_freq);
        PlegmaDiploidResult out = extract_diploid_result(
            result, chosen, reads.size(), flank_left, flank_right, padded, ok);
        plegma_result_free(result);
        return out;
    };

    bool ok = false;
    if (!flank_left.empty() || !flank_right.empty()) {
        PlegmaDiploidResult out = run_once(true, ok);
        if (ok) {
            return out;
        }
    }
    PlegmaDiploidResult out = run_once(false, ok);
    return ok ? out : empty;
}

#else

struct PlegmaModel {};

bool have_plegma() {
    return false;
}

shared_ptr<const PlegmaModel> load_plegma_model(const string& /*path*/, string& error_out) {
    error_out = "vg was built without plegma (make plegma=on)";
    return nullptr;
}

optional<string> plegma_consensus(const vector<const string*>& /*reads*/,
                                  const vector<int32_t>* /*strands*/,
                                  const PlegmaModel* /*model*/) {
    return std::nullopt;
}

PlegmaDiploidResult plegma_phased_consensus_vg(const vector<string>& reads,
                                               const vector<int>& /*haplotypes*/,
                                               const vector<bool>& /*is_reverse*/,
                                               const string& /*flank_left*/,
                                               const string& /*flank_right*/,
                                               size_t /*max_per_hap*/,
                                               const PlegmaModel* /*model*/,
                                               const vector<int32_t>* /*anchors*/) {
    PlegmaDiploidResult out;
    out.read_cluster.assign(reads.size(), -1);
    return out;
}

PlegmaDiploidResult plegma_clustered_consensus_vg(const vector<string>& reads,
                                                  const vector<bool>& /*is_reverse*/,
                                                  const string& /*flank_left*/,
                                                  const string& /*flank_right*/,
                                                  size_t /*max_per_hap*/,
                                                  const PlegmaModel* /*model*/,
                                                  int /*max_clusters*/,
                                                  float /*min_freq*/,
                                                  const vector<int32_t>* /*anchors*/) {
    PlegmaDiploidResult out;
    out.read_cluster.assign(reads.size(), -1);
    return out;
}

#endif

}

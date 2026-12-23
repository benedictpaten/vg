#include "hp_likelihood.hpp"
#include "../src/alignment.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <string_view>

namespace vg {

namespace {

constexpr double kDbToNats = 0.23025850929940457;  // ln(10) / 10
constexpr int64_t kMaxInt = (int64_t)1 << 40;
constexpr double kMinProb = 1e-12;
const double kMinLnProb = std::log(kMinProb);
constexpr char kBaseChars[4] = {'A', 'C', 'G', 'T'};

constexpr std::array<char, 256> make_upper_lut() {
    std::array<char, 256> lut{};
    for (size_t i = 0; i < 256; ++i) {
        lut[i] = (i >= 'a' && i <= 'z') ? (char)(i - ('a' - 'A')) : (char)i;
    }
    return lut;
}

constexpr std::array<int8_t, 256> make_base_code_lut() {
    std::array<int8_t, 256> lut{};
    for (size_t i = 0; i < 256; ++i) {
        lut[i] = -1;
    }
    lut[(unsigned char)'A'] = HP_BASE_A;
    lut[(unsigned char)'a'] = HP_BASE_A;
    lut[(unsigned char)'C'] = HP_BASE_C;
    lut[(unsigned char)'c'] = HP_BASE_C;
    lut[(unsigned char)'G'] = HP_BASE_G;
    lut[(unsigned char)'g'] = HP_BASE_G;
    lut[(unsigned char)'T'] = HP_BASE_T;
    lut[(unsigned char)'t'] = HP_BASE_T;
    return lut;
}

constexpr auto kUpperLut = make_upper_lut();
constexpr auto kBaseCodeLut = make_base_code_lut();

inline char upper_char(char c) {
    return kUpperLut[static_cast<unsigned char>(c)];
}

struct PureHomopolymerCore {
    int base = -1;
    size_t prefix = 0;
    size_t suffix = 0;
    bool valid() const { return base >= 0; }
};

/// Find the shared prefix/suffix and single variable homopolymer base shared by `interiors`.
PureHomopolymerCore find_pure_homopolymer_core(const vector<string>& interiors) {
    PureHomopolymerCore core;
    if (interiors.size() < 2) {
        return core;
    }
    size_t min_len = interiors[0].size();
    for (size_t a = 1; a < interiors.size(); ++a) {
        min_len = std::min(min_len, interiors[a].size());
    }
    size_t p = 0;
    while (p < min_len) {
        const char c0 = upper_char(interiors[0][p]);
        bool same = true;
        for (size_t a = 1; a < interiors.size(); ++a) {
            if (upper_char(interiors[a][p]) != c0) {
                same = false;
                break;
            }
        }
        if (!same) {
            break;
        }
        ++p;
    }
    size_t s = 0;
    while (p + s < min_len) {
        const char c0 = upper_char(interiors[0][interiors[0].size() - 1 - s]);
        bool same = true;
        for (size_t a = 1; a < interiors.size(); ++a) {
            if (upper_char(interiors[a][interiors[a].size() - 1 - s]) != c0) {
                same = false;
                break;
            }
        }
        if (!same) {
            break;
        }
        ++s;
    }

    int base = -1;
    bool any_non_empty = false;
    for (const string& seq : interiors) {
        const size_t mid_end = seq.size() - s;
        for (size_t i = p; i < mid_end; ++i) {
            const int code = kBaseCodeLut[static_cast<unsigned char>(seq[i])];
            if (code < 0) {
                return core;
            }
            if (base < 0) {
                base = code;
            } else if (code != base) {
                return core;
            }
            any_non_empty = true;
        }
    }
    if (!any_non_empty || base < 0) {
        return core;
    }

    const char bc = kBaseChars[base];
    // Pull `p` left and `s` right past any copies of `bc` so the entire variable homopolymer
    // tract sits between `common_prefix` and `common_suffix`, allowing reads shorter than the
    // shortest allele (e.g. deletion reads) to match cleanly.
    while (p > 0 && upper_char(interiors[0][p - 1]) == bc) {
        --p;
    }
    while (s > 0 && upper_char(interiors[0][interiors[0].size() - s]) == bc) {
        --s;
    }
    core.base = base;
    core.prefix = p;
    core.suffix = s;
    return core;
}

bool parse_csv_int(const string& s, int& out) {
    if (s.empty()) {
        return false;
    }
    int64_t val = 0;
    for (char c : s) {
        if (c < '0' || c > '9') {
            return false;
        }
        val = val * 10 + (c - '0');
        if (val > kMaxInt) {
            return false;
        }
    }
    if (val > std::numeric_limits<int>::max()) {
        return false;
    }
    out = (int)val;
    return true;
}

bool parse_csv_double(const string& s, double& out) {
    if (s.empty()) {
        return false;
    }
    char* end = nullptr;
    out = std::strtod(s.c_str(), &end);
    return end == s.c_str() + s.size() && std::isfinite(out);
}

struct ParsedRow {
    int base = -1;
    int strand = -1;
    int left = HP_FLANK_UNKNOWN;
    int right = HP_FLANK_UNKNOWN;
    int n = 0;
    int m = 0;
    double log_db = 0.0;
};

}  // namespace

int hp_base_code(char c) {
    return kBaseCodeLut[static_cast<unsigned char>(c)];
}

int hp_flank_code(char c) {
    const int b = hp_base_code(c);
    return b >= 0 ? b : HP_FLANK_UNKNOWN;
}

shared_ptr<const HomopolymerModel> HomopolymerModel::load(const string& path, string& error_out) {
    error_out.clear();
    std::ifstream in(path);
    if (!in) {
        error_out = "failed to open homopolymer model: " + path;
        return nullptr;
    }

    string line;
    if (!std::getline(in, line)) {
        error_out = "homopolymer model is empty: " + path;
        return nullptr;
    }
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }
    if (line != "base,strand,left,right,n,m,count,probability,logProbabilityDb") {
        error_out = "unexpected homopolymer model header in " + path;
        return nullptr;
    }

    vector<ParsedRow> rows;
    int max_n = 0;
    int max_m = 0;
    size_t line_no = 1;
    while (std::getline(in, line)) {
        ++line_no;
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        string fields[9];
        size_t pos = 0;
        for (int f = 0; f < 9; ++f) {
            const size_t comma = (f < 8) ? line.find(',', pos) : string::npos;
            if (f < 8 && comma == string::npos) {
                error_out = "malformed homopolymer model line " + std::to_string(line_no)
                            + " in " + path;
                return nullptr;
            }
            fields[f] = (comma == string::npos) ? line.substr(pos) : line.substr(pos, comma - pos);
            if (f < 8) {
                pos = comma + 1;
            }
        }
        if (fields[0].size() != 1 || fields[2].size() != 1 || fields[3].size() != 1) {
            error_out = "invalid base/flank field on line " + std::to_string(line_no) + " in "
                        + path;
            return nullptr;
        }
        ParsedRow r;
        r.base = hp_base_code(fields[0][0]);
        if (r.base < 0) {
            error_out = "invalid base on line " + std::to_string(line_no) + " in " + path;
            return nullptr;
        }
        if (!parse_csv_int(fields[1], r.strand) || (r.strand != 0 && r.strand != 1)) {
            error_out = "invalid strand on line " + std::to_string(line_no) + " in " + path;
            return nullptr;
        }
        r.left = (fields[2][0] == '*') ? HP_FLANK_UNKNOWN : hp_base_code(fields[2][0]);
        r.right = (fields[3][0] == '*') ? HP_FLANK_UNKNOWN : hp_base_code(fields[3][0]);
        if ((fields[2][0] != '*' && r.left < 0) || (fields[3][0] != '*' && r.right < 0)) {
            error_out = "invalid flank on line " + std::to_string(line_no) + " in " + path;
            return nullptr;
        }
        if (!parse_csv_int(fields[4], r.n) || !parse_csv_int(fields[5], r.m) || r.n < 0 || r.m < 0
            || r.n > HP_MAX_RUN || r.m > HP_MAX_RUN) {
            error_out = "run length out of range on line " + std::to_string(line_no) + " in "
                        + path;
            return nullptr;
        }
        if (!parse_csv_double(fields[8], r.log_db)) {
            error_out = "invalid logProbabilityDb on line " + std::to_string(line_no) + " in "
                        + path;
            return nullptr;
        }
        max_n = std::max(max_n, r.n);
        max_m = std::max(max_m, r.m);
        rows.push_back(r);
    }

    if (rows.empty() || max_n < 2) {
        error_out = "homopolymer model has no usable rows: " + path;
        return nullptr;
    }

    auto model = std::make_shared<HomopolymerModel>();
    model->max_n_ = max_n;
    model->max_m_ = max_m;
    model->n_count_ = (size_t)max_n + 1;
    model->m_count_ = (size_t)max_m + 1;
    const size_t n_rows =
        (size_t)kBases * kStrands * kFlanks * kFlanks * model->n_count_;
    model->present_.assign(n_rows, 0);
    model->table_.assign(n_rows * model->m_count_, kMinLnProb);

    for (const ParsedRow& r : rows) {
        const size_t ri = model->row_index(r.base, r.strand, r.left, r.right, r.n);
        model->present_[ri] = 1;
        const double ln_p = std::max(kMinLnProb, r.log_db * kDbToNats);
        model->table_[ri * model->m_count_ + (size_t)r.m] = ln_p;
    }

    return model;
}

bool HomopolymerModel::covers(int base, int n) const {
    if (base < 0 || base >= kBases || n < 2 || max_n_ < 2) {
        return false;
    }
    const int cn = std::min(n, max_n_);
    return has_row(base, 0, HP_FLANK_UNKNOWN, HP_FLANK_UNKNOWN, cn)
           && has_row(base, 1, HP_FLANK_UNKNOWN, HP_FLANK_UNKNOWN, cn);
}

double HomopolymerModel::lookup_strand(int base, int strand, int left, int right, int n,
                                       int m) const {
    const int l = (left >= 0 && left < kFlanks) ? left : HP_FLANK_UNKNOWN;
    const int r = (right >= 0 && right < kFlanks) ? right : HP_FLANK_UNKNOWN;
    size_t ri = row_index(base, strand, l, r, n);
    if (present_[ri] == 0) {
        ri = row_index(base, strand, HP_FLANK_UNKNOWN, HP_FLANK_UNKNOWN, n);
        if (present_[ri] == 0) {
            return kMinLnProb;
        }
    }
    return table_[ri * m_count_ + (size_t)m];
}

double HomopolymerModel::ln_prob(int base, int left, int right, int n, int m, int strand) const {
    if (base < 0 || base >= kBases || max_n_ < 2) {
        return kMinLnProb;
    }
    const int cn = std::clamp(n, 2, max_n_);
    const int cm = std::clamp(m, 0, max_m_);
    if (strand == HP_STRAND_FWD) {
        return lookup_strand(base, 0, left, right, cn, cm);
    }
    if (strand == HP_STRAND_REV) {
        return lookup_strand(base, 1, left, right, cn, cm);
    }
    const double l0 = lookup_strand(base, 0, left, right, cn, cm);
    const double l1 = lookup_strand(base, 1, left, right, cn, cm);
    const double hi = std::max(l0, l1);
    const double lo = std::min(l0, l1);
    return hi + std::log(0.5 * (1.0 + std::exp(lo - hi)));
}

PureHomopolymerSite detect_pure_homopolymer_site(const vector<string>& interiors,
                                                 const string& before_flank,
                                                 const string& after_flank,
                                                 const HomopolymerModel& model) {
    PureHomopolymerSite out;
    const PureHomopolymerCore core = find_pure_homopolymer_core(interiors);
    if (!core.valid()) {
        return out;
    }
    const int base = core.base;
    const size_t p = core.prefix;
    const size_t s = core.suffix;
    const char bc = kBaseChars[base];

    // Extend left through the shared prefix and then `before_flank`.
    size_t prefix_b = 0;
    int left_flank = HP_FLANK_UNKNOWN;
    bool done_left = false;
    for (size_t i = p; i > 0; --i) {
        const char c = upper_char(interiors[0][i - 1]);
        if (c == bc) {
            ++prefix_b;
        } else {
            left_flank = hp_flank_code(c);
            done_left = true;
            break;
        }
    }
    if (!done_left) {
        for (size_t i = before_flank.size(); i > 0; --i) {
            const char c = upper_char(before_flank[i - 1]);
            if (c == bc) {
                ++prefix_b;
            } else {
                left_flank = hp_flank_code(c);
                break;
            }
        }
    }

    // Extend right through the shared suffix and then `after_flank`.
    size_t suffix_b = 0;
    int right_flank = HP_FLANK_UNKNOWN;
    bool done_right = false;
    const size_t suf_start = interiors[0].size() - s;
    for (size_t i = suf_start; i < interiors[0].size(); ++i) {
        const char c = upper_char(interiors[0][i]);
        if (c == bc) {
            ++suffix_b;
        } else {
            right_flank = hp_flank_code(c);
            done_right = true;
            break;
        }
    }
    if (!done_right) {
        for (size_t i = 0; i < after_flank.size(); ++i) {
            const char c = upper_char(after_flank[i]);
            if (c == bc) {
                ++suffix_b;
            } else {
                right_flank = hp_flank_code(c);
                break;
            }
        }
    }

    vector<int> lengths;
    lengths.reserve(interiors.size());
    for (const string& seq : interiors) {
        const size_t len = prefix_b + (seq.size() - p - s) + suffix_b;
        if (len < 2 || len > (size_t)std::numeric_limits<int>::max()) {
            return out;
        }
        const int ilen = (int)len;
        if (!model.covers(base, ilen)) {
            return out;
        }
        lengths.push_back(ilen);
    }

    out.base = base;
    out.left = left_flank;
    out.right = right_flank;
    out.prefix = p;
    out.suffix = s;
    out.prefix_b = prefix_b;
    out.suffix_b = suffix_b;
    out.common_prefix.reserve(p);
    for (size_t i = 0; i < p; ++i) {
        out.common_prefix.push_back(upper_char(interiors[0][i]));
    }
    out.common_suffix.reserve(s);
    for (size_t i = suf_start; i < interiors[0].size(); ++i) {
        out.common_suffix.push_back(upper_char(interiors[0][i]));
    }
    out.allele_lengths = std::move(lengths);
    return out;
}

optional<vector<int>> homopolymer_alleles_of_lengths(const PureHomopolymerSite& site,
                                                     const vector<string>& interiors,
                                                     const int (&lengths)[2]) {
    vector<int> alleles;
    for (const int length : lengths) {
        int found = -1;
        for (size_t a = 0; a < interiors.size() && found < 0; ++a) {
            const optional<int> measured = measure_pure_homopolymer_read(site, interiors[a]);
            if (measured && *measured == length) {
                found = (int)a;
            }
        }
        if (found < 0) {
            return std::nullopt;
        }
        alleles.push_back(found);
    }
    return alleles;
}

optional<int> measure_pure_homopolymer_read(const PureHomopolymerSite& site,
                                            const string& read_interior) {
    if (!site.active() || read_interior.size() < site.prefix + site.suffix) {
        return std::nullopt;
    }
    for (size_t i = 0; i < site.prefix; ++i) {
        if (upper_char(read_interior[i]) != site.common_prefix[i]) {
            return std::nullopt;
        }
    }
    const size_t mid_end = read_interior.size() - site.suffix;
    for (size_t i = 0; i < site.suffix; ++i) {
        if (upper_char(read_interior[mid_end + i]) != site.common_suffix[i]) {
            return std::nullopt;
        }
    }
    static constexpr char kBaseChars[4] = {'A', 'C', 'G', 'T'};
    const char bc = kBaseChars[site.base];
    for (size_t i = site.prefix; i < mid_end; ++i) {
        if (upper_char(read_interior[i]) != bc) {
            return std::nullopt;
        }
    }
    const size_t len = site.prefix_b + (mid_end - site.prefix) + site.suffix_b;
    if (len > (size_t)std::numeric_limits<int>::max()) {
        return std::nullopt;
    }
    return (int)len;
}


namespace {

constexpr size_t kMaxLinearHpHops = 32;

bool find_node_offset(const Alignment& aln, const Mapping* target, int64_t& idx_out) {
    const Path& path = aln.path();
    for (int i = 0; i < path.mapping_size(); ++i) {
        if (&path.mapping(i) == target) {
            idx_out = i;
            return true;
        }
    }
    return false;
}

size_t mapping_read_len(const Mapping& m) {
    size_t len = 0;
    for (int e = 0; e < m.edit_size(); ++e) {
        len += (size_t)m.edit(e).to_length();
    }
    return len;
}

bool mapping_reaches_end(const Mapping& m, size_t node_len) {
    size_t cur_node = (size_t)m.position().offset();
    for (int e = 0; e < m.edit_size(); ++e) {
        cur_node += (size_t)m.edit(e).from_length();
    }
    return cur_node == node_len;
}

int64_t read_offset_within_mapping(const Mapping& target, size_t mapping_read_off,
                                   size_t node_off) {
    int64_t read_pos = (int64_t)mapping_read_off;
    size_t cur_node = (size_t)target.position().offset();
    for (int e = 0; e < target.edit_size(); ++e) {
        const Edit& ed = target.edit(e);
        const size_t fl = (size_t)ed.from_length();
        const size_t tl = (size_t)ed.to_length();
        if (fl == tl && fl > 0 && node_off >= cur_node && node_off < cur_node + fl) {
            return read_pos + (int64_t)(node_off - cur_node);
        }
        cur_node += fl;
        read_pos += (int64_t)tl;
    }
    return -1;
}

bool match_mapping_handle(const HandleGraph& graph, const Mapping& m, handle_t h) {
    return m.position().node_id() == graph.get_id(h)
           && m.position().is_reverse() == graph.get_is_reverse(h);
}

struct FlankWalkResult {
    size_t run_bases = 0;
    int flank_code = HP_FLANK_UNKNOWN;
    vector<handle_t> chain;
    size_t anchor_off = 0;
    bool anchor_boundary = false;
};

/// Walk linear nodes past `start_node` (in `go_left` direction) until finding a non-`bc` anchor
/// base or a branch boundary whose neighbors all end/start with a non-`bc` base.
bool walk_hp_flank_chain(const HandleGraph& graph, handle_t start_node, char bc, bool go_left,
                         FlankWalkResult& out) {
    handle_t cur = start_node;
    bool found = false;
    for (size_t hop = 0; hop < kMaxLinearHpHops; ++hop) {
        if (std::find(out.chain.begin(), out.chain.end(), cur) != out.chain.end()) {
            return false;
        }
        out.chain.push_back(cur);
        const string seq = graph.get_sequence(cur);
        if (go_left) {
            for (size_t i = seq.size(); i > 0; --i) {
                const char ch = upper_char(seq[i - 1]);
                if (ch == bc) {
                    ++out.run_bases;
                } else {
                    out.flank_code = hp_flank_code(ch);
                    out.anchor_off = i - 1;
                    found = true;
                    break;
                }
            }
        } else {
            for (size_t i = 0; i < seq.size(); ++i) {
                const char ch = upper_char(seq[i]);
                if (ch == bc) {
                    ++out.run_bases;
                } else {
                    out.flank_code = hp_flank_code(ch);
                    out.anchor_off = i;
                    found = true;
                    break;
                }
            }
        }
        if (found) {
            break;
        }
        const size_t deg = graph.get_degree(cur, go_left);
        if (deg == 0) {
            return false;
        }
        if (deg > 1) {
            bool all_non_bc = true;
            int shared_flank = -1;
            size_t seen = 0;
            graph.follow_edges(cur, go_left, [&](const handle_t& h) {
                ++seen;
                if (!all_non_bc) {
                    return;
                }
                const string nseq = graph.get_sequence(h);
                if (nseq.empty()) {
                    all_non_bc = false;
                    return;
                }
                const char nch = upper_char(go_left ? nseq.back() : nseq.front());
                if (nch == bc) {
                    all_non_bc = false;
                    return;
                }
                const int fc = hp_flank_code(nch);
                if (shared_flank < 0) {
                    shared_flank = fc;
                } else if (fc != shared_flank) {
                    shared_flank = HP_FLANK_UNKNOWN;
                }
            });
            if (seen < 2 || !all_non_bc || shared_flank < 0) {
                return false;
            }
            out.flank_code = shared_flank;
            out.anchor_off = go_left ? 0 : seq.size();
            out.anchor_boundary = true;
            found = true;
            break;
        }
        handle_t next;
        size_t seen = 0;
        graph.follow_edges(cur, go_left, [&](const handle_t& h) {
            next = h;
            ++seen;
        });
        if (seen != 1) {
            return false;
        }
        if (graph.get_degree(next, !go_left) != 1) {
            const string nseq = graph.get_sequence(next);
            const char nch = nseq.empty() ? 0 : upper_char(go_left ? nseq.back() : nseq.front());
            if (nseq.empty() || nch == bc) {
                return false;
            }
            out.flank_code = hp_flank_code(nch);
            out.anchor_off = go_left ? 0 : seq.size();
            out.anchor_boundary = true;
            found = true;
            break;
        }
        cur = next;
    }
    if (!found) {
        return false;
    }
    if (go_left) {
        std::reverse(out.chain.begin(), out.chain.end());
    }
    return true;
}

}  // namespace

GraphHomopolymerSite detect_graph_homopolymer_site(const HandleGraph& graph, handle_t start,
                                                   handle_t end, const vector<string>& interiors,
                                                   const HomopolymerModel& model) {
    GraphHomopolymerSite out;
    const PureHomopolymerCore core = find_pure_homopolymer_core(interiors);
    if (!core.valid()) {
        return out;
    }
    const int base = core.base;
    const size_t p = core.prefix;
    const size_t s = core.suffix;
    const char bc = kBaseChars[base];

    FlankWalkResult left;
    if (p > 0) {
        left.flank_code = hp_flank_code(interiors[0][p - 1]);
    } else if (!walk_hp_flank_chain(graph, start, bc, true, left)) {
        return out;
    }

    FlankWalkResult right;
    const size_t suf_start = interiors[0].size() - s;
    if (s > 0) {
        right.flank_code = hp_flank_code(interiors[0][suf_start]);
    } else if (!walk_hp_flank_chain(graph, end, bc, false, right)) {
        return out;
    }

    const size_t prefix_b = left.run_bases;
    const size_t suffix_b = right.run_bases;
    const int left_flank = left.flank_code;
    const int right_flank = right.flank_code;
    vector<handle_t>& left_chain = left.chain;
    vector<handle_t>& right_chain = right.chain;
    const size_t left_anchor_off = left.anchor_off;
    const size_t right_anchor_off = right.anchor_off;
    const bool left_anchor_boundary = left.anchor_boundary;
    const bool right_anchor_boundary = right.anchor_boundary;

    vector<int> lengths;
    lengths.reserve(interiors.size());
    for (const string& seq : interiors) {
        const size_t len = prefix_b + (seq.size() - p - s) + suffix_b;
        if (len < 2 || len > (size_t)std::numeric_limits<int>::max()) {
            return out;
        }
        const int ilen = (int)len;
        if (!model.covers(base, ilen)) {
            return out;
        }
        lengths.push_back(ilen);
    }

    out.hp.base = base;
    out.hp.left = left_flank;
    out.hp.right = right_flank;
    out.hp.prefix = p;
    out.hp.suffix = s;
    out.hp.prefix_b = prefix_b;
    out.hp.suffix_b = suffix_b;
    out.hp.common_prefix.reserve(p);
    for (size_t i = 0; i < p; ++i) {
        out.hp.common_prefix.push_back(upper_char(interiors[0][i]));
    }
    out.hp.common_suffix.reserve(s);
    for (size_t i = suf_start; i < interiors[0].size(); ++i) {
        out.hp.common_suffix.push_back(upper_char(interiors[0][i]));
    }
    out.hp.allele_lengths = std::move(lengths);
    if (prefix_b == 0 && suffix_b == 0) {
        // Neither `start` nor `end` holds any homopolymer bases; interior measurement suffices.
        return out;
    }
    out.left_chain = std::move(left_chain);
    out.right_chain = std::move(right_chain);
    out.left_anchor_off = left_anchor_off;
    out.right_anchor_off = right_anchor_off;
    out.left_anchor_boundary = left_anchor_boundary;
    out.right_anchor_boundary = right_anchor_boundary;
    return out;
}

optional<int> measure_graph_homopolymer_read(const HandleGraph& graph,
                                             const GraphHomopolymerSite& site,
                                             const Alignment& aln, const Mapping* start_mapping,
                                             const Mapping* end_mapping, size_t start_read_off,
                                             size_t end_read_off, size_t span_from,
                                             size_t span_to) {
    if (!site.active() || !site.extended()) {
        return std::nullopt;
    }
    const Path& path = aln.path();
    const string& seq = aln.sequence();
    int64_t first_idx = -1;
    int64_t last_idx = -1;
    if (!find_node_offset(aln, start_mapping, first_idx)
        || !find_node_offset(aln, end_mapping, last_idx)) {
        return std::nullopt;
    }

    int64_t r_left = -1;
    if (!site.left_chain.empty()) {
        const size_t back = site.left_chain.size() - 1;
        if (first_idx < (int64_t)back) {
            return std::nullopt;
        }
        const int64_t left_idx = first_idx - (int64_t)back;
        for (size_t i = 0; i < site.left_chain.size(); ++i) {
            if (!match_mapping_handle(graph, path.mapping((int)(left_idx + (int64_t)i)),
                                      site.left_chain[i])) {
                return std::nullopt;
            }
        }
        size_t left_mapping_off = start_read_off;
        for (int64_t i = first_idx - 1; i >= left_idx; --i) {
            const size_t mlen = mapping_read_len(path.mapping((int)i));
            if (mlen > left_mapping_off) {
                return std::nullopt;
            }
            left_mapping_off -= mlen;
        }
        const Mapping& left_m = path.mapping((int)left_idx);
        if (site.left_anchor_boundary) {
            static constexpr char kBaseChars[4] = {'A', 'C', 'G', 'T'};
            const char bc = kBaseChars[site.hp.base];
            if (left_m.position().offset() == 0 && left_mapping_off > 0
                && left_mapping_off <= seq.size()
                && upper_char(seq[left_mapping_off - 1]) != bc) {
                r_left = (int64_t)(left_mapping_off - 1);
            }
        } else {
            r_left = read_offset_within_mapping(left_m, left_mapping_off, site.left_anchor_off);
        }
    } else {
        if (site.hp.prefix == 0 || span_from + site.hp.prefix > seq.size()) {
            return std::nullopt;
        }
        for (size_t i = 0; i < site.hp.prefix; ++i) {
            if (upper_char(seq[span_from + i]) != site.hp.common_prefix[i]) {
                return std::nullopt;
            }
        }
        r_left = (int64_t)(span_from + site.hp.prefix - 1);
    }

    int64_t r_right = -1;
    if (!site.right_chain.empty()) {
        const size_t fwd = site.right_chain.size() - 1;
        if (last_idx + (int64_t)fwd >= path.mapping_size()) {
            return std::nullopt;
        }
        const int64_t right_idx = last_idx + (int64_t)fwd;
        for (size_t i = 0; i < site.right_chain.size(); ++i) {
            if (!match_mapping_handle(graph, path.mapping((int)(last_idx + (int64_t)i)),
                                      site.right_chain[i])) {
                return std::nullopt;
            }
        }
        size_t right_mapping_off = end_read_off;
        for (int64_t i = last_idx; i < right_idx; ++i) {
            right_mapping_off += mapping_read_len(path.mapping((int)i));
        }
        const Mapping& right_m = path.mapping((int)right_idx);
        const size_t right_node_len = graph.get_length(site.right_chain.back());
        if (site.right_anchor_boundary || site.right_anchor_off == right_node_len) {
            static constexpr char kBaseChars[4] = {'A', 'C', 'G', 'T'};
            const char bc = kBaseChars[site.hp.base];
            const size_t r_end = right_mapping_off + mapping_read_len(right_m);
            if (mapping_reaches_end(right_m, right_node_len) && r_end < seq.size()
                && upper_char(seq[r_end]) != bc) {
                r_right = (int64_t)r_end;
            }
        } else {
            r_right = read_offset_within_mapping(right_m, right_mapping_off, site.right_anchor_off);
        }
    } else {
        if (site.hp.suffix == 0 || span_to < site.hp.suffix || span_to > seq.size()) {
            return std::nullopt;
        }
        const size_t suf_pos = span_to - site.hp.suffix;
        for (size_t i = 0; i < site.hp.suffix; ++i) {
            if (upper_char(seq[suf_pos + i]) != site.hp.common_suffix[i]) {
                return std::nullopt;
            }
        }
        r_right = (int64_t)suf_pos;
    }

    if (r_left < 0 || r_right <= r_left || (size_t)r_right >= seq.size()) {
        return std::nullopt;
    }
    static constexpr char kBaseChars[4] = {'A', 'C', 'G', 'T'};
    const char bc = kBaseChars[site.hp.base];
    for (int64_t k = r_left + 1; k < r_right; ++k) {
        if (upper_char(seq[(size_t)k]) != bc) {
            return std::nullopt;
        }
    }
    const int64_t obs = r_right - r_left - 1;
    if (obs > std::numeric_limits<int>::max()) {
        return std::nullopt;
    }
    return (int)obs;
}

string linear_flank_before(const HandleGraph& graph, handle_t start, size_t min_bases,
                           size_t max_nodes) {
    vector<string> parts;
    vector<handle_t> visited;
    parts.push_back(graph.get_sequence(start));
    visited.push_back(start);
    size_t total = parts.back().size();
    handle_t cur = start;
    while (total < min_bases && visited.size() < max_nodes) {
        if (graph.get_degree(cur, true) != 1) {
            break;
        }
        handle_t prev;
        size_t seen = 0;
        graph.follow_edges(cur, true, [&](const handle_t& h) {
            prev = h;
            ++seen;
        });
        if (seen != 1 || graph.get_degree(prev, false) != 1
            || std::find(visited.begin(), visited.end(), prev) != visited.end()) {
            break;
        }
        visited.push_back(prev);
        parts.push_back(graph.get_sequence(prev));
        total += parts.back().size();
        cur = prev;
    }
    string out;
    out.reserve(total);
    for (size_t i = parts.size(); i > 0; --i) {
        out += parts[i - 1];
    }
    return out;
}

string linear_flank_after(const HandleGraph& graph, handle_t end, size_t min_bases,
                          size_t max_nodes) {
    string out = graph.get_sequence(end);
    vector<handle_t> visited;
    visited.push_back(end);
    handle_t cur = end;
    while (out.size() < min_bases && visited.size() < max_nodes) {
        if (graph.get_degree(cur, false) != 1) {
            break;
        }
        handle_t next;
        size_t seen = 0;
        graph.follow_edges(cur, false, [&](const handle_t& h) {
            next = h;
            ++seen;
        });
        if (seen != 1 || graph.get_degree(next, true) != 1
            || std::find(visited.begin(), visited.end(), next) != visited.end()) {
            break;
        }
        visited.push_back(next);
        out += graph.get_sequence(next);
        cur = next;
    }
    return out;
}

namespace {

enum class PosState : uint8_t { Match = 0, Mismatch = 1, Del = 2 };

struct InsSlice {
    size_t read_off = 0;
    size_t len = 0;
};

/// Reusable per-thread scratch buffers for `hp_alignment_nats_delta`.
struct HpDeltaScratch {
    string full;
    vector<PosState> state;
    vector<size_t> del_beg;
    vector<size_t> del_end;
    vector<int32_t> ins_head;
    vector<std::pair<InsSlice, int32_t>> ins_nodes;

    void build_full(const string& before_flank, const string& allele, const string& after_flank) {
        full.clear();
        full.reserve(before_flank.size() + allele.size() + after_flank.size());
        auto append_upper = [&](const string& s) {
            const size_t base = full.size();
            full.resize(base + s.size());
            for (size_t i = 0; i < s.size(); ++i) {
                full[base + i] = upper_char(s[i]);
            }
        };
        append_upper(before_flank);
        append_upper(allele);
        append_upper(after_flank);
    }
};

double score_hp_run_delta(const string& full, const string& read, size_t f_beg, size_t f_end,
                          size_t off0, size_t off1, int b_code, char bc, int read_strand,
                          const HpDeltaScratch& sc, const HomopolymerModel& model,
                          double log_base, int32_t match_score,
                          const StringAlignerParams& aligner, double insertion_gap_nats) {
    const size_t a_beg = (f_beg > off0 ? f_beg - off0 : 0);
    const size_t a_end = std::min(f_end, off1) - off0;
    const size_t ext_b = (f_beg < off0 ? off0 - f_beg : 0) + (f_end > off1 ? f_end - off1 : 0);

    size_t matched_b = 0;
    size_t ins_b = 0;
    size_t num_ins_gaps = 0;
    int64_t gap_cost_sum = 0;

    for (size_t p = a_beg; p < a_end; ++p) {
        if (sc.state[p] == PosState::Mismatch) {
            return 0.0;
        }
        if (sc.state[p] == PosState::Del) {
            if (sc.del_beg[p] < a_beg || sc.del_end[p] > a_end) {
                // Deletion spans non-HP bases outside this run (e.g. STR/SV).
                return 0.0;
            }
            if (p == sc.del_beg[p]) {
                gap_cost_sum += aligner.gap_cost(sc.del_end[p] - sc.del_beg[p]);
            }
        } else {
            ++matched_b;
        }
    }

    for (size_t k = a_beg; k <= a_end; ++k) {
        for (int32_t idx = sc.ins_head[k]; idx >= 0; idx = sc.ins_nodes[(size_t)idx].second) {
            const InsSlice& sl = sc.ins_nodes[(size_t)idx].first;
            bool all_b = true;
            for (size_t j = 0; j < sl.len; ++j) {
                if (upper_char(read[sl.read_off + j]) != bc) {
                    all_b = false;
                    break;
                }
            }
            if (!all_b) {
                if (k > a_beg && k < a_end) {
                    return 0.0;
                }
                continue;
            }
            ins_b += sl.len;
            gap_cost_sum += aligner.gap_cost(sl.len);
            ++num_ins_gaps;
        }
    }

    const size_t obs_interior = matched_b + ins_b;
    const size_t obs_m = ext_b + obs_interior;
    if (obs_m < 1) {
        return 0.0;
    }
    const size_t true_n = f_end - f_beg;
    const int left = (f_beg > 0) ? hp_flank_code(full[f_beg - 1]) : HP_FLANK_UNKNOWN;
    const int right = (f_end < full.size()) ? hp_flank_code(full[f_end]) : HP_FLANK_UNKNOWN;
    const size_t a_len = a_end - a_beg;
    const double raw_hp_nats =
        log_base * 0.5
            * ((double)match_score * (double)(a_len + obs_interior) - (double)gap_cost_sum)
        + insertion_gap_nats * (double)num_ins_gaps;
    const double new_hp_nats =
        log_base * (double)match_score * (double)obs_interior
        + model.ln_prob(b_code, left, right, (int)true_n, (int)obs_m, read_strand);
    return new_hp_nats - raw_hp_nats;
}

}  // namespace

double hp_alignment_nats_delta(const string& allele, const string& read,
                               const vector<AlignmentRun>& runs, const string& before_flank,
                               const string& after_flank, int read_strand,
                               const HomopolymerModel& model, double log_base,
                               int32_t match_score, const StringAlignerParams& aligner,
                               double insertion_gap_nats) {
    if (allele.empty() || model.max_n() < 2) {
        return 0.0;
    }
    // Fast path check before touching scratch buffers.
    if (runs.empty() && allele != read) {
        return 0.0;
    }

    thread_local HpDeltaScratch sc;
    const size_t a_size = allele.size();
    const size_t off0 = before_flank.size();
    const size_t off1 = off0 + a_size;
    sc.build_full(before_flank, allele, after_flank);
    const string& full = sc.full;
    const int max_n = model.max_n();

    // Fast path: exact match (allele == read, runs empty).
    if (runs.empty()) {
        double delta = 0.0;
        size_t f_beg = 0;
        while (f_beg < full.size()) {
            const char bc = full[f_beg];
            size_t f_end = f_beg + 1;
            while (f_end < full.size() && full[f_end] == bc) {
                ++f_end;
            }
            const int b_code = hp_base_code(bc);
            if (b_code >= 0 && f_end > off0 && f_beg < off1) {
                const size_t true_n = f_end - f_beg;
                if (true_n >= 2 && true_n <= (size_t)max_n) {
                    const int left = (f_beg > 0) ? hp_flank_code(full[f_beg - 1])
                                                 : HP_FLANK_UNKNOWN;
                    const int right = (f_end < full.size()) ? hp_flank_code(full[f_end])
                                                            : HP_FLANK_UNKNOWN;
                    delta += model.ln_prob(b_code, left, right, (int)true_n, (int)true_n,
                                           read_strand);
                }
            }
            f_beg = f_end;
        }
        return delta;
    }

    // Build per-allele state and per-boundary insertions from `runs` (first = allele, second = read).
    sc.state.assign(a_size, PosState::Match);
    sc.del_beg.resize(a_size);
    sc.del_end.resize(a_size);
    sc.ins_head.assign(a_size + 1, -1);
    sc.ins_nodes.clear();

    size_t ai = 0;
    size_t ri = 0;
    for (const AlignmentRun& run : runs) {
        switch (run.op) {
        case AlignmentOp::Match: {
            const size_t adv = std::min(run.length, a_size - ai);
            ai += adv;
            ri += adv;
            break;
        }
        case AlignmentOp::Mismatch: {
            const size_t adv = std::min(run.length, a_size - ai);
            for (size_t k = 0; k < adv; ++k) {
                sc.state[ai + k] = PosState::Mismatch;
            }
            ai += adv;
            ri += adv;
            break;
        }
        case AlignmentOp::Deletion: {
            const size_t db = ai;
            const size_t de = std::min(a_size, ai + run.length);
            for (size_t k = db; k < de; ++k) {
                sc.state[k] = PosState::Del;
                sc.del_beg[k] = db;
                sc.del_end[k] = de;
            }
            ai = de;
            break;
        }
        case AlignmentOp::Insertion: {
            const size_t bound = std::min(ai, a_size);
            const int32_t prev = sc.ins_head[bound];
            sc.ins_head[bound] = (int32_t)sc.ins_nodes.size();
            sc.ins_nodes.push_back({InsSlice{ri, run.length}, prev});
            ri += run.length;
            break;
        }
        }
    }
    if (ai != a_size || ri != read.size()) {
        return 0.0;
    }

    double delta = 0.0;
    size_t f_beg = 0;
    while (f_beg < full.size()) {
        const char bc = full[f_beg];
        size_t f_end = f_beg + 1;
        while (f_end < full.size() && full[f_end] == bc) {
            ++f_end;
        }
        const int b_code = hp_base_code(bc);
        if (b_code >= 0 && f_end > off0 && f_beg < off1) {
            const size_t true_n = f_end - f_beg;
            if (true_n >= 2 && true_n <= (size_t)max_n) {
                delta += score_hp_run_delta(full, read, f_beg, f_end, off0, off1, b_code, bc,
                                            read_strand, sc, model, log_base, match_score, aligner,
                                            insertion_gap_nats);
            }
        }
        f_beg = f_end;
    }
    return delta;
}

string polish_embedded_homopolymers(const string& candidate, const string& before_flank,
                                    const string& after_flank, const vector<string>& read_seqs,
                                    const vector<bool>& read_is_reverse,
                                    const HomopolymerModel& model, double min_gain_nats,
                                    size_t min_run_len, size_t anchor_len) {
    if (candidate.empty() || read_seqs.empty() || read_seqs.size() != read_is_reverse.size()
        || model.max_n() < 2) {
        return candidate;
    }

    const size_t off0 = before_flank.size();
    const size_t off1 = off0 + candidate.size();
    string full;
    full.reserve(off1 + after_flank.size());
    full += before_flank;
    full += candidate;
    full += after_flank;
    for (char& c : full) {
        c = upper_char(c);
    }

    // Upper-cased read sequences with shared flanks so anchors crossing candidate boundaries match.
    vector<string> reads_full;
    reads_full.reserve(read_seqs.size());
    for (const string& rseq : read_seqs) {
        string rf;
        rf.reserve(before_flank.size() + rseq.size() + after_flank.size());
        rf += before_flank;
        rf += rseq;
        rf += after_flank;
        for (char& c : rf) {
            c = upper_char(c);
        }
        reads_full.push_back(std::move(rf));
    }

    const int max_n = model.max_n();
    struct Replacement {
        size_t beg;
        size_t end;
        char bc;
        int len;
    };
    vector<Replacement> replacements;

    size_t f_beg = 0;
    while (f_beg < full.size()) {
        const char bc = full[f_beg];
        size_t f_end = f_beg + 1;
        while (f_end < full.size() && full[f_end] == bc) {
            ++f_end;
        }
        const int b_code = hp_base_code(bc);
        const size_t true_n = f_end - f_beg;
        if (b_code >= 0 && f_beg >= off0 && f_end <= off1 && true_n >= min_run_len
            && true_n <= (size_t)HP_MAX_RUN && model.covers(b_code, std::min((int)true_n, max_n))) {
            const int left = (f_beg > 0) ? hp_flank_code(full[f_beg - 1]) : HP_FLANK_UNKNOWN;
            const int right = (f_end < full.size()) ? hp_flank_code(full[f_end]) : HP_FLANK_UNKNOWN;
            const size_t l_anc_len = std::min(anchor_len, f_beg);
            const size_t r_anc_len = std::min(anchor_len, full.size() - f_end);
            if (l_anc_len >= 1 && r_anc_len >= 1) {
                const std::string_view left_anc(full.data() + f_beg - l_anc_len, l_anc_len);
                const std::string_view right_anc(full.data() + f_end, r_anc_len);
                const size_t expected_l_pos = f_beg - l_anc_len;

                vector<std::pair<int, int>> obs;
                obs.reserve(reads_full.size());
                vector<int> cand_lens;
                const int n_cur = (int)true_n;
                cand_lens.push_back(n_cur);

                for (size_t r = 0; r < reads_full.size(); ++r) {
                    const string& rf = reads_full[r];
                    const std::string_view rfv(rf);
                    // Find the occurrence of left_anc closest to expected_l_pos.
                    size_t best_pos = std::string_view::npos;
                    size_t best_dist = std::numeric_limits<size_t>::max();
                    size_t search_from = 0;
                    while (search_from + l_anc_len <= rfv.size()) {
                        const size_t pos = rfv.find(left_anc, search_from);
                        if (pos == std::string_view::npos) {
                            break;
                        }
                        const size_t dist =
                            (pos > expected_l_pos) ? (pos - expected_l_pos) : (expected_l_pos - pos);
                        if (dist < best_dist) {
                            best_dist = dist;
                            best_pos = pos;
                        }
                        search_from = pos + 1;
                    }
                    if (best_pos == std::string_view::npos) {
                        continue;
                    }
                    const size_t run_start = best_pos + l_anc_len;
                    size_t run_end = run_start;
                    while (run_end < rf.size() && rf[run_end] == bc) {
                        ++run_end;
                    }
                    if (run_end + r_anc_len > rfv.size()
                        || rfv.compare(run_end, r_anc_len, right_anc) != 0) {
                        continue;
                    }
                    const size_t obs_len = run_end - run_start;
                    if (obs_len > (size_t)HP_MAX_RUN) {
                        continue;
                    }
                    const int m = (int)obs_len;
                    const int strand = read_is_reverse[r] ? HP_STRAND_REV : HP_STRAND_FWD;
                    obs.emplace_back(m, strand);
                    if (m >= 2 && std::find(cand_lens.begin(), cand_lens.end(), m) == cand_lens.end()) {
                        cand_lens.push_back(m);
                    }
                }

                if (!obs.empty() && cand_lens.size() >= 2) {
                    auto score_len = [&](int cand_n) {
                        const int n_q = std::min(cand_n, max_n);
                        double ll = 0.0;
                        for (const auto& [m, strand] : obs) {
                            ll += model.ln_prob(b_code, left, right, n_q, m, strand);
                        }
                        return ll;
                    };
                    const double cur_ll = score_len(n_cur);
                    int best_n = n_cur;
                    double best_ll = cur_ll;
                    for (size_t ci = 1; ci < cand_lens.size(); ++ci) {
                        const double ll = score_len(cand_lens[ci]);
                        if (ll > best_ll) {
                            best_ll = ll;
                            best_n = cand_lens[ci];
                        }
                    }
                    if (best_n != n_cur && (best_ll - cur_ll) >= min_gain_nats) {
                        replacements.push_back({f_beg - off0, f_end - off0, bc, best_n});
                    }
                }
            }
        }
        f_beg = f_end;
    }

    if (replacements.empty()) {
        return candidate;
    }
    string polished;
    polished.reserve(candidate.size() + 16);
    size_t cursor = 0;
    for (const Replacement& rep : replacements) {
        polished.append(candidate, cursor, rep.beg - cursor);
        polished.append((size_t)rep.len, rep.bc);
        cursor = rep.end;
    }
    polished.append(candidate, cursor, candidate.size() - cursor);
    return polished;
}

}  // namespace vg

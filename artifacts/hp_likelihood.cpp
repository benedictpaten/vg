#include "hp_likelihood.hpp"
#include "hp_models_data.hpp"
#include "../src/alignment.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string_view>
#include <zlib.h>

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

/// Scan `seq` (from the end if `from_end`, else from the start) counting contiguous `bc` bases.
/// Returns true and sets `flank_out` if a non-`bc` anchor base is encountered.
bool scan_hp_run(std::string_view seq, char bc, bool from_end, size_t& count_out, int& flank_out,
                 size_t* anchor_off_out = nullptr) {
    const size_t n = seq.size();
    for (size_t step = 0; step < n; ++step) {
        const size_t idx = from_end ? (n - 1 - step) : step;
        const char c = upper_char(seq[idx]);
        if (c == bc) {
            ++count_out;
        } else {
            flank_out = hp_flank_code(c);
            if (anchor_off_out != nullptr) {
                *anchor_off_out = idx;
            }
            return true;
        }
    }
    return false;
}

/// Populate `out` from `core`, flank counts, and model coverage checks.
bool populate_pure_hp_site(const vector<string>& interiors, const PureHomopolymerCore& core,
                           size_t prefix_b, size_t suffix_b, int left_flank, int right_flank,
                           const HomopolymerModel& model, PureHomopolymerSite& out) {
    vector<int> lengths;
    lengths.reserve(interiors.size());
    for (const string& seq : interiors) {
        const size_t len = prefix_b + (seq.size() - core.prefix - core.suffix) + suffix_b;
        if (len < 2 || len > (size_t)std::numeric_limits<int>::max()
            || !model.covers(core.base, (int)len)) {
            return false;
        }
        lengths.push_back((int)len);
    }
    const size_t suf_start = interiors[0].size() - core.suffix;
    out.base = core.base;
    out.left = left_flank;
    out.right = right_flank;
    out.prefix = core.prefix;
    out.suffix = core.suffix;
    out.prefix_b = prefix_b;
    out.suffix_b = suffix_b;
    out.common_prefix.reserve(core.prefix);
    for (size_t i = 0; i < core.prefix; ++i) {
        out.common_prefix.push_back(upper_char(interiors[0][i]));
    }
    out.common_suffix.reserve(core.suffix);
    for (size_t i = suf_start; i < interiors[0].size(); ++i) {
        out.common_suffix.push_back(upper_char(interiors[0][i]));
    }
    out.allele_lengths = std::move(lengths);
    return true;
}

bool parse_csv_int(std::string_view s, int& out) {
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

bool parse_csv_double(std::string_view s, double& out) {
    if (s.empty()) {
        return false;
    }
    const string tmp(s);
    char* end = nullptr;
    out = std::strtod(tmp.c_str(), &end);
    return end == tmp.c_str() + tmp.size() && std::isfinite(out);
}

bool parse_csv_uint64(std::string_view s, uint64_t& out) {
    if (s.empty()) {
        return false;
    }
    uint64_t val = 0;
    for (char c : s) {
        if (c < '0' || c > '9') {
            return false;
        }
        const uint64_t d = (uint64_t)(c - '0');
        if (val > (std::numeric_limits<uint64_t>::max() - d) / 10) {
            return false;
        }
        val = val * 10 + d;
    }
    out = val;
    return true;
}

struct ParsedRow {
    int base = -1;
    int strand = -1;
    int left = HP_FLANK_UNKNOWN;
    int right = HP_FLANK_UNKNOWN;
    int n = 0;
    int m = 0;
    uint64_t count = 0;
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

size_t longest_homopolymer_run(const string& seq) {
    size_t best = 0;
    size_t i = 0;
    while (i < seq.size()) {
        const int b = hp_base_code(seq[i]);
        size_t j = i + 1;
        while (j < seq.size() && hp_base_code(seq[j]) == b) {
            ++j;
        }
        if (b >= 0) {
            best = std::max(best, j - i);
        }
        i = j;
    }
    return best;
}

bool has_homopolymer_run(const string& seq, size_t min_run) {
    if (min_run == 0) {
        return true;
    }
    return longest_homopolymer_run(seq) >= min_run;
}

namespace {

/// Line reader supporting both plain CSV and gzip-compressed `.csv.gz` model files.
struct ModelLineReader {
    gzFile gz = nullptr;
    char buf[4096];
    bool io_error = false;

    bool open(const string& path) {
        gz = gzopen(path.c_str(), "rb");
        io_error = false;
        return gz != nullptr;
    }
    bool close() {
        if (gz == nullptr) {
            return true;
        }
        const int rc = gzclose(gz);
        gz = nullptr;
        if (rc != Z_OK) {
            io_error = true;
            return false;
        }
        return true;
    }
    ~ModelLineReader() {
        if (gz != nullptr) {
            gzclose(gz);
        }
    }
    bool getline(string& out) {
        out.clear();
        while (gzgets(gz, buf, sizeof(buf)) != nullptr) {
            out += buf;
            if (!out.empty() && out.back() == '\n') {
                out.pop_back();
                if (!out.empty() && out.back() == '\r') {
                    out.pop_back();
                }
                return true;
            }
        }
        int errnum = Z_OK;
        (void)gzerror(gz, &errnum);
        if (errnum != Z_OK && errnum != Z_STREAM_END) {
            io_error = true;
            return false;
        }
        if (!out.empty() && out.back() == '\r') {
            out.pop_back();
        }
        return !out.empty();
    }
};

constexpr int rc_base(int b) {
    return b < 4 ? (3 - b) : b;
}

}  // namespace

shared_ptr<const HomopolymerModel> HomopolymerModel::load(const string& path, string& error_out) {
    error_out.clear();
    ModelLineReader in;
    if (!in.open(path)) {
        error_out = "failed to open homopolymer model: " + path;
        return nullptr;
    }

    string line;
    if (!in.getline(line)) {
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
    while (in.getline(line)) {
        ++line_no;
        if (line.empty()) {
            continue;
        }
        auto fail = [&](const char* msg) -> shared_ptr<const HomopolymerModel> {
            error_out = string(msg) + " line " + std::to_string(line_no) + " in " + path;
            return nullptr;
        };
        const std::string_view line_view(line);
        std::string_view fields[9];
        size_t pos = 0;
        for (int f = 0; f < 9; ++f) {
            const size_t comma = (f < 8) ? line_view.find(',', pos) : std::string_view::npos;
            if (f < 8 && comma == std::string_view::npos) {
                return fail("malformed homopolymer model");
            }
            fields[f] = (comma == std::string_view::npos) ? line_view.substr(pos)
                                                         : line_view.substr(pos, comma - pos);
            if (f < 8) {
                pos = comma + 1;
            }
        }
        if (fields[0].size() != 1 || fields[2].size() != 1 || fields[3].size() != 1) {
            return fail("invalid base/flank field on");
        }
        ParsedRow r;
        r.base = hp_base_code(fields[0][0]);
        if (r.base < 0) {
            return fail("invalid base on");
        }
        if (!parse_csv_int(fields[1], r.strand) || (r.strand != 0 && r.strand != 1)) {
            return fail("invalid strand on");
        }
        r.left = (fields[2][0] == '*') ? HP_FLANK_UNKNOWN : hp_base_code(fields[2][0]);
        r.right = (fields[3][0] == '*') ? HP_FLANK_UNKNOWN : hp_base_code(fields[3][0]);
        if ((fields[2][0] != '*' && r.left < 0) || (fields[3][0] != '*' && r.right < 0)) {
            return fail("invalid flank on");
        }
        if (!parse_csv_int(fields[4], r.n) || !parse_csv_int(fields[5], r.m) || r.n < 0 || r.m < 0
            || r.n > HP_MAX_RUN || r.m > HP_MAX_RUN) {
            return fail("run length out of range on");
        }
        if (fields[8].find(',') != std::string_view::npos) {
            return fail("extra column on");
        }
        if (!parse_csv_uint64(fields[6], r.count)) {
            return fail("invalid count on");
        }
        double prob = 0.0;
        if (!parse_csv_double(fields[7], prob) || prob < 0.0 || prob > 1.001) {
            return fail("invalid probability on");
        }
        if (!parse_csv_double(fields[8], r.log_db)) {
            return fail("invalid logProbabilityDb on");
        }
        max_n = std::max(max_n, r.n);
        max_m = std::max(max_m, r.m);
        rows.push_back(r);
    }

    const bool closed_ok = in.close();
    if (in.io_error || !closed_ok) {
        error_out = "I/O error or truncated stream reading homopolymer model: " + path;
        return nullptr;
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
    model->n_prior_counts_.assign(model->n_count_, 0);

    auto flank_char = [](int f) -> char {
        return f == HP_FLANK_UNKNOWN ? '*' : kBaseChars[f];
    };
    auto row_key_str = [&](int b, int st, int l, int r, int n) -> string {
        string out = "(";
        out += kBaseChars[b];
        out += ',';
        out += std::to_string(st);
        out += ',';
        out += flank_char(l);
        out += ',';
        out += flank_char(r);
        out += ',';
        out += std::to_string(n);
        out += ')';
        return out;
    };

    vector<uint8_t> seen(n_rows * model->m_count_, 0);
    for (const ParsedRow& r : rows) {
        const size_t ri = model->row_index(r.base, r.strand, r.left, r.right, r.n);
        const size_t cell = ri * model->m_count_ + (size_t)r.m;
        if (seen[cell]) {
            error_out = "duplicate homopolymer model entry (" + string(1, kBaseChars[r.base]) + ","
                        + std::to_string(r.strand) + "," + flank_char(r.left) + ","
                        + flank_char(r.right) + "," + std::to_string(r.n) + ","
                        + std::to_string(r.m) + ") in " + path;
            return nullptr;
        }
        seen[cell] = 1;
        model->present_[ri] = 1;
        const double ln_p = std::max(kMinLnProb, r.log_db * kDbToNats);
        model->table_[cell] = ln_p;
        if (r.left == HP_FLANK_UNKNOWN && r.right == HP_FLANK_UNKNOWN) {
            model->n_prior_counts_[(size_t)r.n] += r.count;
        }
    }
    for (int b = 0; b < kBases; ++b) {
        for (int st = 0; st < kStrands; ++st) {
            for (int n = 2; n <= max_n; ++n) {
                const size_t ri =
                    model->row_index(b, st, HP_FLANK_UNKNOWN, HP_FLANK_UNKNOWN, n);
                if (!model->present_[ri]) {
                    error_out = "incomplete homopolymer model: missing wildcard row "
                                + row_key_str(b, st, HP_FLANK_UNKNOWN, HP_FLANK_UNKNOWN, n)
                                + " in " + path;
                    return nullptr;
                }
            }
            for (int l = 0; l < kFlanks; ++l) {
                for (int r = 0; r < kFlanks; ++r) {
                    for (int n = 0; n <= max_n; ++n) {
                        const size_t ri = model->row_index(b, st, l, r, n);
                        if (!model->present_[ri]) {
                            continue;
                        }
                        const size_t base = ri * model->m_count_;
                        for (size_t m = 0; m < model->m_count_; ++m) {
                            if (!seen[base + m]) {
                                error_out = "incomplete homopolymer model row "
                                            + row_key_str(b, st, l, r, n) + " missing m="
                                            + std::to_string(m) + " in " + path;
                                return nullptr;
                            }
                        }
                    }
                }
            }
        }
    }

    return model;
}

shared_ptr<const HomopolymerModel> HomopolymerModel::builtin(const string& name,
                                                             string& error_out) {
    error_out.clear();
    const BuiltinHpModelData* entry = find_builtin_hp_model(name);
    if (entry == nullptr) {
        error_out = "unknown built-in homopolymer model: " + name;
        return nullptr;
    }
    vector<uint8_t> raw(entry->uncompressed_size);
    uLongf dest_len = static_cast<uLongf>(raw.size());
    const int zrc = uncompress(raw.data(), &dest_len, entry->compressed,
                               static_cast<uLong>(entry->compressed_size));
    if (zrc != Z_OK || dest_len != entry->uncompressed_size || raw.size() < 16
        || std::memcmp(raw.data(), "HPM2", 4) != 0) {
        error_out = "failed to decompress built-in homopolymer model: " + name;
        return nullptr;
    }
    auto read_u16 = [&](size_t off) -> uint16_t {
        return (uint16_t)raw[off] | ((uint16_t)raw[off + 1] << 8);
    };
    auto read_u32 = [&](size_t off) -> uint32_t {
        return (uint32_t)raw[off] | ((uint32_t)raw[off + 1] << 8)
               | ((uint32_t)raw[off + 2] << 16) | ((uint32_t)raw[off + 3] << 24);
    };
    auto read_u64 = [&](size_t off) -> uint64_t {
        uint64_t v = 0;
        for (int i = 0; i < 8; ++i) {
            v |= (uint64_t)raw[off + (size_t)i] << (i * 8);
        }
        return v;
    };
    const int max_n = read_u16(4);
    const int max_m = read_u16(6);
    const uint32_t num_rows = read_u32(8);
    const size_t n_count = (size_t)max_n + 1;
    const size_t m_count = (size_t)max_m + 1;
    const size_t prior_bytes = n_count * sizeof(uint64_t);
    const size_t row_bytes = 4 + m_count;
    if (max_n < 2 || raw.size() != 16 + prior_bytes + (size_t)num_rows * row_bytes) {
        error_out = "corrupt built-in homopolymer model header: " + name;
        return nullptr;
    }

    auto model = std::make_shared<HomopolymerModel>();
    model->max_n_ = max_n;
    model->max_m_ = max_m;
    model->n_count_ = n_count;
    model->m_count_ = m_count;
    const size_t n_rows = (size_t)kBases * kStrands * kFlanks * kFlanks * n_count;
    model->present_.assign(n_rows, 0);
    model->table_.assign(n_rows * m_count, kMinLnProb);
    model->n_prior_counts_.assign(n_count, 0);
    for (size_t n = 0; n < n_count; ++n) {
        model->n_prior_counts_[n] = read_u64(16 + n * sizeof(uint64_t));
    }

    size_t off = 16 + prior_bytes;
    for (uint32_t i = 0; i < num_rows; ++i, off += row_bytes) {
        const int b = raw[off];
        const int l = raw[off + 1];
        const int r = raw[off + 2];
        const int n = raw[off + 3];
        if (b >= kBases || l >= kFlanks || r >= kFlanks || n > max_n) {
            error_out = "corrupt built-in homopolymer model row: " + name;
            return nullptr;
        }
        const size_t ri0 = model->row_index(b, 0, l, r, n);
        const size_t ri1 = model->row_index(rc_base(b), 1, rc_base(r), rc_base(l), n);
        model->present_[ri0] = 1;
        model->present_[ri1] = 1;
        const uint8_t* qrow = raw.data() + off + 4;
        for (size_t m = 0; m < m_count; ++m) {
            const double ln_p = std::max(kMinLnProb, -0.25 * (double)qrow[m] * kDbToNats);
            model->table_[ri0 * m_count + m] = ln_p;
            model->table_[ri1 * m_count + m] = ln_p;
        }
    }
    return model;
}

string HomopolymerModel::to_shasta2_csv() const {
    static constexpr char kFlankChars[5] = {'A', 'C', 'G', 'T', '*'};
    string out;
    out.reserve(64 + (size_t)max_n_ * 512);
    out += "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
    // Emit each `n`'s pooled `(*, *)` prior count once (on `m == min(n, max_m)` of the first
    // present `(*, *)` row for that `n`) so plegma's pooled P(n) survives the round trip.
    vector<uint8_t> prior_emitted(n_count_, 0);
    char line[160];
    for (int b = 0; b < kBases; ++b) {
        for (int s = 0; s < kStrands; ++s) {
            for (int l = 0; l < kFlanks; ++l) {
                for (int r = 0; r < kFlanks; ++r) {
                    const bool is_star = (l == HP_FLANK_UNKNOWN && r == HP_FLANK_UNKNOWN);
                    for (int n = 0; n <= max_n_; ++n) {
                        const size_t ri = row_index(b, s, l, r, n);
                        if (present_[ri] == 0) {
                            continue;
                        }
                        const bool emit_prior = is_star && prior_emitted[(size_t)n] == 0;
                        const size_t prior_m = std::min((size_t)n, m_count_ - 1);
                        if (emit_prior) {
                            prior_emitted[(size_t)n] = 1;
                        }
                        const uint64_t total_prior =
                            ((size_t)n < n_prior_counts_.size()) ? n_prior_counts_[(size_t)n] : 0;
                        const size_t base_off = ri * m_count_;
                        for (size_t m = 0; m < m_count_; ++m) {
                            const double ln_p = table_[base_off + m];
                            const double prob = std::exp(ln_p);
                            const double db = ln_p / kDbToNats;
                            const uint64_t cnt = (emit_prior && m == prior_m) ? total_prior : 0;
                            const int len = std::snprintf(
                                line, sizeof(line), "%c,%d,%c,%c,%d,%zu,%llu,%.6g,%.4f\n",
                                kBaseChars[b], s, kFlankChars[l], kFlankChars[r], n, m,
                                (unsigned long long)cnt, prob, db);
                            if (len > 0) {
                                out.append(line, (size_t)len);
                            }
                        }
                    }
                }
            }
        }
    }
    return out;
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
    const char bc = kBaseChars[core.base];
    const std::string_view interior0(interiors[0]);
    const size_t suf_start = interior0.size() - core.suffix;

    size_t prefix_b = 0;
    int left_flank = HP_FLANK_UNKNOWN;
    if (!scan_hp_run(interior0.substr(0, core.prefix), bc, true, prefix_b, left_flank)) {
        scan_hp_run(before_flank, bc, true, prefix_b, left_flank);
    }

    size_t suffix_b = 0;
    int right_flank = HP_FLANK_UNKNOWN;
    if (!scan_hp_run(interior0.substr(suf_start), bc, false, suffix_b, right_flank)) {
        scan_hp_run(after_flank, bc, false, suffix_b, right_flank);
    }

    populate_pure_hp_site(interiors, core, prefix_b, suffix_b, left_flank, right_flank, model, out);
    return out;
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
    const optional<int> mid = measure_pure_homopolymer_span(
        site.base, std::string_view(read_interior.data() + site.prefix, mid_end - site.prefix));
    if (!mid.has_value()) {
        return std::nullopt;
    }
    const size_t len = site.prefix_b + (size_t)*mid + site.suffix_b;
    if (len > (size_t)std::numeric_limits<int>::max()) {
        return std::nullopt;
    }
    return (int)len;
}

optional<int> measure_pure_homopolymer_span(int base, std::string_view span) {
    if (base < 0 || base >= 4 || span.size() > (size_t)std::numeric_limits<int>::max()) {
        return std::nullopt;
    }
    const char bc = kBaseChars[base];
    for (const char c : span) {
        if (upper_char(c) != bc) {
            return std::nullopt;
        }
    }
    return (int)span.size();
}

double score_pure_homopolymer_allele(const HomopolymerModel& model,
                                     const PureHomopolymerSite& site, size_t allele_idx,
                                     int obs_m, int read_strand) {
    return model.ln_prob(site.base, site.left, site.right, site.allele_lengths[allele_idx], obs_m,
                         read_strand);
}

void score_pure_homopolymer_row(const HomopolymerModel& model, const PureHomopolymerSite& site,
                                int obs_m, int read_strand, vector<double>& row) {
    for (size_t a = 0; a < row.size(); ++a) {
        row[a] = score_pure_homopolymer_allele(model, site, a, obs_m, read_strand);
    }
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
        found = scan_hp_run(seq, bc, go_left, out.run_bases, out.flank_code, &out.anchor_off);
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
    const size_t p = core.prefix;
    const size_t s = core.suffix;
    const char bc = kBaseChars[core.base];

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

    if (!populate_pure_hp_site(interiors, core, left.run_bases, right.run_bases, left.flank_code,
                               right.flank_code, model, out.hp)) {
        return out;
    }
    if (left.run_bases == 0 && right.run_bases == 0) {
        // Neither `start` nor `end` holds any homopolymer bases; interior measurement suffices.
        return out;
    }
    out.left_chain = std::move(left.chain);
    out.right_chain = std::move(right.chain);
    out.left_anchor_off = left.anchor_off;
    out.right_anchor_off = right.anchor_off;
    out.left_anchor_boundary = left.anchor_boundary;
    out.right_anchor_boundary = right.anchor_boundary;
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

namespace {

string walk_linear_flank(const HandleGraph& graph, handle_t anchor, bool go_left, size_t min_bases,
                         size_t max_nodes) {
    vector<string> parts;
    vector<handle_t> visited;
    parts.push_back(graph.get_sequence(anchor));
    visited.push_back(anchor);
    size_t total = parts.back().size();
    handle_t cur = anchor;
    while (total < min_bases && visited.size() < max_nodes) {
        if (graph.get_degree(cur, go_left) != 1) {
            break;
        }
        handle_t next;
        size_t seen = 0;
        graph.follow_edges(cur, go_left, [&](const handle_t& h) {
            next = h;
            ++seen;
        });
        if (seen != 1 || graph.get_degree(next, !go_left) != 1
            || std::find(visited.begin(), visited.end(), next) != visited.end()) {
            break;
        }
        visited.push_back(next);
        parts.push_back(graph.get_sequence(next));
        total += parts.back().size();
        cur = next;
    }
    if (parts.size() == 1) {
        return std::move(parts[0]);
    }
    string out;
    out.reserve(total);
    if (go_left) {
        for (size_t i = parts.size(); i > 0; --i) {
            out += parts[i - 1];
        }
    } else {
        for (const string& part : parts) {
            out += part;
        }
    }
    return out;
}

}  // namespace

string linear_flank_before(const HandleGraph& graph, handle_t start, size_t min_bases,
                           size_t max_nodes) {
    return walk_linear_flank(graph, start, true, min_bases, max_nodes);
}

string linear_flank_after(const HandleGraph& graph, handle_t end, size_t min_bases,
                          size_t max_nodes) {
    return walk_linear_flank(graph, end, false, min_bases, max_nodes);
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

    const size_t true_n = f_end - f_beg;
    const int clamped_n = std::min<int>((int)true_n, model.max_n());
    const int left = (f_beg > 0) ? hp_flank_code(full[f_beg - 1]) : HP_FLANK_UNKNOWN;
    const int right = (f_end < full.size()) ? hp_flank_code(full[f_end]) : HP_FLANK_UNKNOWN;
    // Every non-HP-length early return keeps the ln P(n|n) baseline so substitutions, cross-edge
    // deletions, and interior non-run insertions (including Del+Ins under gap_open=1, gap_extend=1)
    // never gain a free -ln P(n|n) bonus over an exact match.
    const double baseline = model.ln_prob(b_code, left, right, clamped_n, clamped_n, read_strand);

    bool has_del = false;
    for (size_t p = a_beg; p < a_end; ++p) {
        if (sc.state[p] == PosState::Mismatch) {
            return baseline;
        }
        if (sc.state[p] == PosState::Del) {
            has_del = true;
            if (sc.del_beg[p] < a_beg || sc.del_end[p] > a_end) {
                return baseline;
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
                // Under gap_open=1, gap_extend=1, a substitution at any position in the run
                // (including start/end after left-alignment) can split into a Del inside the run
                // plus a non-run Ins at k == a_beg or k == a_end.
                if (has_del || (k > a_beg && k < a_end)) {
                    return baseline;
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
    const size_t a_len = a_end - a_beg;
    const double raw_hp_nats =
        log_base * 0.5
            * ((double)match_score * (double)(a_len + obs_interior) - (double)gap_cost_sum)
        + insertion_gap_nats * (double)num_ins_gaps;
    const double new_hp_nats =
        log_base * (double)match_score * (double)obs_interior
        + model.ln_prob(b_code, left, right, clamped_n, (int)obs_m, read_strand);
    return new_hp_nats - raw_hp_nats;
}

template <typename Fn>
void for_each_hp_run(const string& full, size_t off0, size_t off1, Fn&& fn) {
    size_t f_beg = 0;
    while (f_beg < full.size()) {
        const char bc = full[f_beg];
        size_t f_end = f_beg + 1;
        while (f_end < full.size() && full[f_end] == bc) {
            ++f_end;
        }
        const int b_code = hp_base_code(bc);
        if (b_code >= 0 && f_end >= off0 && f_beg <= off1) {
            const size_t true_n = f_end - f_beg;
            if (true_n >= 2) {
                fn(f_beg, f_end, b_code, bc, true_n);
            }
        }
        f_beg = f_end;
    }
}

}  // namespace

double hp_alignment_nats_delta(const string& allele, const string& read,
                               const vector<AlignmentRun>& runs, const string& before_flank,
                               const string& after_flank, int read_strand,
                               const HomopolymerModel& model, double log_base,
                               int32_t match_score, const StringAlignerParams& aligner,
                               double insertion_gap_nats) {
    if (model.max_n() < 2) {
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
        for_each_hp_run(full, off0, off1,
                        [&](size_t f_beg, size_t f_end, int b_code, char /*bc*/, size_t true_n) {
                            const int clamped_n = std::min<int>((int)true_n, max_n);
                            const int left = (f_beg > 0) ? hp_flank_code(full[f_beg - 1])
                                                         : HP_FLANK_UNKNOWN;
                            const int right = (f_end < full.size()) ? hp_flank_code(full[f_end])
                                                                    : HP_FLANK_UNKNOWN;
                            delta += model.ln_prob(b_code, left, right, clamped_n, clamped_n,
                                                   read_strand);
                        });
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
    for_each_hp_run(full, off0, off1,
                    [&](size_t f_beg, size_t f_end, int b_code, char bc, size_t /*true_n*/) {
                        delta += score_hp_run_delta(full, read, f_beg, f_end, off0, off1, b_code,
                                                    bc, read_strand, sc, model, log_base,
                                                    match_score, aligner, insertion_gap_nats);
                    });
    return delta;
}

}  // namespace vg

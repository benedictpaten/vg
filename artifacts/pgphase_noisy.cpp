#include "pgphase_noisy.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <string>

namespace vg {
namespace pgphase_noisy {
namespace {

constexpr int kWlen = 3;
constexpr int kWtot = 1 << (kWlen << 1);  // 64
constexpr int kWmsk = kWtot - 1;          // 63

const std::array<uint8_t, 256>& nt4_table() {
    static const std::array<uint8_t, 256> table = [] {
        std::array<uint8_t, 256> t;
        t.fill(4);
        const char* acgt = "ACGT";
        for (int k = 0; k < 4; ++k) {
            t[static_cast<unsigned char>(acgt[k])] = static_cast<uint8_t>(k);
            t[static_cast<unsigned char>(acgt[k] + 32)] = static_cast<uint8_t>(k);
        }
        return t;
    }();
    return table;
}

const std::array<uint8_t, 256>& upper_table() {
    static const std::array<uint8_t, 256> table = [] {
        std::array<uint8_t, 256> t;
        for (int i = 0; i < 256; ++i) {
            t[static_cast<size_t>(i)] =
                (i >= 'a' && i <= 'z') ? static_cast<uint8_t>(i - 32) : static_cast<uint8_t>(i);
        }
        return t;
    }();
    return table;
}

void merge_intervals_in_place(std::vector<Interval>& intervals) {
    if (intervals.empty()) {
        return;
    }
    if (intervals.size() == 1) {
        if (intervals[0].end <= intervals[0].beg) {
            intervals.clear();
        }
        return;
    }
    std::sort(intervals.begin(), intervals.end(), [](const Interval& a, const Interval& b) {
        if (a.beg != b.beg) {
            return a.beg < b.beg;
        }
        return a.end < b.end;
    });
    size_t write = 0;
    for (const Interval& iv : intervals) {
        if (iv.end <= iv.beg) {
            continue;
        }
        if (write > 0 && iv.beg <= intervals[write - 1].end) {
            intervals[write - 1].end = std::max(intervals[write - 1].end, iv.end);
        } else {
            intervals[write++] = iv;
        }
    }
    intervals.resize(write);
}

struct Perfect {
    int start = 0;
    int finish = 0;
    int r = 0;
    int l = 0;
};

struct SdustWalk {
    std::vector<int> w;
    int w_front = 0;
    int w_count = 0;
    std::array<int32_t, kWtot> cw{};
    std::array<int32_t, kWtot> cv{};
    std::array<int32_t, kWtot> c{};
    int rw = 0;
    int rv = 0;
    int big_l = 0;
    std::vector<Perfect> perfect;

    SdustWalk() : w(64, 0) {}

    void reset() {
        w_front = 0;
        w_count = 0;
        cw.fill(0);
        cv.fill(0);
        rw = 0;
        rv = 0;
        big_l = 0;
        perfect.clear();
    }

    int at(int i) const {
        return w[(w_front + i) & static_cast<int>(w.size() - 1)];
    }

    void push(int t) {
        if (w_count == static_cast<int>(w.size())) {
            std::vector<int> bigger(w.size() * 2, 0);
            for (int i = 0; i < w_count; ++i) {
                bigger[i] = at(i);
            }
            w.swap(bigger);
            w_front = 0;
        }
        w[(w_front + w_count) & static_cast<int>(w.size() - 1)] = t;
        ++w_count;
    }

    int shift() {
        const int s = w[w_front];
        w_front = (w_front + 1) & static_cast<int>(w.size() - 1);
        --w_count;
        return s;
    }

    void shift_window(int t, int threshold, int window) {
        if (w_count >= window - kWlen + 1) {
            const int s = shift();
            const int cws = --cw[s];
            rw -= cws;
            if (big_l > w_count) {
                --big_l;
                const int cvs = --cv[s];
                rv -= cvs;
            }
        }
        push(t);
        ++big_l;
        const int cwt = cw[t];
        rw += cwt;
        cw[t] = static_cast<int32_t>(cwt + 1);
        const int cvt = cv[t];
        rv += cvt;
        cv[t] = static_cast<int32_t>(cvt + 1);
        if ((cvt + 1) * 10 > (threshold << 1)) {
            for (;;) {
                const int s = at(w_count - big_l);
                const int cvs = --cv[s];
                rv -= cvs;
                --big_l;
                if (s == t) {
                    break;
                }
            }
        }
    }

    void save(int start, std::vector<Interval>& emitted_out) {
        if (perfect.empty() || perfect.back().start >= start) {
            return;
        }
        emitted_out.push_back(Interval{perfect.back().start, perfect.back().finish});
        while (!perfect.empty() && perfect.back().start < start) {
            perfect.pop_back();
        }
    }

    void find_perfect(int threshold, int start) {
        c = cv;
        int r = rv;
        int max_r = 0;
        int max_l = 0;
        for (int i = w_count - big_l - 1; i >= 0; --i) {
            const int t = at(i);
            const int ct = c[t];
            r += ct;
            c[t] = static_cast<int32_t>(ct + 1);
            const int new_r = r;
            const int new_l = w_count - i - 1;
            if (new_r * 10 > threshold * new_l) {
                size_t j = 0;
                while (j < perfect.size() && perfect[j].start >= i + start) {
                    const Perfect& p = perfect[j];
                    if (max_r == 0 || p.r * max_l > max_r * p.l) {
                        max_r = p.r;
                        max_l = p.l;
                    }
                    ++j;
                }
                if (max_r == 0 || new_r * max_l >= max_r * new_l) {
                    max_r = new_r;
                    max_l = new_l;
                    perfect.insert(perfect.begin() + static_cast<std::ptrdiff_t>(j),
                                   Perfect{i + start, w_count + (kWlen - 1) + start, new_r, new_l});
                }
            }
        }
    }

    void run(std::string_view seq, int threshold, int window, std::vector<Interval>& emitted_out) {
        reset();
        const auto& nt4 = nt4_table();
        const int n = static_cast<int>(seq.size());
        int l = 0;
        int t = 0;
        for (int i = 0; i <= n; ++i) {
            const uint8_t b = (i < n) ? nt4[static_cast<unsigned char>(seq[i])] : 4;
            if (b < 4) {
                ++l;
                t = ((t << 2) | b) & kWmsk;
                if (l >= kWlen) {
                    const int start = (l - window > 0 ? l - window : 0) + (i + 1 - l);
                    save(start, emitted_out);
                    shift_window(t, threshold, window);
                    if (rw * 10 > big_l * threshold) {
                        find_perfect(threshold, start);
                    }
                }
            } else {
                int start = (l - window + 1 > 0 ? l - window + 1 : 0) + (i + 1 - l);
                while (!perfect.empty()) {
                    save(start, emitted_out);
                    ++start;
                }
                l = 0;
                t = 0;
            }
        }
    }
};

void sdust_intervals_into(std::string_view seq, int threshold, int window,
                          std::vector<Interval>& out) {
    // At least kWlen + 1 bases are needed for two 3-mers to appear (rw > 0).
    if (seq.size() <= static_cast<size_t>(kWlen) || window < kWlen) {
        return;
    }
    thread_local SdustWalk walk;
    walk.run(seq, threshold, window, out);
}

void tandem_tracts_into(std::string_view seq,
                        int max_period,
                        int min_len,
                        int max_len,
                        int pad,
                        int min_copies,
                        std::vector<Interval>& out) {
    const int n = static_cast<int>(seq.size());
    if (n < min_len || max_period < 1) {
        return;
    }
    const auto& up = upper_table();
    const char* data = seq.data();
    for (int period = 1; period <= max_period; ++period) {
        int i = period;
        while (i < n) {
            const uint8_t ci = up[static_cast<unsigned char>(data[i])];
            if (ci == 'N' || ci != up[static_cast<unsigned char>(data[i - period])]) {
                ++i;
                continue;
            }
            int j = i + 1;
            while (j < n) {
                const uint8_t cj = up[static_cast<unsigned char>(data[j])];
                if (cj == 'N' || cj != up[static_cast<unsigned char>(data[j - period])]) {
                    break;
                }
                ++j;
            }
            const int length = j - i + period;
            if (length >= min_len && length >= min_copies * period && length <= max_len) {
                const int beg = std::max(0, i - period - pad);
                const int end = std::min(n, j + pad);
                out.push_back(Interval{beg, end});
            }
            i = j;
        }
    }
}

}  // namespace

std::vector<Interval> tandem_repeat_intervals(std::string_view seq,
                                              int max_period,
                                              int min_len,
                                              int max_len,
                                              int min_copies,
                                              int pad) {
    std::vector<Interval> combined;
    tandem_tracts_into(seq, max_period, min_len, max_len, pad, min_copies, combined);
    merge_intervals_in_place(combined);
    return combined;
}

std::pair<size_t, size_t> leading_tandem_repeat(std::string_view seq,
                                                int max_period,
                                                size_t min_len) {
    const auto& up = upper_table();
    size_t period = 0;
    for (int p = 1; p <= max_period; ++p) {
        const size_t ps = static_cast<size_t>(p);
        const size_t need = std::max(2 * ps, min_len);
        if (seq.size() < need) {
            continue;
        }
        bool ok = true;
        for (size_t i = ps; i < need; ++i) {
            const uint8_t a = up[static_cast<unsigned char>(seq[i])];
            const uint8_t b = up[static_cast<unsigned char>(seq[i - ps])];
            if (a == 'N' || a != b) {
                ok = false;
                break;
            }
        }
        if (ok) {
            period = ps;
            break;
        }
    }
    if (period == 0) {
        return {0, 0};
    }
    size_t run_len = period;
    while (run_len < seq.size()) {
        const uint8_t a = up[static_cast<unsigned char>(seq[run_len])];
        const uint8_t b = up[static_cast<unsigned char>(seq[run_len - period])];
        if (a == 'N' || a != b) {
            break;
        }
        ++run_len;
    }
    return {period, run_len};
}

std::vector<Interval> extension_intervals(std::string_view seq,
                                          int sdust_t,
                                          int sdust_w,
                                          int max_period,
                                          int min_len,
                                          int max_len) {
    std::vector<Interval> combined;
    sdust_intervals_into(seq, sdust_t, sdust_w, combined);
    tandem_tracts_into(seq, max_period, min_len, max_len, 1, 3, combined);
    merge_intervals_in_place(combined);
    return combined;
}

Interval widen_interval(const std::vector<Interval>& intervals, int beg, int end) {
    int out_beg = beg;
    int out_end = end;
    for (const Interval& iv : intervals) {
        if (iv.beg >= end) {
            break;
        }
        if (iv.end > beg) {
            out_beg = std::min(out_beg, iv.beg);
            out_end = std::max(out_end, iv.end);
        }
    }
    return Interval{out_beg, out_end};
}

namespace {

std::vector<Interval>::const_iterator start_gap_scan(const std::vector<Interval>& intervals,
                                                     int lo, int hi, int& prev_end_out) {
    prev_end_out = lo;
    auto it = std::lower_bound(intervals.begin(), intervals.end(), lo,
                               [](const Interval& iv, int val) { return iv.beg < val; });
    if (it != intervals.begin()) {
        const auto prev = std::prev(it);
        if (prev->end > lo) {
            prev_end_out = std::min(hi, prev->end);
        }
    }
    return it;
}

}  // namespace

bool has_uncovered_stretch(const std::vector<Interval>& intervals,
                           int lo,
                           int hi,
                           int min_len) {
    if (min_len <= 0) {
        return hi > lo;
    }
    if (hi - lo < min_len) {
        return false;
    }
    int prev_end = lo;
    auto it = start_gap_scan(intervals, lo, hi, prev_end);
    while (it != intervals.end() && it->beg < hi) {
        if (it->beg > prev_end && it->beg - prev_end >= min_len) {
            return true;
        }
        prev_end = std::max(prev_end, it->end);
        if (prev_end >= hi) {
            return false;
        }
        ++it;
    }
    return (hi - prev_end) >= min_len;
}

}  // namespace pgphase_noisy
}  // namespace vg

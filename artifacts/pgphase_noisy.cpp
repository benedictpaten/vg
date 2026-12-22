#include "pgphase_noisy.hpp"

#include <algorithm>
#include <array>
#include <cctype>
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
    std::vector<Interval> emitted;

    SdustWalk() : w(64, 0) {}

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

    void save(int start) {
        if (perfect.empty() || perfect.back().start >= start) {
            return;
        }
        emitted.push_back(Interval{perfect.back().start, perfect.back().finish});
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

    void run(std::string_view seq, int threshold, int window) {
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
                    save(start);
                    shift_window(t, threshold, window);
                    if (rw * 10 > big_l * threshold) {
                        find_perfect(threshold, start);
                    }
                }
            } else {
                int start = (l - window + 1 > 0 ? l - window + 1 : 0) + (i + 1 - l);
                while (!perfect.empty()) {
                    save(start);
                    ++start;
                }
                l = 0;
                t = 0;
            }
        }
    }
};

}  // namespace

std::vector<Interval> merge_intervals(std::vector<Interval> intervals) {
    if (intervals.empty()) {
        return intervals;
    }
    std::sort(intervals.begin(), intervals.end(), [](const Interval& a, const Interval& b) {
        if (a.beg != b.beg) {
            return a.beg < b.beg;
        }
        return a.end < b.end;
    });
    std::vector<Interval> out;
    out.reserve(intervals.size());
    for (const Interval& iv : intervals) {
        if (iv.end <= iv.beg) {
            continue;
        }
        if (!out.empty() && iv.beg <= out.back().end) {
            out.back().end = std::max(out.back().end, iv.end);
        } else {
            out.push_back(iv);
        }
    }
    return out;
}

std::vector<Interval> sdust_intervals(std::string_view seq, int threshold, int window) {
    if (seq.size() < static_cast<size_t>(kWlen) || window < kWlen) {
        return {};
    }
    SdustWalk walk;
    walk.run(seq, threshold, window);
    return merge_intervals(std::move(walk.emitted));
}

std::vector<Interval> tandem_tracts(std::string_view seq,
                                    int max_period,
                                    int min_len,
                                    int max_len,
                                    int pad) {
    const int n = static_cast<int>(seq.size());
    if (n < min_len || max_period < 1) {
        return {};
    }
    std::string upper(seq.size(), '\0');
    for (size_t i = 0; i < seq.size(); ++i) {
        const unsigned char c = static_cast<unsigned char>(seq[i]);
        upper[i] = (c >= 'a' && c <= 'z') ? static_cast<char>(c - 32) : static_cast<char>(c);
    }

    std::vector<Interval> raw;
    for (int period = 1; period <= max_period; ++period) {
        int i = period;
        while (i < n) {
            if (upper[i] == 'N' || upper[i] != upper[i - period]) {
                ++i;
                continue;
            }
            int j = i + 1;
            while (j < n && upper[j] != 'N' && upper[j] == upper[j - period]) {
                ++j;
            }
            const int length = j - i + period;
            if (length >= min_len && length >= 3 * period && length <= max_len) {
                const int beg = std::max(0, i - period - pad);
                const int end = std::min(n, j + pad);
                raw.push_back(Interval{beg, end});
            }
            i = j;
        }
    }
    return merge_intervals(std::move(raw));
}

std::vector<Interval> extension_intervals(std::string_view seq,
                                          int sdust_t,
                                          int sdust_w,
                                          int max_period,
                                          int min_len,
                                          int max_len) {
    std::vector<Interval> combined = sdust_intervals(seq, sdust_t, sdust_w);
    std::vector<Interval> tracts = tandem_tracts(seq, max_period, min_len, max_len, 1);
    combined.insert(combined.end(), tracts.begin(), tracts.end());
    return merge_intervals(std::move(combined));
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

int widest_gap_middle(const std::vector<Interval>& tight, int lo, int hi) {
    if (hi <= lo) {
        return -1;
    }
    int best = -1;
    int width = 0;
    int prev_end = lo;
    auto it = std::lower_bound(tight.begin(), tight.end(), lo,
                               [](const Interval& iv, int val) { return iv.beg < val; });
    if (it != tight.begin()) {
        const auto prev = std::prev(it);
        if (prev->end > lo) {
            prev_end = std::min(hi, prev->end);
        }
    }
    while (it != tight.end() && it->beg <= hi) {
        if (it->beg > prev_end) {
            const int ga = prev_end;
            const int gb = std::min(hi, it->beg);
            const int w = gb - ga;
            if (w > width) {
                width = w;
                best = ga + (w - 1) / 2;
            }
        }
        prev_end = std::max(prev_end, it->end);
        if (prev_end >= hi) {
            break;
        }
        ++it;
    }
    if (hi > prev_end) {
        const int w = hi - prev_end;
        if (w > width) {
            best = prev_end + (w - 1) / 2;
        }
    }
    return best;
}

bool is_split_flank_clean(const std::vector<Interval>& intervals,
                          int pos,
                          int split_flank) {
    const int lo = pos - split_flank;
    const int hi = pos + split_flank;
    auto it = std::lower_bound(intervals.begin(), intervals.end(), hi,
                               [](const Interval& iv, int val) { return iv.beg < val; });
    if (it == intervals.begin()) {
        return true;
    }
    return std::prev(it)->end <= lo;
}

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
    auto it = std::lower_bound(intervals.begin(), intervals.end(), lo,
                               [](const Interval& iv, int val) { return iv.beg < val; });
    if (it != intervals.begin()) {
        const auto prev = std::prev(it);
        if (prev->end > lo) {
            prev_end = std::min(hi, prev->end);
        }
    }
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

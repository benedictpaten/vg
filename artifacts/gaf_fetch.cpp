#include "gaf_fetch.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace vg {

using namespace std;

namespace {

/// The most node IDs between two ranges that are looked up together, in the tabix index or in one
/// gaf-base query.
///
/// A site whose nodes are scattered over a wide span of IDs then costs a few lookups rather than
/// one per range, without reading every record in the whole span.
constexpr nid_t TABIX_RUN_GAP = 1000;

} // namespace

const char* find_path_column(const char* line, const char* stop) {
    const char* path = line;
    for (int column = 1; column < 6; ++column) {
        path = (const char*)memchr(path, '\t', stop - path);
        if (path == nullptr) {
            return nullptr;
        }
        ++path;
    }
    return path;
}

bool scan_plain_path(const char* path, const char* path_end,
                     const vector<pair<nid_t, nid_t>>& merged, NodeInterval& interval,
                     bool& may_touch) {
    const char* p = path;
    const bool single_range = merged.size() == 1;
    const nid_t single_lo = single_range ? merged[0].first : 0;
    const nid_t single_hi = single_range ? merged[0].second : 0;
    int64_t lowest = interval.lowest;
    int64_t highest = interval.highest;
    while (p < path_end) {
        const char orient = *p;
        // A leading zero is not plain, since strtoll's base 0 would read the ID as octal.
        if ((orient != '>' && orient != '<') || p + 1 >= path_end) {
            return false;
        }
        unsigned digit = (unsigned)(unsigned char)p[1] - '0';
        if (digit >= 10u ||
            (digit == 0 && p + 2 < path_end && (unsigned)((unsigned char)p[2] - '0') < 10u)) {
            return false;
        }
        int64_t id = (int64_t)digit;
        p += 2;
        while (p < path_end) {
            digit = (unsigned)(unsigned char)*p - '0';
            if (digit >= 10u) {
                break;
            }
            id = id * 10 + (int64_t)digit;
            ++p;
        }
        if (lowest == -1) {
            lowest = id;
            highest = id;
        } else {
            if (id < lowest) lowest = id;
            if (id > highest) highest = id;
        }
        if (!may_touch) {
            may_touch = single_range
                ? (id >= single_lo && id <= single_hi)
                : WindowedSiteReadSource::in_ranges((nid_t)id, merged);
        }
    }
    interval.lowest = lowest;
    interval.highest = highest;
    return true;
}

uint64_t micros_since(std::chrono::steady_clock::time_point start) {
    return (uint64_t)std::chrono::duration_cast<std::chrono::microseconds>(
        std::chrono::steady_clock::now() - start).count();
}

vector<pair<nid_t, nid_t>> nearby_runs(const vector<pair<nid_t, nid_t>>& merged) {
    vector<pair<nid_t, nid_t>> runs;
    for (const auto& range : merged) {
        if (!runs.empty() && range.first <= runs.back().second + TABIX_RUN_GAP) {
            runs.back().second = max(runs.back().second, range.second);
        } else {
            runs.push_back(range);
        }
    }
    return runs;
}

bool is_secondary_record(const char* text, size_t length) {
    static const string mark = "\ttp:A:S";
    const string_view line(text, length);
    const size_t at = line.find(mark);
    return at != string_view::npos
           && (at + mark.size() == line.size() || line[at + mark.size()] == '\t'
               || line[at + mark.size()] == '\n');
}

}

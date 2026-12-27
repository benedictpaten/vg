#include "repeat_units.hpp"

#include <algorithm>
#include <tuple>
#include <unordered_map>

namespace vg::multipass {

using namespace std;

BlockLinks block_links(vector<ReadOnBlock> parts, size_t count) {
    // Each read's parts together, the primary ones first.
    std::ranges::sort(parts, [](const ReadOnBlock& a, const ReadOnBlock& b) {
        return std::tie(a.read, a.secondary) < std::tie(b.read, b.secondary);
    });
    vector<unordered_map<size_t, uint64_t>> shared(count);
    for (size_t first = 0; first < parts.size();) {
        size_t second = first;
        while (second < parts.size() && parts[second].read == parts[first].read
               && !parts[second].secondary) {
            ++second;
        }
        size_t last = second;
        while (last < parts.size() && parts[last].read == parts[first].read) {
            ++last;
        }
        for (size_t p = first; p < second; ++p) {
            for (size_t s = second; s < last; ++s) {
                const size_t from = std::max(parts[p].from, parts[s].from);
                const size_t to = std::min(parts[p].to, parts[s].to);
                if (from < to) {
                    shared[parts[p].block][parts[s].block] += to - from;
                }
            }
        }
        first = last;
    }
    BlockLinks links(count);
    for (size_t b = 0; b < count; ++b) {
        links[b].assign(shared[b].begin(), shared[b].end());
        std::ranges::sort(links[b]);
    }
    return links;
}

/// Return the blocks of `units`, sorted here, with those that share a block made one.
static vector<pair<size_t, size_t>> made_apart(vector<pair<size_t, size_t>> units) {
    std::ranges::sort(units);
    vector<pair<size_t, size_t>> apart;
    for (const pair<size_t, size_t>& unit : units) {
        if (!apart.empty() && unit.first <= apart.back().second) {
            apart.back().second = std::max(apart.back().second, unit.second);
        } else {
            apart.push_back(unit);
        }
    }
    return apart;
}

/// Return where a unit whose links end at the block `edge` ends, going out by `step` blocks at a
/// time (see `repeat_units`).
static size_t unit_end(const vector<ChainBlock>& blocks, size_t edge, int step,
                       const RepeatUnitOptions& options) {
    auto last = [&](size_t b) { return step < 0 ? b == 0 : b + 1 == blocks.size(); };
    double beyond = 0.0;
    // The last blocks gone over, from `tail` on, that have a window's bases between them.
    ChainBlock window;
    size_t tail = edge + step;
    size_t b = edge;
    while (!last(b)) {
        b += step;
        beyond += blocks[b].length;
        if (beyond > options.max_distance) {
            break;
        }
        window.length += blocks[b].length;
        window.primary += blocks[b].primary;
        window.uncertain += blocks[b].uncertain;
        while (window.length - blocks[tail].length >= options.window) {
            window.length -= blocks[tail].length;
            window.primary -= blocks[tail].primary;
            window.uncertain -= blocks[tail].uncertain;
            tail += step;
        }
        if (window.length >= options.window
            && window.uncertain < options.end_share * window.primary) {
            return b;
        }
    }
    return last(b) ? b : edge;
}

vector<pair<size_t, size_t>> repeat_units(const vector<ChainBlock>& blocks, const BlockLinks& links,
                                          const RepeatUnitOptions& options) {
    const size_t count = blocks.size();
    // Where each block starts on the chain, and where the last ends; and the end of the window
    // from each block on, for those with the bases for one.
    vector<double> starts(count + 1, 0.0);
    for (size_t b = 0; b < count; ++b) {
        starts[b + 1] = starts[b] + blocks[b].length;
    }
    vector<size_t> ends;
    for (size_t from = 0, to = 0; from < count; ++from) {
        while (to < count && starts[to] < starts[from] + options.window) {
            ++to;
        }
        if (starts[to] < starts[from] + options.window) {
            break;
        }
        ends.push_back(to);
    }
    // The bases that the reads of the window at hand have on each block by a secondary record.
    vector<uint64_t> on(count, 0);
    auto slide = [&](size_t block, bool in) {
        for (const auto& [other, bases] : links[block]) {
            on[other] += in ? bases : -bases;
        }
    };
    vector<pair<size_t, size_t>> units;
    size_t held = 0;
    double primary = 0.0;
    for (size_t w = 0; w < ends.size(); ++w) {
        for (; held < ends[w]; ++held) {
            slide(held, true);
            primary += blocks[held].primary;
        }
        // The first and the last window linked to this one. The windows between them and it are in
        // the unit whether or not they are linked too.
        size_t first = w;
        size_t last = w;
        uint64_t shared = 0;
        size_t v = (size_t)(std::ranges::lower_bound(ends, starts[w] - options.max_distance, {},
                                                     [&](size_t end) { return starts[end]; })
                            - ends.begin());
        size_t to = v;
        for (; v < ends.size() && primary > 0.0; ++v) {
            const double gap = std::max(starts[v] - starts[ends[w]], starts[w] - starts[ends[v]]);
            if (starts[v] > starts[w] && gap > options.max_distance) {
                break;
            }
            for (; to < ends[v]; ++to) {
                shared += on[to];
            }
            if (gap >= 0.0 && gap <= options.max_distance
                && (double)shared >= options.link_share * primary) {
                first = std::min(first, v);
                last = std::max(last, v);
            }
            shared -= on[v];
        }
        if (first != last) {
            units.emplace_back(first, ends[last] - 1);
        }
        slide(w, false);
        primary -= blocks[w].primary;
    }
    units = made_apart(std::move(units));
    for (auto& [first, last] : units) {
        first = unit_end(blocks, first, -1, options);
        last = unit_end(blocks, last, 1, options);
    }
    return made_apart(std::move(units));
}

}

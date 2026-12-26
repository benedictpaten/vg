#include "copy_deficit.hpp"

#include <algorithm>

namespace vg::multipass {

using namespace std;

double chain_depth(const vector<ChainBlock>& blocks) {
    // Each block's depth over two copies, and its bases.
    vector<pair<double, double>> depths;
    double bases = 0.0;
    for (const ChainBlock& block : blocks) {
        if (block.length > 0.0 && block.copies > 0.0) {
            depths.emplace_back(2.0 * block.primary / (block.length * block.copies), block.length);
            bases += block.length;
        }
    }
    std::ranges::sort(depths);
    for (double below = 0.0; const auto& [depth, length] : depths) {
        below += length;
        if (2.0 * below >= bases) {
            return depth;
        }
    }
    return 0.0;
}

vector<CopyStretch> copy_stretches(const vector<ChainBlock>& blocks,
                                   const CopyDeficitOptions& options) {
    vector<CopyStretch> found;
    const double coverage = chain_depth(blocks);
    if (coverage <= 0.0) {
        return found;
    }
    // The windows are the shortest runs of blocks with enough bases, one from each block. The
    // blocks of a window with a deficit are marked -1, and of one with an excess 1.
    vector<int> marked(blocks.size(), 0);
    ChainBlock window{.length = 0.0, .copies = 0.0};
    // The bases that reads of every called copy would have in the window.
    double expected = 0.0;
    auto expected_of = [&](const ChainBlock& block) {
        return block.length * coverage * block.copies / 2.0;
    };
    size_t end = 0;
    size_t marked_to[2] = {0, 0};
    for (size_t start = 0; start < blocks.size(); ++start) {
        while (end < blocks.size() && window.length < options.min_length) {
            window.length += blocks[end].length;
            window.primary += blocks[end].primary;
            expected += expected_of(blocks[end]);
            ++end;
        }
        if (window.length < options.min_length) {
            break;
        }
        const bool deficit = window.primary < options.deficit * expected;
        const bool excess = window.primary > options.excess * expected;
        if (deficit || excess) {
            // A deficit is marked over an excess where windows of the two share blocks.
            size_t& to = marked_to[deficit ? 0 : 1];
            for (size_t b = std::max(start, to); b < end; ++b) {
                if (deficit || marked[b] == 0) {
                    marked[b] = deficit ? -1 : 1;
                }
            }
            to = end;
        }
        window.length -= blocks[start].length;
        window.primary -= blocks[start].primary;
        expected -= expected_of(blocks[start]);
    }
    for (size_t first = 0; first < blocks.size();) {
        size_t last = first;
        // The bases the primary records lack in the stretch, less those of the secondary records.
        double unexplained = 0.0;
        for (; last < blocks.size() && marked[last] == marked[first]; ++last) {
            unexplained +=
                expected_of(blocks[last]) - blocks[last].primary - blocks[last].secondary;
        }
        if (marked[first] > 0 || (marked[first] < 0 && unexplained <= 0.0)) {
            found.push_back(CopyStretch{first, last - 1, marked[first] < 0});
        }
        first = last;
    }
    return found;
}

vector<pair<size_t, size_t>> copy_runs(const vector<ChainBlock>& blocks,
                                       const vector<CopyStretch>& stretches,
                                       const map<size_t, ExcessLinks>& links,
                                       const CopyDeficitOptions& options) {
    // Where each block starts on the chain, and where the last ends.
    vector<double> starts(blocks.size() + 1, 0.0);
    for (size_t b = 0; b < blocks.size(); ++b) {
        starts[b + 1] = starts[b] + blocks[b].length;
    }
    vector<pair<size_t, size_t>> runs;
    for (size_t d = 0; d < stretches.size(); ++d) {
        const CopyStretch& lacking = stretches[d];
        if (!lacking.deficit) {
            continue;
        }
        pair<size_t, size_t> run{lacking.first, lacking.last};
        for (const auto& [x, link] : links) {
            const CopyStretch& other = stretches[x];
            const auto on = link.on_deficit.find(d);
            if (on == link.on_deficit.end() || on->second == 0
                || (double)on->second < options.link_fraction * (double)link.reads) {
                continue;
            }
            const double apart = other.first > lacking.last
                                     ? starts[other.first] - starts[lacking.last + 1]
                                     : starts[lacking.first] - starts[other.last + 1];
            if (apart <= options.max_distance) {
                run.first = std::min(run.first, other.first);
                run.second = std::max(run.second, other.last);
            }
        }
        // The margins on either side.
        const double from = starts[run.first] - options.margin;
        const double to = starts[run.second + 1] + options.margin;
        while (run.first > 0 && starts[run.first] > from) {
            --run.first;
        }
        while (run.second + 1 < blocks.size() && starts[run.second + 1] < to) {
            ++run.second;
        }
        runs.push_back(run);
    }
    std::ranges::sort(runs);
    vector<pair<size_t, size_t>> apart;
    for (const pair<size_t, size_t>& run : runs) {
        if (!apart.empty() && run.first <= apart.back().second) {
            apart.back().second = std::max(apart.back().second, run.second);
        } else {
            apart.push_back(run);
        }
    }
    return apart;
}

}

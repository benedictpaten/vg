#include "divergent_units.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace vg::multipass {

using namespace std;

double expected_error(const string& quality) {
    static const array<double, 256> errors = [] {
        array<double, 256> filled;
        for (size_t q = 0; q < filled.size(); ++q) {
            filled[q] = std::pow(10.0, -(double)q / 10.0);
        }
        return filled;
    }();
    if (quality.empty()) {
        return -1.0;
    }
    double sum = 0.0;
    for (const char q : quality) {
        sum += errors[(uint8_t)q];
    }
    return sum / (double)quality.size();
}

void judge_read(DivergentBlock& block, size_t aligned, size_t substituted, double expected,
                const DivergentUnitOptions& options) {
    if (expected < 0.0 || aligned == 0 || aligned < options.min_bases) {
        return;
    }
    block.judged += (double)aligned;
    if ((double)substituted / (double)aligned - expected > options.excess) {
        block.divergent += (double)aligned;
    }
}

/// Return where a unit whose last block of the least share is `edge` ends, going out by `step` blocks at a
/// time.
static size_t unit_end(const vector<DivergentBlock>& blocks, size_t edge, int step,
                       const DivergentUnitOptions& options) {
    double beyond = 0.0;
    for (size_t b = edge; step < 0 ? b > 0 : b + 1 < blocks.size();) {
        b += step;
        // A block whose reads cannot be judged does not say that they are the place's own.
        if (blocks[b].judged > 0.0 && blocks[b].share() < options.end_share) {
            // One as long as a flank is the flank itself, and not of the unit: two units with it between
            // them would else both have it, and so be one, however long it is.
            return blocks[b].length < options.min_gap ? b : b - step;
        }
        beyond += blocks[b].length;
        if (beyond > options.max_extension) {
            break;
        }
    }
    return edge;
}

vector<pair<size_t, size_t>> divergent_units(const vector<DivergentBlock>& blocks,
                                             const DivergentUnitOptions& options) {
    vector<pair<size_t, size_t>> units;
    if (options.share <= 0.0) {
        return units;
    }
    for (size_t b = 0; b < blocks.size(); ++b) {
        if (blocks[b].judged <= 0.0 || blocks[b].share() < options.share) {
            continue;
        }
        const size_t first = unit_end(blocks, b, -1, options);
        const size_t last = unit_end(blocks, b, 1, options);
        // The bases between this unit and the one before it, which starts no later.
        double gap = 0.0;
        if (!units.empty()) {
            for (size_t i = units.back().second + 1; i < first; ++i) {
                gap += blocks[i].length;
            }
        }
        if (!units.empty() && (first <= units.back().second + 1 || gap < options.min_gap)) {
            units.back().first = std::min(units.back().first, first);
            units.back().second = std::max(units.back().second, last);
        } else {
            units.emplace_back(first, last);
        }
    }
    return units;
}

vector<pair<size_t, size_t>> apart_from(vector<pair<size_t, size_t>> units,
                                        const vector<pair<size_t, size_t>>& held) {
    std::erase_if(units, [&](const pair<size_t, size_t>& unit) {
        return std::any_of(held.begin(), held.end(), [&](const pair<size_t, size_t>& other) {
            return unit.first <= other.second && unit.second >= other.first;
        });
    });
    return units;
}

}

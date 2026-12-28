#include "read_weights.hpp"

#include <algorithm>
#include <limits>

namespace vg {

using std::size_t;
using std::vector;

bool ReadWeights::uneven() const {
    if (!uses_lengths()) {
        return false;
    }
    for (size_t a = 0; a < n_alleles; ++a) {
        for (size_t b = 0; b < a; ++b) {
            if (unique.empty() ? length[a] != length[b]
                               : unique[a * n_alleles + b] != unique[b * n_alleles + a]) {
                return true;
            }
        }
    }
    return false;
}

vector<double> ReadWeights::apart(const vector<int>& slots) const {
    vector<double> weights(slots.size(), slots.empty() ? 0.0 : 1.0 / (double)slots.size());
    if (!uses_lengths()) {
        return weights;
    }
    auto known = [&](int allele) { return allele >= 0 && (size_t)allele < n_alleles; };
    double sum = 0.0;
    for (size_t i = 0; i < slots.size(); ++i) {
        double bases = 0.0;
        if (known(slots[i]) && unique.empty()) {
            bases = length[slots[i]];
        } else if (known(slots[i])) {
            // What no other strand has, since reads elsewhere cannot tell it from that one.
            uint32_t least = std::numeric_limits<uint32_t>::max();
            for (size_t j = 0; j < slots.size(); ++j) {
                if (j != i && known(slots[j])) {
                    least = std::min(least, unique[slots[i] * n_alleles + slots[j]]);
                }
            }
            bases = least == std::numeric_limits<uint32_t>::max() ? 0.0 : least;
        }
        weights[i] = bases + mean_read_length - 1.0;
        sum += weights[i];
    }
    for (double& weight : weights) {
        weight = sum > 0.0 ? weight / sum : 1.0 / (double)slots.size();
    }
    return weights;
}

double ReadWeights::shared(size_t read, const vector<int>& slots) const {
    if (held.empty()) {
        return 0.0;
    }
    int least = 255;
    int most = 0;
    for (const int allele : slots) {
        const int has = allele >= 0 && (size_t)allele < n_alleles
                            ? held[read * n_alleles + allele] : 0;
        least = std::min(least, has);
        most = std::max(most, has);
    }
    return most == 0 ? 0.0 : (double)least / (double)most;
}

void ReadWeights::of_read(size_t read, const vector<int>& slots, const vector<double>& apart,
                          vector<double>& weights) const {
    weights = apart;
    const double both = shared(read, slots);
    if (both > 0.0) {
        for (double& weight : weights) {
            weight = both / (double)slots.size() + (1.0 - both) * weight;
        }
    }
}

}

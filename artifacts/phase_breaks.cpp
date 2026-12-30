#include "phase_breaks.hpp"

#include <algorithm>
#include <cstdint>
#include <functional>

namespace vg::multipass {

/// Return where offset `at` of allele `from` is on the other allele, by how far apart the middle one
/// of the nearest few places of `alike` that are at it or before it has the two, or, with `after`, at
/// it or after it. Where the nearest is far, the bases between are not on the other allele, and `at` is
/// where that place is. Return that end of the other allele where there is none.
static size_t on_other(const AllelePlaces& alike, int from, size_t at, bool after, size_t other_length) {
    constexpr ptrdiff_t FEW = 9;
    constexpr size_t FAR = 200;
    const auto place = [from](const array<size_t, 2>& both) { return both[from]; };
    auto first = std::ranges::lower_bound(alike, at + (after ? 0 : 1), {}, place);
    auto last = first;
    if (after) {
        last += std::min(FEW, alike.end() - first);
    } else {
        first -= std::min(FEW, first - alike.begin());
    }
    if (first == last) {
        return after ? other_length : 0;
    }
    vector<int64_t> apart;
    for (auto both = first; both != last; ++both) {
        apart.push_back((int64_t)(*both)[1 - from] - (int64_t)(*both)[from]);
    }
    std::ranges::nth_element(apart, apart.begin() + (ptrdiff_t)apart.size() / 2);
    const size_t nearest = after ? (*first)[from] : (*(last - 1))[from];
    const size_t begins = (after ? nearest - at : at - nearest) > FAR ? nearest : at;
    return (size_t)std::clamp<int64_t>((int64_t)begins + apart[apart.size() / 2], 0, (int64_t)other_length);
}

vector<PhaseBreak> join_breaks(const array<vector<pair<size_t, size_t>>, 2>& unlinked, AllelePlaces alike,
                               const array<size_t, 2>& lengths, const vector<PhaseBreak>& known) {
    vector<PhaseBreak> breaks = known;
    for (int allele = 0; allele < 2; ++allele) {
        std::ranges::sort(alike, {}, [allele](const array<size_t, 2>& both) { return both[allele]; });
        for (const auto& [from, to] : unlinked[allele]) {
            size_t first = on_other(alike, allele, from, false, lengths[1 - allele]);
            size_t last = on_other(alike, allele, to, true, lengths[1 - allele]);
            if (first > last) {
                std::swap(first, last);
            }
            PhaseBreak& found = breaks.emplace_back();
            found.stretch[allele] = {from, to};
            found.stretch[1 - allele] = {first, last};
        }
    }
    // Joining two can make them meet one before them, on the other allele.
    std::ranges::sort(breaks, {}, [](const PhaseBreak& at) { return at.stretch; });
    vector<PhaseBreak> joined;
    for (PhaseBreak next : breaks) {
        while (!joined.empty()) {
            const PhaseBreak& before = joined.back();
            if (next.stretch[0].first > before.stretch[0].second && next.stretch[1].first > before.stretch[1].second) {
                break;
            }
            for (int allele = 0; allele < 2; ++allele) {
                next.stretch[allele] = {std::min(next.stretch[allele].first, before.stretch[allele].first),
                                        std::max(next.stretch[allele].second, before.stretch[allele].second)};
            }
            joined.pop_back();
        }
        joined.push_back(next);
    }
    for (PhaseBreak& at : joined) {
        for (int allele = 0; allele < 2; ++allele) {
            at.cut[allele] = at.stretch[allele].first + (at.stretch[allele].second - at.stretch[allele].first) / 2;
        }
    }
    return joined;
}

optional<CutSite> cut_site(const PairBreaks& pair, const array<optional<string>, 2>& strands, size_t phase_set,
                           const optional<size_t>& next, size_t position) {
    const optional<int> first = pair.first_allele(strands);
    if (!first || pair.breaks.empty()) {
        return std::nullopt;
    }
    CutSite site{.phase_sets = {phase_set}};
    for (size_t i = 0; i < pair.breaks.size(); ++i) {
        for (int strand = 0; strand < 2; ++strand) {
            const int allele = strand == 0 ? *first : 1 - *first;
            site.length[strand] = pair.length[allele];
            site.stretches[strand].push_back(pair.breaks[i].stretch[allele]);
            site.cuts[strand].push_back(pair.breaks[i].cut[allele]);
        }
        site.blocks.push_back(position + i + 1);
        site.phase_sets.push_back(site.blocks.back());
    }
    site.phase_sets.back() = next.value_or(site.blocks.back());
    return site;
}

PairBreaks breaks_of(const vector<PhaseBreak>& breaks, const array<string, 2>& pair, const array<size_t, 2>& before) {
    PairBreaks of{.breaks = breaks};
    for (int allele = 0; allele < 2; ++allele) {
        of.length[allele] = pair[allele].size();
        of.hash[allele] = std::hash<string>()(pair[allele]);
        // The stretch may start or end on a bound, or be of a flank where the other allele's is not.
        auto within = [&](size_t at) { return at - std::min(at, before[allele]) > pair[allele].size()
                                                  ? pair[allele].size() : at - std::min(at, before[allele]); };
        for (PhaseBreak& at : of.breaks) {
            at.stretch[allele] = {within(at.stretch[allele].first), within(at.stretch[allele].second)};
            at.cut[allele] = within(at.cut[allele]);
        }
    }
    return of;
}

optional<int> PairBreaks::first_allele(const array<optional<string>, 2>& strands) const {
    if (!strands[0] || !strands[1]) {
        return std::nullopt;
    }
    for (int first = 0; first < 2; ++first) {
        bool same = true;
        for (int strand = 0; strand < 2; ++strand) {
            const int allele = strand == 0 ? first : 1 - first;
            same = same && strands[strand]->size() == length[allele]
                   && std::hash<string>()(*strands[strand]) == hash[allele];
        }
        if (same) {
            return first;
        }
    }
    return std::nullopt;
}

}

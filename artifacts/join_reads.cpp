#include "join_reads.hpp"
#include "first_exception.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

namespace vg::multipass {

using namespace std;

namespace {

constexpr size_t K = 31;

/// The bases on either side of an overlap in which a sequence's own 31-mers are looked for, and the most
/// in all, over which each end has fewer.
constexpr size_t BESIDE = 200'000;
constexpr size_t BESIDE_ALL = 40'000'000;

/// A read is on a sequence where it has two of its own places over 31 bases apart, as far from each other
/// on the read as there, or one, where it does not go on past this many of them. It is then known not to
/// be on the next one where it passes this many of that one's own places, over 31 bases apart, without
/// being on it.
constexpr size_t PLACES_PASSED = 5;

/// The bases of reads that are looked through at once, and of those that leave a sequence that are held
/// until it is looked up where they go.
constexpr size_t BATCH = 10'000'000;
constexpr size_t HELD = 20'000'000;

/// Call `visit` with the start and the code of each 31-mer of `bases` that has no base other than A, C,
/// G and T, the code the same for either orientation, and whether it is that of the 31-mer as it is read.
template<typename Visit>
void for_each_code(const string& bases, const Visit& visit) {
    constexpr uint64_t mask = (uint64_t(1) << (2 * K)) - 1;
    uint64_t forward = 0, backward = 0;
    size_t held = 0;
    for (size_t i = 0; i < bases.size(); ++i) {
        uint64_t code = 0;
        switch (bases[i]) {
        case 'A': case 'a': code = 0; break;
        case 'C': case 'c': code = 1; break;
        case 'G': case 'g': code = 2; break;
        case 'T': case 't': code = 3; break;
        default: held = 0; continue;
        }
        forward = (forward << 2 | code) & mask;
        backward = backward >> 2 | (3 - code) << (2 * (K - 1));
        if (++held >= K) {
            visit(i + 1 - K, std::min(forward, backward), forward < backward);
        }
    }
}

/// How far apart two places may be on a read that are `apart` along the sequences.
bool as_far(int64_t on_read, int64_t apart) {
    return on_read > 0 && std::abs(on_read - apart) <= 100 + apart / 20;
}

/// A 31-mer beside an end of a sequence that has overlaps: its code, where on the sequence it is, and
/// whether its code is that of the 31-mer as it is read there.
struct Place {
    uint64_t code = 0;
    uint32_t end = 0;
    uint32_t at : 31 = 0;
    uint32_t forward : 1 = 0;
};

/// The places by their codes.
class Places {
public:
    explicit Places(vector<Place> all) : places(std::move(all)) {
        std::ranges::sort(places, {}, [](const Place& place) { return tuple(place.code * MIX, place.end, place.at); });
        index();
    }

    /// Return the first of the places with `code`, and one past the last.
    pair<size_t, size_t> find(uint64_t code) const {
        const uint64_t key = code * MIX;
        const auto from = places.begin() + (long)starts[key >> SHIFT];
        const auto to = places.begin() + (long)starts[(key >> SHIFT) + 1];
        const auto [first, last] = std::equal_range(from, to, key, Less());
        return {(size_t)(first - places.begin()), (size_t)(last - places.begin())};
    }

    const Place& operator[](size_t i) const { return places[i]; }
    size_t size() const { return places.size(); }

    /// Keep the places for which `keep`, given which one it is, holds.
    template<typename Keep>
    void filter(const Keep& keep) {
        size_t kept = 0;
        for (size_t i = 0; i < places.size(); ++i) {
            if (keep(i)) {
                places[kept++] = places[i];
            }
        }
        places.resize(kept);
        places.shrink_to_fit();
        index();
    }

private:
    /// An odd number, so that no two codes have the same product with it.
    static constexpr uint64_t MIX = 0x9e3779b97f4a7c15;
    static constexpr int SHIFT = 44;

    struct Less {
        bool operator()(const Place& place, uint64_t key) const { return place.code * MIX < key; }
        bool operator()(uint64_t key, const Place& place) const { return key < place.code * MIX; }
    };

    void index() {
        starts.assign((size_t(1) << (64 - SHIFT)) + 1, 0);
        for (const Place& place : places) {
            ++starts[(place.code * MIX >> SHIFT) + 1];
        }
        std::partial_sum(starts.begin(), starts.end(), starts.begin());
    }

    vector<Place> places;
    vector<size_t> starts;
};

/// The part of a read past the last place it has, on a sequence that it does not go on from by the
/// overlap: which of the read's 31-mers it is. A read that leaves by many overlaps has its codes once.
struct Leaving {
    size_t overlap = 0;
    int side = 0;
    shared_ptr<const vector<uint64_t>> codes;
    size_t from = 0;
    size_t to = 0;
};

/// In place of the code of a 31-mer that has none.
constexpr uint64_t NO_CODE = std::numeric_limits<uint64_t>::max();

/// The ends of an overlap along the two sequences joined, and their own places nearest to it.
struct Ends {
    int64_t first = 0;
    int64_t last = 0;
    /// The place that a read has to reach for it to say that it is not on the sequence, on each side.
    array<optional<int64_t>, 2> passed;
};

}

ReadSource reads_of_file(const string& path) {
    return [path](const function<void(const string&)>& visit) {
        ifstream in(path);
        if (!in) {
            throw runtime_error("cannot read " + path);
        }
        string name, bases, rest;
        while (getline(in, name) && getline(in, bases)) {
            if (!name.empty() && name[0] == '@') {
                getline(in, rest);
                getline(in, rest);
            }
            visit(bases);
        }
    };
}

optional<vector<string>> reads_sharing(const vector<string>& windows, const ReadSource& reads, size_t least,
                                       size_t most) {
    // The 31-mers looked at are those whose product with an odd number, which is as good as random, has no
    // bits in its first four.
    auto looked_at = [](uint64_t code) { return code * 0x9e3779b97f4a7c15 >> 60 == 0; };
    std::unordered_set<uint64_t> held;
    for (const string& window : windows) {
        for_each_code(window, [&](size_t, uint64_t code, bool) {
            if (looked_at(code)) {
                held.insert(code);
            }
        });
    }
    vector<string> sharing, batch;
    size_t bases = 0, waiting = 0;
    auto look = [&]() {
        vector<char> shares(batch.size(), 0);
#pragma omp parallel for schedule(dynamic, 16)
        for (size_t i = 0; i < batch.size(); ++i) {
            size_t places = 0;
            for_each_code(batch[i], [&](size_t, uint64_t code, bool) {
                places += looked_at(code) && held.contains(code);
            });
            shares[i] = places >= least;
        }
        for (size_t i = 0; i < batch.size() && bases <= most; ++i) {
            if (shares[i]) {
                bases += batch[i].size();
                sharing.push_back(std::move(batch[i]));
            }
        }
        batch.clear();
        waiting = 0;
    };
    reads([&](const string& read) {
        if (bases > most) {
            return;
        }
        batch.push_back(read);
        waiting += read.size();
        if (waiting >= BATCH) {
            look();
        }
    });
    look();
    if (bases > most) {
        return std::nullopt;
    }
    return sharing;
}

vector<OverlapReads> reads_across(const vector<pair<string, string>>& sequences,
                                  const vector<EndOverlap>& overlaps, const ReadSource& reads) {
    vector<OverlapReads> found(overlaps.size());
    if (overlaps.empty()) {
        return found;
    }
    // Along the two joined the first starts at 0, and the overlap goes from `first` to `last`.
    vector<Ends> ends(overlaps.size());
    // The ends that have overlaps, each once however many it has: a sequence, and on which side of its
    // overlaps it is. For each, the overlaps, and from where to where along it is beside one of them.
    struct End {
        vector<size_t> overlaps;
        size_t from = std::numeric_limits<size_t>::max();
        size_t to = 0;
    };
    map<pair<size_t, int>, uint32_t> end_of;
    vector<End> all_ends;
    for (size_t i = 0; i < overlaps.size(); ++i) {
        for (int side = 0; side < 2; ++side) {
            const auto [entry, fresh] = end_of.try_emplace({side == 0 ? overlaps[i].from : overlaps[i].to, side},
                                                           (uint32_t)all_ends.size());
            if (fresh) {
                all_ends.emplace_back();
            }
            all_ends[entry->second].overlaps.push_back(i);
        }
    }
    const size_t beside = std::min(BESIDE, BESIDE_ALL / all_ends.size());
    for (size_t i = 0; i < overlaps.size(); ++i) {
        const size_t size = sequences[overlaps[i].from].second.size(), bases = overlaps[i].bases;
        ends[i].last = (int64_t)size;
        ends[i].first = (int64_t)(size - bases);
        End& before = all_ends[end_of.at({overlaps[i].from, 0})];
        before.from = std::min(before.from, size - bases - std::min(size - bases, beside));
        before.to = std::max(before.to, size - bases);
        End& after = all_ends[end_of.at({overlaps[i].to, 1})];
        after.from = std::min(after.from, bases);
        after.to = std::max(after.to, std::min(bases + beside, sequences[overlaps[i].to].second.size()));
    }
    // Where a place on an end is along the two sequences of one of its overlaps joined, or nothing where
    // it is not beside that overlap.
    auto along_joined = [&](size_t i, int side, int64_t at) {
        if (side == 0) {
            return at + (int64_t)K <= ends[i].first && at >= ends[i].first - (int64_t)beside ? optional<int64_t>(at)
                                                                                            : optional<int64_t>();
        }
        const int64_t after = at - (int64_t)overlaps[i].bases;
        return after >= 0 && after + (int64_t)K <= (int64_t)beside ? optional<int64_t>(ends[i].last + after)
                                                                  : optional<int64_t>();
    };
    vector<Place> listed;
    for (const auto& [which, e] : end_of) {
        const End& end = all_ends[e];
        for_each_code(sequences[which.first].second.substr(end.from, end.to - end.from),
                      [&](size_t at, uint64_t code, bool forward) {
            listed.push_back({.code = code, .end = e, .at = (uint32_t)(end.from + at), .forward = forward});
        });
    }
    Places places(std::move(listed));
    vector<int> side_of(all_ends.size());
    for (const auto& [which, e] : end_of) {
        side_of[e] = which.second;
    }
    // Only those that are once in all the sequences are kept.
    {
        vector<uint8_t> times(places.size(), 0);
        for (size_t s = 0; s < sequences.size(); s += 2) {
            for_each_code(sequences[s].second, [&](size_t, uint64_t code, bool) {
                const auto [first, last] = places.find(code);
                for (size_t p = first; p < last; ++p) {
                    times[p] = std::min(times[p] + 1, 2);
                }
            });
        }
        places.filter([&](size_t p) { return times[p] == 1; });
    }
    {
        vector<array<vector<int64_t>, 2>> own(overlaps.size());
        for (size_t p = 0; p < places.size(); ++p) {
            const int side = side_of[places[p].end];
            for (const size_t i : all_ends[places[p].end].overlaps) {
                if (const optional<int64_t> at = along_joined(i, side, places[p].at)) {
                    own[i][side].push_back(*at);
                }
            }
        }
        for (size_t i = 0; i < overlaps.size(); ++i) {
            for (int side = 0; side < 2; ++side) {
                // From the overlap outwards, over 31 bases apart.
                vector<int64_t>& at = own[i][side];
                std::ranges::sort(at);
                if (side == 0) {
                    std::ranges::reverse(at);
                }
                size_t count = 0;
                optional<int64_t> last;
                for (const int64_t place : at) {
                    if (!last || std::abs(place - *last) > (int64_t)K) {
                        last = place;
                        if (++count == PLACES_PASSED) {
                            ends[i].passed[side] = place;
                            break;
                        }
                    }
                }
            }
            found[i].tested = ends[i].passed[0] && ends[i].passed[1];
        }
    }

    vector<Leaving> leaving;
    auto look_at = [&](const string& read, vector<size_t>& across, vector<Leaving>& leaves) {
        // The read's places on each side of each overlap, along the two joined or against them.
        struct Hit {
            int64_t on_read;
            int64_t at;
        };
        // Those on each end first, and then those that are beside each of its overlaps.
        map<pair<uint32_t, bool>, vector<Hit>> on_end;
        map<pair<size_t, bool>, array<vector<Hit>, 2>> hits;
        shared_ptr<const vector<uint64_t>> codes;
        // The one nearest to the overlap of the places on one side of it that have another as far from
        // them on the read as there, which says that the read is on that sequence. One 31-mer alone may
        // be of an error in a read of another copy, or of the other strand.
        auto nearest = [](vector<Hit>& on_side, int side) {
            std::ranges::sort(on_side, {}, [&](const Hit& hit) {
                return side == 0 ? pair(-hit.on_read, -hit.at) : pair(hit.on_read, hit.at);
            });
            const auto found = std::ranges::find_if(on_side, [&](const Hit& hit) {
                return std::ranges::any_of(on_side, [&](const Hit& other) {
                    const int64_t apart = side == 0 ? hit.at - other.at : other.at - hit.at;
                    return apart > (int64_t)K
                           && as_far(side == 0 ? hit.on_read - other.on_read : other.on_read - hit.on_read, apart);
                });
            });
            return found == on_side.end() ? optional<Hit>() : optional<Hit>(*found);
        };
        const auto length = (int64_t)read.size();
        for_each_code(read, [&](size_t at, uint64_t code, bool forward) {
            const auto [first, last] = places.find(code);
            for (size_t p = first; p < last; ++p) {
                const bool along = forward == (places[p].forward != 0);
                on_end[{places[p].end, along}].push_back(
                    {along ? (int64_t)at : length - (int64_t)K - (int64_t)at, (int64_t)places[p].at});
            }
        });
        for (const auto& [which, all] : on_end) {
            const auto& [end, along] = which;
            for (const size_t i : all_ends[end].overlaps) {
                if (!found[i].tested) {
                    continue;
                }
                const int side = side_of[end];
                vector<Hit> here;
                for (const Hit& hit : all) {
                    if (const optional<int64_t> at = along_joined(i, side, hit.at)) {
                        here.push_back({hit.on_read, *at});
                    }
                }
                if (!here.empty()) {
                    hits[{i, along}][side] = std::move(here);
                }
            }
        }
        for (auto entry = hits.begin(); entry != hits.end();) {
            // The two ways round that it may be on an overlap follow each other.
            const size_t i = entry->first.first;
            const Ends& end = ends[i];
            bool goes_across = false;
            vector<Leaving> away;
            for (; entry != hits.end() && entry->first.first == i; ++entry) {
                const bool along = entry->first.second;
                // Whether the read goes on past enough of a side's own places to know that it is not on
                // it, where it has at most one of them.
                auto passes = [&](int side, const Hit& from) {
                    const int64_t need = std::abs(*end.passed[side] - from.at);
                    return (side == 0 ? from.on_read : length - from.on_read) >= need + need / 20 + 100 + 500;
                };
                array<optional<Hit>, 2> on;
                array<bool, 2> sure{false, false};
                for (int side = 0; side < 2; ++side) {
                    vector<Hit>& all = entry->second[side];
                    on[side] = nearest(all, side);
                    sure[side] = on[side].has_value();
                    if (!sure[side] && !all.empty() && !passes(side, all.front())) {
                        on[side] = all.front();
                    }
                }
                if (on[0] && on[1] && as_far(on[1]->on_read - on[0]->on_read, on[1]->at - on[0]->at)) {
                    goes_across = true;
                    continue;
                }
                if (sure[0] && sure[1]) {
                    // It is on both, and what is between them is not the overlap.
                    away.push_back({.overlap = i, .side = 0});
                    away.push_back({.overlap = i, .side = 1});
                    continue;
                }
                if (!sure[0] && !sure[1]) {
                    continue;
                }
                const int side = sure[0] ? 0 : 1;
                const Hit& last = *on[side];
                if (!passes(1 - side, last)) {
                    continue;
                }
                // What it has beyond where the sequence it is on ends.
                const int64_t bound = side == 0 ? last.on_read + (end.last - last.at)
                                                : last.on_read - (last.at - end.first);
                if (!codes) {
                    vector<uint64_t> all(read.size(), NO_CODE);
                    for_each_code(read, [&](size_t at, uint64_t code, bool) { all[at] = code; });
                    codes = make_shared<const vector<uint64_t>>(std::move(all));
                }
                // Those from the bound on, or up to it, as the read is along the sequences.
                Leaving one{.overlap = i, .side = side, .codes = codes};
                const int64_t end_at = length - (int64_t)K + 1;
                if (side == 0) {
                    one.from = (size_t)std::clamp<int64_t>(bound, 0, end_at);
                    one.to = (size_t)end_at;
                } else {
                    one.to = (size_t)std::clamp<int64_t>(bound - (int64_t)K + 1, 0, end_at);
                }
                if (!along) {
                    std::tie(one.from, one.to) = pair((size_t)end_at - one.to, (size_t)end_at - one.from);
                }
                away.push_back(std::move(one));
            }
            if (goes_across) {
                across.push_back(i);
            } else {
                std::ranges::move(away, std::back_inserter(leaves));
            }
        }
    };
    vector<array<map<optional<size_t>, size_t>, 2>> ways(overlaps.size());
    size_t left = 0;
    auto find_ways = [&]() {
        // Which other sequence each of the reads that leave goes to: the one that most of the 31-mers it
        // has there are of, of those that are once in all.
        unordered_map<uint64_t, pair<int, size_t>> of;
        for (const Leaving& one : leaving) {
            for (size_t k = one.from; k < one.to; ++k) {
                if ((*one.codes)[k] != NO_CODE) {
                    of.try_emplace((*one.codes)[k], 0, 0);
                }
            }
        }
        if (!of.empty()) {
            for (size_t s = 0; s < sequences.size(); s += 2) {
                for_each_code(sequences[s].second, [&](size_t, uint64_t code, bool) {
                    if (const auto entry = of.find(code); entry != of.end()) {
                        ++entry->second.first;
                        entry->second.second = s / 2;
                    }
                });
            }
        }
        for (const Leaving& one : leaving) {
            const array<size_t, 2> joined{overlaps[one.overlap].from / 2, overlaps[one.overlap].to / 2};
            map<size_t, size_t> times;
            for (size_t k = one.from; k < one.to; ++k) {
                if ((*one.codes)[k] == NO_CODE) {
                    continue;
                }
                const auto& [count, sequence] = of.at((*one.codes)[k]);
                if (count == 1 && sequence != joined[0] && sequence != joined[1]) {
                    ++times[sequence];
                }
            }
            optional<size_t> way;
            size_t most = 2;
            for (const auto& [sequence, count] : times) {
                if (count > most) {
                    most = count;
                    way = sequence;
                }
            }
            ++ways[one.overlap][one.side][way];
        }
        leaving.clear();
        left = 0;
    };
    vector<string> batch;
    size_t held = 0;
    auto look = [&]() {
        FirstException failed;
#pragma omp parallel for schedule(dynamic, 16)
        for (size_t r = 0; r < batch.size(); ++r) {
            vector<size_t> across;
            vector<Leaving> leaves;
            failed.run([&]() { look_at(batch[r], across, leaves); });
            if (!across.empty() || !leaves.empty()) {
#pragma omp critical(vg_reads_across)
                {
                    for (const size_t i : across) {
                        ++found[i].across;
                    }
                    // Its codes, where it has them, and what is held for each overlap.
                    left += 8 * leaves.size();
                    if (std::ranges::any_of(leaves, [](const Leaving& one) { return one.codes != nullptr; })) {
                        left += batch[r].size();
                    }
                    std::ranges::move(leaves, std::back_inserter(leaving));
                }
            }
        }
        failed.rethrow();
        batch.clear();
        held = 0;
        if (left >= HELD) {
            find_ways();
        }
    };
    reads([&](const string& read) {
        batch.push_back(read);
        held += read.size();
        if (held >= BATCH) {
            look();
        }
    });
    look();
    find_ways();

    for (size_t i = 0; i < overlaps.size(); ++i) {
        for (const auto& [_, count] : ways[i][0]) {
            found[i].other_after = std::max(found[i].other_after, count);
        }
        for (const auto& [_, count] : ways[i][1]) {
            found[i].other_before = std::max(found[i].other_before, count);
        }
    }
    return found;
}

}

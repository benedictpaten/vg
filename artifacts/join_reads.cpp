#include "join_reads.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <map>
#include <optional>
#include <stdexcept>
#include <unordered_map>

namespace vg::multipass {

using namespace std;

namespace {

constexpr size_t K = 31;

/// The bases on either side of an overlap in which a sequence's own 31-mers are looked for.
constexpr size_t BESIDE = 200'000;

/// A read is on a sequence where it has two of its own places over 31 bases apart, as far from each other
/// on the read as there, or one, where it does not go on past this many of them. It is then known not to
/// be on the next one where it passes this many of that one's own places, over 31 bases apart, without
/// being on it.
constexpr size_t PLACES_PASSED = 5;

/// The bases of reads that are looked through at once.
constexpr size_t BATCH = 50'000'000;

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

/// A place along the two sequences of an overlap joined, which side of the overlap it is on, and
/// whether its 31-mer's code is that of the 31-mer as it is read there.
struct Place {
    size_t overlap = 0;
    int side = 0;
    int64_t at = 0;
    bool forward = false;
};

/// The part of a read past the last place it has, on a sequence that it does not go on from by the
/// overlap: the codes there.
struct Leaving {
    size_t overlap = 0;
    int side = 0;
    vector<uint64_t> codes;
};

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

vector<OverlapReads> reads_across(const vector<pair<string, string>>& sequences,
                                  const vector<EndOverlap>& overlaps, const ReadSource& reads) {
    vector<OverlapReads> found(overlaps.size());
    if (overlaps.empty()) {
        return found;
    }
    // Along the two joined the first starts at 0, and the overlap goes from `first` to `last`.
    vector<Ends> ends(overlaps.size());
    unordered_map<uint64_t, vector<Place>> places;
    for (size_t i = 0; i < overlaps.size(); ++i) {
        const string& from = sequences[overlaps[i].from].second;
        const string& to = sequences[overlaps[i].to].second;
        const size_t bases = overlaps[i].bases;
        ends[i].last = (int64_t)from.size();
        ends[i].first = (int64_t)(from.size() - bases);
        const size_t start = from.size() - bases - std::min(from.size() - bases, BESIDE);
        for_each_code(from.substr(start, from.size() - bases - start), [&](size_t at, uint64_t code, bool forward) {
            places[code].push_back({i, 0, (int64_t)(start + at), forward});
        });
        for_each_code(to.substr(bases, BESIDE), [&](size_t at, uint64_t code, bool forward) {
            places[code].push_back({i, 1, ends[i].last + (int64_t)at, forward});
        });
    }
    // Only those that are once in all the sequences are kept.
    {
        unordered_map<uint64_t, int> times;
        for (size_t s = 0; s < sequences.size(); s += 2) {
            for_each_code(sequences[s].second, [&](size_t, uint64_t code, bool) {
                if (places.contains(code)) {
                    ++times[code];
                }
            });
        }
        std::erase_if(places, [&](const auto& entry) { return times[entry.first] != 1; });
    }
    {
        vector<array<vector<int64_t>, 2>> own(overlaps.size());
        for (const auto& [_, all] : places) {
            for (const Place& place : all) {
                own[place.overlap][place.side].push_back(place.at);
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
        map<pair<size_t, bool>, array<vector<Hit>, 2>> hits;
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
            const auto entry = places.find(code);
            if (entry == places.end()) {
                return;
            }
            for (const Place& place : entry->second) {
                if (found[place.overlap].tested) {
                    const bool along = forward == place.forward;
                    hits[{place.overlap, along}][place.side].push_back(
                        {along ? (int64_t)at : length - (int64_t)K - (int64_t)at, place.at});
                }
            }
        });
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
                Leaving one{.overlap = i, .side = side};
                for_each_code(read, [&](size_t at, uint64_t code, bool) {
                    const int64_t on = along ? (int64_t)at : length - (int64_t)K - (int64_t)at;
                    if (side == 0 ? on >= bound : on + (int64_t)K <= bound) {
                        one.codes.push_back(code);
                    }
                });
                away.push_back(std::move(one));
            }
            if (goes_across) {
                across.push_back(i);
            } else {
                std::ranges::move(away, std::back_inserter(leaves));
            }
        }
    };
    vector<string> batch;
    size_t held = 0;
    auto look = [&]() {
#pragma omp parallel for schedule(dynamic, 16)
        for (size_t r = 0; r < batch.size(); ++r) {
            vector<size_t> across;
            vector<Leaving> leaves;
            look_at(batch[r], across, leaves);
            if (!across.empty() || !leaves.empty()) {
#pragma omp critical(vg_reads_across)
                {
                    for (const size_t i : across) {
                        ++found[i].across;
                    }
                    std::ranges::move(leaves, std::back_inserter(leaving));
                }
            }
        }
        batch.clear();
        held = 0;
    };
    reads([&](const string& read) {
        batch.push_back(read);
        held += read.size();
        if (held >= BATCH) {
            look();
        }
    });
    look();

    // Which other sequence each of the reads that leave goes to: the one that most of the 31-mers it
    // has there are of, of those that are once in all.
    unordered_map<uint64_t, pair<int, size_t>> of;
    for (const Leaving& one : leaving) {
        for (const uint64_t code : one.codes) {
            of.try_emplace(code, 0, 0);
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
    vector<array<map<optional<size_t>, size_t>, 2>> ways(overlaps.size());
    for (const Leaving& one : leaving) {
        const array<size_t, 2> joined{overlaps[one.overlap].from / 2, overlaps[one.overlap].to / 2};
        map<size_t, size_t> times;
        for (const uint64_t code : one.codes) {
            const auto& [count, sequence] = of.at(code);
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

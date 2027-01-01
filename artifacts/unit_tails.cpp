#include "unit_tails.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_map>

#include "../src/utility.hpp"

namespace vg::multipass {

using namespace std;

namespace {

/// The bases of a unitig's end in which its reads are followed out to it, and those on either side of an
/// overlap that a read is aligned to.
constexpr size_t BESIDE = 60'000;
/// The least bases of a unitig without its tail.
constexpr size_t LEAST_LEFT = 30'000;
/// The least bases by which a read overlaps those before it for the end to go on through it, and by which it
/// goes on past an end of an overlap to be on both sides of it.
constexpr size_t PAST = 1'000;
/// The least bases of a read's alignment, and the least bases for each difference in it.
constexpr size_t LEAST_ALIGNED = 2'000;
constexpr size_t LIKE = 20;
/// How many differences more than its best alignment a read's other one may have for the read to be of that
/// place too: of a unitig, where both can be right but for what the assembler got wrong, and of one of two
/// ways to go on.
constexpr size_t SAME_UNITIG = 50;
constexpr size_t SAME_WAY = 3;
/// The least of the sampled 31-mers that a read shares with where it is looked for (`reads_sharing`), and the
/// most bases of such reads, which are held and aligned to every unitig. There are 125 in the least that a
/// read is to have of an end. An end has 3 Mb of reads at a depth of 50, but where the ends are of a repeat
/// most of a unit's or pool's reads share as many: 160 and 350 Mb in two, of 230 and 410 (1.5 GB held).
constexpr size_t SHARED = 20;
constexpr size_t MOST_READS = 1'000'000'000;

constexpr size_t flip(size_t at) {
    return at ^ 1;
}

/// An alignment of a read, by its number, to a target.
struct ReadHit {
    size_t read = 0;
    /// Whether the read is reversed. The bases of it below are counted as the target is read.
    bool reversed = false;
    string target;
    size_t length = 0;
    size_t from = 0;
    size_t to = 0;
    /// The bases of the read before the alignment and after it, and in all.
    size_t before = 0;
    size_t after = 0;
    size_t bases = 0;
    /// The differences, and the bases of the read that are not aligned.
    size_t cost = 0;
    /// Where on the read the differences are, for the targets that `hits_of` is asked it of.
    vector<size_t> differences_at;

    /// From where to where the target goes along the read, with the bases that are not aligned to it. The
    /// read can go on past either end of the target, of which the target says nothing.
    pair<size_t, size_t> beside() const {
        return {before - std::min(before, from), bases - after + std::min(after, length - to)};
    }
    /// The differences, and the bases of the read that are not aligned, in a part of it, as the target is read.
    size_t cost_in(size_t start, size_t stop) const {
        const size_t aligned_from = std::clamp(before, start, stop), aligned_to = std::clamp(bases - after, start, stop);
        return (aligned_from - start) + (stop - aligned_to)
               + (size_t)std::ranges::count_if(differences_at, [&](size_t at) { return at >= start && at < stop; });
    }
    /// Whether the target has nearly all of the read that is beside it.
    bool whole() const {
        const auto [start, stop] = beside();
        return 10 * (stop - start - (bases - before - after)) <= stop - start;
    }
};

/// Add to `hits` those of `found` that are long and like enough, with where the differences are for each read
/// that has an alignment to one of `with_places`.
void add_hits(vector<PathHit> found, const set<string>& with_places, vector<ReadHit>& hits) {
    set<size_t> placed;
    for (const PathHit& hit : found) {
        if (with_places.contains(hit.target)) {
            placed.insert(std::stoul(hit.query));
        }
    }
    for (PathHit& hit : found) {
        const size_t aligned = hit.target_to - hit.target_from;
        if (aligned < LEAST_ALIGNED || hit.differences * LIKE > aligned) {
            continue;
        }
        const size_t before = hit.query_from, after = hit.query_length - hit.query_to;
        ReadHit one{.read = std::stoul(hit.query), .reversed = hit.query.ends_with('-'), .target = hit.target,
                    .length = hit.target_length, .from = hit.target_from, .to = hit.target_to, .before = before,
                    .after = after, .bases = hit.query_length, .cost = hit.differences + before + after};
        if (placed.contains(one.read)) {
            one.differences_at = std::move(hit.differences_at);
        }
        hits.push_back(std::move(one));
    }
}

/// Return the alignments of `reads` to `targets`, with where the differences are for the reads that have one to
/// any of the first `placed`. They are aligned `at_once` bases or fewer at a time, or one read.
vector<ReadHit> hits_of(const vector<string>& reads, const vector<NamedBases>& targets, const PathAligner& align,
                        size_t at_once, size_t placed = 0) {
    vector<ReadHit> hits;
    if (targets.empty()) {
        return hits;
    }
    set<string> with_places;
    for (size_t t = 0; t < placed; ++t) {
        with_places.insert(targets[t].first);
    }
    vector<NamedBases> queries;
    size_t held = 0;
    auto look = [&]() {
        add_hits(align(queries, targets), with_places, hits);
        queries.clear();
        held = 0;
    };
    for (size_t r = 0; r < reads.size(); ++r) {
        if (held > 0 && held + reads[r].size() > at_once) {
            look();
        }
        queries.emplace_back(std::to_string(r) + "+", reads[r]);
        queries.emplace_back(std::to_string(r) + "-", reverse_complement(reads[r]));
        held += reads[r].size();
    }
    if (held > 0) {
        look();
    }
    return hits;
}

/// The differences that a read has to two targets, over the part of it that both are beside, or nothing where
/// there is none: one target can end where the other goes on, which says nothing of whose the read is.
optional<pair<size_t, size_t>> costs_of(const ReadHit& one, const ReadHit& other) {
    const auto [from, to] = one.beside();
    auto [other_from, other_to] = other.beside();
    // The part as the one target is read, where the read is the other way round on the other.
    if (one.reversed != other.reversed) {
        std::tie(other_from, other_to) = pair(one.bases - other_to, one.bases - other_from);
    }
    const size_t start = std::max(from, other_from), stop = std::min(to, other_to);
    if (start >= stop) {
        return nullopt;
    }
    return pair(one.cost_in(start, stop), one.reversed == other.reversed
                                              ? other.cost_in(start, stop)
                                              : other.cost_in(one.bases - stop, one.bases - start));
}

/// Two unitigs joined by an overlap, with `BESIDE` bases or fewer before and after it.
struct Joined {
    string bases;
    /// Where the second starts, and the first ends.
    array<size_t, 2> ends{};
};

Joined joined_by(const string& first, const string& second, size_t overlap) {
    const size_t before = std::min(first.size(), overlap + BESIDE);
    return {.bases = first.substr(first.size() - before) + second.substr(overlap, BESIDE),
            .ends = {before - overlap, before}};
}

/// Add to `windows` what is beside each end of the overlap of `joined`.
void add_windows(const Joined& joined, vector<string>& windows) {
    for (const size_t end : joined.ends) {
        const size_t from = end - std::min(end, 2 * PAST);
        windows.push_back(joined.bases.substr(from, end + 2 * PAST - from));
    }
}

}

bool TailOverlap::borne_out() const {
    return clear() && across[0] >= TAIL_READS && across[1] >= TAIL_READS
           && std::ranges::all_of(rivals, [](const Rival& rival) { return rival.join >= TAIL_READS; });
}

WithoutTails without_tails(const UnitigGraph& graph, const PathAligner& align, const PathAligner& align_reads,
                           const UnitPathOptions& options) {
    WithoutTails found;
    found.graph = graph;
    if (!options.joining_reads || graph.lone.size() != graph.unitigs.size()) {
        return found;
    }
    // Each unitig forwards and then reversed. An end is that of the one that ends with it.
    vector<NamedBases> whole;
    unordered_map<string, size_t> named;
    for (const auto& [name, bases] : graph.unitigs) {
        named.emplace(name + "+", whole.size());
        whole.emplace_back(name + "+", bases);
        named.emplace(name + "-", whole.size());
        whole.emplace_back(name + "-", reverse_complement(bases));
    }
    // The links from each end, both ways round.
    vector<vector<pair<size_t, size_t>>> links(whole.size());
    for (const UnitigLink& link : graph.links) {
        const auto from = named.find(link.from + (link.from_reverse ? "-" : "+"));
        const auto to = named.find(link.to + (link.to_reverse ? "-" : "+"));
        if (from != named.end() && to != named.end()) {
            links[from->second].emplace_back(to->second, link.overlap);
            links[flip(to->second)].emplace_back(flip(from->second), link.overlap);
        }
    }
    // The ends without links at which the layout has one read alone. It leaves out reads that others hold,
    // so only the reads themselves say whether that is so.
    vector<size_t> ends;
    for (size_t x = 0; x < whole.size(); ++x) {
        const string& name = graph.unitigs[x / 2].first;
        // hifiasm names a circle with a `c`, which has no ends.
        if (links[x].empty() && !name.ends_with("c") && graph.lone[x / 2][x % 2 == 0 ? 1 : 0] > MOST_TAIL
            && whole[x].second.size() > LEAST_LEFT) {
            ends.push_back(x);
        }
    }
    found.looked_at = ends.size();
    if (ends.empty()) {
        return found;
    }

    // Of those, the ones that may overlap another unitig without a tail, which is found below and is shorter than
    // `BESIDE`. The layout does not bound it: its second read is laid out to an end, and can align less far.
    // An end that overlaps another with its tail has none, but a tail can be like the inside of another by itself.
    // So each such overlap is kept, and it counts once it is known that it goes on to before the tail.
    vector<size_t> most_tail(whole.size(), 0);
    vector<NamedBases> tips;
    // How far from its start a tip without any of its tail could start.
    vector<size_t> before_tip(whole.size(), 0);
    for (const size_t x : ends) {
        most_tail[x] = BESIDE;
        const string& bases = whole[x].second;
        const size_t length = std::min(options.tip + BESIDE, bases.size());
        before_tip[x] = length - std::min(options.tip, length);
        tips.emplace_back(whole[x].first, bases.substr(bases.size() - length));
    }
    set<size_t> without_tail;
    // For each end, how far back from it the overlaps with its tail go, and whether the other starts there.
    vector<vector<pair<size_t, bool>>> with_tail(whole.size());
    auto overlaps_with = [&](size_t x, size_t tail) {
        const size_t least = std::min(whole[x].second.size(), tail + options.tip);
        return std::ranges::any_of(with_tail[x], [&](const pair<size_t, bool>& overlap) {
            const auto& [back, starts] = overlap;
            return back > tail + options.end_slack && (starts || back + options.end_slack >= least);
        });
    };
    for (const PathHit& hit : align(tips, whole)) {
        const size_t x = named.at(hit.query), y = named.at(hit.target), beyond = hit.query_length - hit.query_to;
        if (x / 2 == y / 2 || hit.target_to - hit.target_from < options.min_overlap) {
            continue;
        }
        const bool has_tip = hit.query_from <= options.end_slack + before_tip[x];
        if (beyond <= options.end_slack) {
            with_tail[x].emplace_back(hit.query_length - hit.query_from, hit.target_from <= options.end_slack);
        }
        if (beyond <= options.end_slack + most_tail[x]
            && (has_tip || hit.target_from <= options.end_slack + most_tail[flip(y)])) {
            without_tail.insert(x);
        }
    }
    std::erase_if(ends, [&](size_t x) { return overlaps_with(x, most_tail[x]) || !without_tail.contains(x); });
    found.near = ends.size();
    if (ends.empty()) {
        return found;
    }

    // How far the reads reach at each of them.
    vector<size_t> tail(whole.size(), 0);
    {
        vector<string> windows;
        for (const size_t x : ends) {
            const string& bases = whole[x].second;
            windows.push_back(bases.substr(bases.size() - std::min(BESIDE, bases.size())));
        }
        const optional<vector<string>> reads = reads_sharing(windows, options.joining_reads, SHARED, MOST_READS);
        if (!reads) {
            found.stopped = "the ends have more reads than are looked at";
            return found;
        }
        const vector<ReadHit> hits = hits_of(*reads, graph.unitigs, align_reads, options.reads_at_once);
        vector<size_t> least(reads->size(), numeric_limits<size_t>::max());
        for (const ReadHit& hit : hits) {
            least[hit.read] = std::min(least[hit.read], hit.cost);
        }
        // Each read on an end: from where to where, and which.
        map<size_t, vector<tuple<size_t, size_t, size_t>>> on;
        for (const ReadHit& hit : hits) {
            // A read is of a unitig that it fits about as well as any, or that it goes on past.
            if (hit.cost > least[hit.read] + SAME_UNITIG && std::max(hit.before, hit.after) < PAST) {
                continue;
            }
            const size_t x = named.at(hit.target + "+");
            on[x].emplace_back(hit.from, hit.to, hit.read);
            on[flip(x)].emplace_back(hit.length - hit.to, hit.length - hit.from, hit.read);
        }
        for (const size_t x : ends) {
            const size_t size = whole[x].second.size();
            const size_t start = size - std::min(BESIDE, size);
            vector<tuple<size_t, size_t, size_t>>& reaching = on[x];
            if (reaching.empty()) {
                continue;
            }
            std::ranges::sort(reaching);
            const size_t furthest = std::get<2>(*std::ranges::max_element(reaching, {}, [](const auto& read) {
                return std::get<1>(read);
            }));
            size_t reach = start;
            for (const auto& [from, to, read] : reaching) {
                if (read != furthest && from <= std::max(start, reach - std::min(reach, PAST)) && to > reach) {
                    reach = to;
                }
            }
            // The other end's links have to be on what is left.
            size_t held = LEAST_LEFT;
            for (const auto& [_, overlap] : links[flip(x)]) {
                held = std::max(held, overlap);
            }
            if (reach > start && size - reach > MOST_TAIL && reach > held && !overlaps_with(x, size - reach)) {
                tail[x] = size - reach;
            }
        }
        for (size_t x = 0; x < whole.size(); x += 2) {
            // With both tails off there may be next to nothing left.
            if (tail[x] + tail[flip(x)] + LEAST_LEFT > whole[x].second.size()) {
                tail[x] = tail[flip(x)] = 0;
            }
        }
    }

    // Which unitigs the ends overlap, as `trace_unit` finds it.
    vector<NamedBases> cut;
    for (size_t x = 0; x < whole.size(); ++x) {
        const string& bases = whole[x].second;
        cut.emplace_back(whole[x].first, bases.substr(tail[flip(x)], bases.size() - tail[flip(x)] - tail[x]));
    }
    auto tip = [&](const string& bases) { return bases.substr(bases.size() - std::min(options.tip, bases.size())); };
    // The bases of the overlap, and the differences, by the end and the unitig that starts there.
    using EndsOn = map<pair<size_t, size_t>, vector<pair<size_t, size_t>>>;
    auto ends_on = [&](const vector<NamedBases>& tips, const vector<NamedBases>& targets) {
        EndsOn on;
        if (tips.empty() || targets.empty()) {
            return on;
        }
        for (const PathHit& hit : align(tips, targets)) {
            const size_t beyond = hit.query_length - hit.query_to;
            const size_t x = named.at(hit.query), y = named.at(hit.target);
            if (hit.target_to - hit.target_from >= options.min_overlap && beyond <= options.end_slack
                && std::min(hit.query_from, hit.target_from) <= options.end_slack && x / 2 != y / 2) {
                on[{x, y}].emplace_back(hit.target_to + beyond, hit.differences);
            }
        }
        return on;
    };
    tips.clear();
    for (const size_t x : ends) {
        if (tail[x] > 0) {
            ++found.tails;
            tips.emplace_back(cut[x].first, tip(cut[x].second));
        }
    }
    const EndsOn there = ends_on(tips, cut);
    // The same overlaps from the other unitig's end, with all others of it, and those from their other ends.
    auto ends_from = [&](const set<size_t>& from, const vector<NamedBases>& targets) {
        tips.clear();
        for (const size_t x : from) {
            tips.emplace_back(cut[x].first, tip(cut[x].second));
        }
        return ends_on(tips, targets);
    };
    EndsOn on = there;
    set<size_t> back_from, others_from;
    for (const auto& [which, _] : there) {
        back_from.insert(flip(which.second));
    }
    std::erase_if(back_from, [&](size_t x) { return tail[x] > 0; });
    on.merge(ends_from(back_from, cut));
    set<size_t> starts;
    for (const auto& [which, _] : there) {
        starts.insert(which.second);
    }
    vector<NamedBases> overlapped;
    for (const size_t y : starts) {
        overlapped.push_back(cut[y]);
    }
    for (const auto& [which, _] : on) {
        others_from.insert(flip(which.second));
    }
    std::erase_if(others_from, [&](size_t x) { return tail[x] > 0 || back_from.contains(x); });
    on.merge(ends_from(others_from, overlapped));

    // The bases and the differences of the overlaps of `x` with the start of `y` that both ends have alike,
    // shorter than either unitig, and no shorter than all that the assembler links either end by.
    auto least_linked = [&](size_t x) {
        size_t least = links[x].empty() ? 0 : numeric_limits<size_t>::max();
        for (const auto& [_, overlap] : links[x]) {
            least = std::min(least, overlap);
        }
        return least;
    };
    auto agreed = [&](size_t x, size_t y) {
        vector<pair<size_t, size_t>> lengths;
        const auto one = on.find({x, y}), other = on.find({flip(y), flip(x)});
        if (one == on.end() || other == on.end()) {
            return lengths;
        }
        const size_t least = std::max(least_linked(x), least_linked(flip(y)));
        const size_t most = std::min(cut[x].second.size(), cut[y].second.size()) - 1;
        for (const auto& [bases, differences] : one->second) {
            for (const auto& [as_long, other_differences] : other->second) {
                if (bases + options.end_slack >= least && bases <= most
                    && std::max(bases, as_long) - std::min(bases, as_long) <= options.end_slack) {
                    lengths.emplace_back(bases, std::max(differences, other_differences));
                }
            }
        }
        return lengths;
    };
    struct Candidate {
        size_t from;
        size_t to;
        size_t bases;
        size_t differences;
        size_t other_lengths;
    };
    vector<Candidate> candidates;
    set<size_t> overlapping;
    // The unitigs at each end, counted alike for both of an overlap, and by the assembler's links as well.
    map<size_t, set<size_t>> partners;
    for (const auto& [which, _] : on) {
        const auto& [x, y] = which;
        vector<pair<size_t, size_t>> lengths = agreed(x, y);
        if (lengths.empty()) {
            continue;
        }
        partners[x].insert(y);
        partners[flip(y)].insert(flip(x));
        // Where both are ends with tails it is here both ways round.
        if (tail[x] == 0 || (tail[flip(y)] > 0 && which > pair(flip(y), flip(x)))) {
            continue;
        }
        // The one with the fewest differences, and of those the longest; and how many others there are.
        // Alignments that end within the slack of each other are of one length.
        const auto [bases, differences] = *std::ranges::min_element(lengths, {}, [](const auto& length) {
            return pair(length.second, -(int64_t)length.first);
        });
        std::ranges::sort(lengths);
        size_t others = 0, last = 0;
        for (const auto& [length, _] : lengths) {
            if (std::max(length, bases) - std::min(length, bases) > options.end_slack
                && (others == 0 || length - last > options.end_slack)) {
                ++others;
                last = length;
            }
        }
        candidates.push_back({x, y, bases, differences, others});
        overlapping.insert({x, flip(y)});
    }
    found.alone = std::ranges::count_if(ends, [&](size_t x) { return tail[x] > 0 && !overlapping.contains(x); });
    if (candidates.empty()) {
        return found;
    }
    for (const Candidate& candidate : candidates) {
        for (const auto& [to, _] : links[flip(candidate.to)]) {
            partners[flip(candidate.to)].insert(to);
        }
    }

    // How many ways there are on from an end. A unitig there is no way of its own where it overlaps another
    // of them by as much as where the two start on the end has them overlap: that one goes on with it.
    auto overlaps_of = [&](size_t x, size_t y) {
        vector<size_t> lengths;
        for (const auto& [bases, _] : agreed(x, y)) {
            lengths.push_back(bases);
        }
        for (const auto& [to, overlap] : links[x]) {
            if (to == y) {
                lengths.push_back(overlap);
            }
        }
        return lengths;
    };
    auto goes_on_with = [&](size_t x, size_t first, size_t second) {
        for (const size_t longer : overlaps_of(x, first)) {
            for (const size_t shorter : overlaps_of(x, second)) {
                for (const size_t between : overlaps_of(first, second)) {
                    // The second starts `longer - shorter` bases after the first does.
                    const size_t left = between + longer, right = cut[first].second.size() + shorter;
                    if (longer > shorter && std::max(left, right) - std::min(left, right) <= options.end_slack) {
                        return true;
                    }
                }
            }
        }
        return false;
    };
    auto ways_on = [&](size_t x) {
        const set<size_t>& all = partners[x];
        return (size_t)std::ranges::count_if(all, [&](size_t first) {
            return std::ranges::none_of(all, [&](size_t second) { return goes_on_with(x, first, second); });
        });
    };

    // What reads say of each that is clear, and of the assembler's links at the same ends.
    vector<string> windows;
    vector<NamedBases> ways;
    vector<Joined> joins(candidates.size());
    map<tuple<size_t, size_t, size_t>, size_t> rival_place;
    vector<Joined> rivals;
    vector<vector<size_t>> beside(candidates.size());
    for (size_t i = 0; i < candidates.size(); ++i) {
        const auto& [x, y, bases, differences, others] = candidates[i];
        TailOverlap overlap{.from = cut[x].first, .to = cut[y].first, .from_tail = tail[x], .to_tail = tail[flip(y)],
                            .bases = bases, .differences = differences, .other_lengths = others,
                            .partners = std::max(ways_on(x), ways_on(flip(y)))};
        if (!overlap.clear()) {
            found.overlaps.push_back(std::move(overlap));
            continue;
        }
        joins[i] = joined_by(cut[x].second, cut[y].second, bases);
        add_windows(joins[i], windows);
        ways.emplace_back("join" + std::to_string(i), joins[i].bases);
        // The first unitig's end has no links, or it would have no tail.
        for (const auto& [to, linked] : links[flip(y)]) {
            const size_t from = flip(to);
            if (linked >= std::min(cut[from].second.size(), cut[y].second.size())) {
                continue;
            }
            const auto [place, fresh] = rival_place.try_emplace({from, y, linked}, rivals.size());
            if (fresh) {
                rivals.push_back(joined_by(cut[from].second, cut[y].second, linked));
                add_windows(rivals.back(), windows);
                ways.emplace_back("link" + std::to_string(place->second), rivals.back().bases);
            }
            beside[i].push_back(place->second);
            overlap.rivals.push_back({.from = cut[from].first, .to = cut[y].first, .bases = linked});
        }
        found.overlaps.push_back(std::move(overlap));
    }
    if (ways.empty()) {
        return found;
    }
    // Each unitig's own reads are at either end of an overlap of two copies of a repeat, and fit the first better
    // than a link's unitig does. Only reads across all of it say that the one goes on to the other.
    vector<EndOverlap> asked;
    vector<size_t> asked_of;
    for (size_t i = 0; i < candidates.size(); ++i) {
        if (found.overlaps[i].clear()) {
            asked.push_back({candidates[i].from, candidates[i].to, candidates[i].bases});
            asked_of.push_back(i);
        }
    }
    const vector<OverlapReads> said = reads_across(cut, asked, options.joining_reads);
    for (size_t k = 0; k < asked.size(); ++k) {
        found.overlaps[asked_of[k]].reads = said[k];
    }
    const size_t joined_ways = ways.size();
    ways.insert(ways.end(), graph.unitigs.begin(), graph.unitigs.end());
    const optional<vector<string>> reads = reads_sharing(windows, options.joining_reads, SHARED, MOST_READS);
    if (!reads) {
        found.stopped = "the overlaps have more reads than are looked at";
        return found;
    }
    map<string, vector<ReadHit>> on_ways;
    // The alignments of each read to anything.
    vector<vector<const ReadHit*>> of_read(reads->size());
    for (ReadHit& hit : hits_of(*reads, ways, align_reads, options.reads_at_once, joined_ways)) {
        on_ways[hit.target].push_back(std::move(hit));
    }
    for (const auto& [_, hits] : on_ways) {
        for (const ReadHit& hit : hits) {
            of_read[hit.read].push_back(&hit);
        }
    }
    // Whether the read fits nothing else better than this.
    auto fits_best = [&](const ReadHit& hit) {
        return std::ranges::none_of(of_read[hit.read], [&](const ReadHit* other) {
            const auto costs = costs_of(hit, *other);
            return costs && costs->first > costs->second + SAME_WAY;
        });
    };
    for (size_t i = 0; i < candidates.size(); ++i) {
        TailOverlap& overlap = found.overlaps[i];
        // The best alignment of each read, either way round.
        using Best = map<pair<size_t, bool>, const ReadHit*>;
        auto keep_best = [](Best& best, const ReadHit& hit) {
            const ReadHit*& kept = best.try_emplace({hit.read, hit.reversed}, &hit).first->second;
            kept = hit.cost < kept->cost ? &hit : kept;
        };
        Best joined;
        array<set<size_t>, 2> across;
        for (const ReadHit& hit : on_ways["join" + std::to_string(i)]) {
            keep_best(joined, hit);
            array<bool, 2> over{};
            for (int end = 0; end < 2; ++end) {
                over[end] = hit.whole() && hit.from + PAST <= joins[i].ends[end] && hit.to >= joins[i].ends[end] + PAST;
            }
            if ((over[0] || over[1]) && fits_best(hit)) {
                for (int end = 0; end < 2; ++end) {
                    if (over[end]) {
                        across[end].insert(hit.read);
                    }
                }
            }
        }
        overlap.across = {across[0].size(), across[1].size()};
        for (size_t k = 0; k < beside[i].size(); ++k) {
            const Joined& link = rivals[beside[i][k]];
            // The reads across the link's overlap.
            Best crossing;
            for (const ReadHit& hit : on_ways["link" + std::to_string(beside[i][k])]) {
                if (hit.whole() && hit.from + PAST / 2 <= link.ends[0] && hit.to >= link.ends[1] + PAST / 2) {
                    keep_best(crossing, hit);
                }
            }
            // A read counts once, though it can be across both ways round, and not at all where those differ.
            set<size_t> by_join, by_link;
            for (const auto& [read, on_link] : crossing) {
                const auto other = joined.find(read);
                if (other == joined.end()) {
                    by_link.insert(read.first);
                } else if (const auto costs = costs_of(*other->second, *on_link)) {
                    if (costs->first + SAME_WAY < costs->second) {
                        by_join.insert(read.first);
                    } else if (costs->second + SAME_WAY < costs->first) {
                        by_link.insert(read.first);
                    }
                }
            }
            auto& [from, to, bases, join, by] = overlap.rivals[k];
            join = std::ranges::count_if(by_join, [&](size_t read) { return !by_link.contains(read); });
            by = std::ranges::count_if(by_link, [&](size_t read) { return !by_join.contains(read); });
        }
    }

    // Only the tails that keep a join out are left off, each once, however many joins it keeps out.
    auto joined_by_reads = [&](const vector<size_t>& with) {
        TailJoins joined;
        for (const size_t i : with) {
            const auto& [x, y, bases, differences, others] = candidates[i];
            const bool to_tail = tail[flip(y)] > 0;
            joined.joins.push_back(
                {.link = {.from = graph.unitigs[x / 2].first, .from_reverse = x % 2 == 1,
                          .to = graph.unitigs[y / 2].first, .to_reverse = y % 2 == 1, .overlap = bases},
                 .differences = differences, .to_tail = to_tail});
            for (const size_t end : {x, flip(y)}) {
                if (tail[end] > 0) {
                    joined.cut.resize(graph.unitigs.size());
                    joined.cut[end / 2][end % 2 == 0 ? 1 : 0] = tail[end];
                }
            }
        }
        return joined;
    };
    vector<size_t> taken, open;
    for (size_t i = 0; i < candidates.size(); ++i) {
        if (found.overlaps[i].taken()) {
            taken.push_back(i);
        } else if (found.overlaps[i].open()) {
            open.push_back(i);
        }
    }
    found.graph = without_tails(graph, joined_by_reads(taken));
    auto at_one_end = [&](size_t i, size_t j) {
        const Candidate &one = candidates[i], &other = candidates[j];
        return one.from == other.from || one.to == other.to || one.from == flip(other.to) || flip(one.to) == other.from;
    };
    std::erase_if(open, [&](size_t i) {
        return found.overlaps[i].kept_out = std::ranges::any_of(taken, [&](size_t j) { return at_one_end(i, j); });
    });
    found.open = open.size();
    const auto sets = sets_of_joins(open.size(), [&](size_t i, size_t j) { return at_one_end(open[i], open[j]); });
    if (!sets) {
        found.stopped = "the joins that reads leave open go together in too many ways";
        return found;
    }
    for (const vector<size_t>& together : *sets) {
        vector<size_t> with = taken;
        for (const size_t i : together) {
            with.push_back(open[i]);
        }
        found.with_open.push_back(joined_by_reads(with));
    }
    return found;
}

UnitigGraph without_tails(const UnitigGraph& graph, const TailJoins& joins) {
    UnitigGraph joined = graph;
    joined.tail_joins = joins.joins;
    joined.cut = joins.cut;
    for (size_t u = 0; u < joins.cut.size(); ++u) {
        const auto& [before, after] = joins.cut[u];
        string& left = joined.unitigs[u].second;
        if (before > 0 || after > 0) {
            left = left.substr(before, left.size() - before - after);
        }
    }
    return joined;
}

optional<vector<vector<size_t>>> sets_of_joins(size_t joins, const function<bool(size_t, size_t)>& at_one_end,
                                               size_t most) {
    vector<vector<size_t>> sets;
    for (size_t i = 0; i < joins; ++i) {
        if (sets.empty()) {
            sets.emplace_back();
        }
        set<vector<size_t>> next;
        for (const vector<size_t>& before : sets) {
            vector<size_t> together;
            std::ranges::copy_if(before, std::back_inserter(together), [&](size_t j) { return !at_one_end(i, j); });
            if (together.size() < before.size()) {
                next.insert(before);
            }
            together.push_back(i);
            next.insert(std::move(together));
        }
        // One that is a part of another is not one of the largest.
        sets.clear();
        for (const vector<size_t>& one : next) {
            if (std::ranges::none_of(next, [&](const vector<size_t>& other) {
                    return other.size() > one.size() && std::ranges::includes(other, one);
                })) {
                sets.push_back(one);
            }
        }
        if (sets.size() > most) {
            return nullopt;
        }
    }
    return sets;
}

vector<char> keeping_choices(const vector<map<string, size_t>>& without, const vector<optional<map<string, size_t>>>& chosen,
                             const function<void(const string&, const vector<size_t>&)>& report) {
    vector<char> keeps;
    for (const auto& one : chosen) {
        keeps.push_back(one.has_value());
    }
    for (bool changed = true; changed;) {
        changed = false;
        map<string, size_t> times;
        for (size_t u = 0; u < without.size(); ++u) {
            for (const auto& [name, count] : keeps[u] ? *chosen[u] : without[u]) {
                times[name] += count;
            }
        }
        for (const auto& [name, count] : times) {
            if (count <= 2) {
                continue;
            }
            vector<size_t> back;
            for (size_t u = 0; u < without.size(); ++u) {
                if (keeps[u] && chosen[u]->contains(name)) {
                    back.push_back(u);
                }
            }
            if (!back.empty()) {
                for (const size_t u : back) {
                    keeps[u] = false;
                }
                report(name, back);
                changed = true;
                break;
            }
        }
    }
    return keeps;
}

string tail_lines(const WithoutTails& found, const string& about) {
    if (found.looked_at == 0) {
        return "";
    }
    ostringstream lines;
    lines << about << ": ends without links that one read alone is laid out to " << found.looked_at
          << ", that may overlap another without it " << found.near
          << ", with a tail " << found.tails << ", overlapping nothing without it " << found.alone
          << ", overlaps " << found.overlaps.size() << ", taken "
          << std::ranges::count_if(found.overlaps, &TailOverlap::taken) << ", open " << found.open
          << ", not tried " << std::ranges::count_if(found.overlaps, &TailOverlap::kept_out)
          << (found.stopped.empty() ? "" : "; stopped: " + found.stopped) << endl;
    for (const TailOverlap& overlap : found.overlaps) {
        lines << about << ": tail overlap " << overlap.from << ' ' << overlap.to << ' ' << overlap.bases
              << " bases, without " << overlap.from_tail << " and " << overlap.to_tail
              << " bases, differences at its ends " << overlap.differences << ", other lengths "
              << overlap.other_lengths << ", unitigs at an end " << overlap.partners << ", reads across its ends "
              << overlap.across[0] << ' ' << overlap.across[1] << ", reads for it and for each link there";
        for (const TailOverlap::Rival& rival : overlap.rivals) {
            lines << ' ' << rival.from << ' ' << rival.to << ' ' << rival.bases << ": " << rival.join << ' ' << rival.link << ',';
        }
        if (overlap.clear()) {
            lines << (overlap.rivals.empty() ? " none," : "") << " reads across all of it " << overlap.reads.across << ", by another way "
                  << overlap.reads.other_after << " after and " << overlap.reads.other_before << " before"
                  << (overlap.reads.tested ? "" : ", untested");
        }
        lines << ": " << (overlap.taken() ? "taken" : overlap.kept_out ? "not tried, as a join that is taken is at the same end"
                          : overlap.open() ? "open" : !overlap.clear() ? "left, ambiguous"
                          : overlap.borne_out() ? "left, as reads go another way" : "left") << endl;
    }
    return lines.str();
}

}

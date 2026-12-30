#include "path_search.hpp"
#include "perfect_matching.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <utility>

namespace vg {
namespace multipass {

using std::array;
using std::optional;
using std::pair;
using std::vector;

namespace {

/// Costs are whole numbers of these.
constexpr double PER_UNIT = 1 << 24;
/// Each step costs this many more, so that of pairs that cost the same the one of fewest steps is
/// cheapest. It is a millionth, and above what rounding makes of a few costs.
constexpr int64_t STEP = 16;
constexpr size_t NOWHERE = std::numeric_limits<size_t>::max();

/// How often a step, a fit or a unitig is taken at least and at most.
struct Range {
    char least = 0;
    char most = MOST_USES;
};

/// Which pairs a part of the search is about.
struct Part {
    /// Of the steps and then of the fits.
    vector<Range> uses;
    vector<Range> unitigs;
};

/// The cheapest matching of a part.
struct Matched {
    vector<int> uses;
    int64_t cost = 0;
    /// How much dearer a matching is that takes each step or fit once more, at least.
    vector<int64_t> dearer;
};

/// The most bytes that the parts of a search that are still open may have. The search ends there, as it
/// does where it has spent its budget.
constexpr size_t MOST_OPEN = 2'000'000'000;

/// The work of `cheapest_paths`.
class Search {
public:
    Search(const PathProblem& problem, double budget, size_t most_ways = MOST_WAYS);

    /// Return the cheapest pair and what the others cost. With `start` the search has that pair to begin
    /// with.
    PathAnswer run(double margin, const optional<PathPair>& start = std::nullopt);

    /// Look for one pair and no more.
    PathAnswer any();

    /// Look for the cheapest pair that costs less than `below`, and not for what the others cost.
    PathAnswer cheaper_than(double below);

    /// Return the cheapest matching of a part, or nothing where there is none. It need not be right
    /// where no pair costs `limit` or less.
    optional<Matched> match(const Part& part, int64_t limit);

    Part whole() const {
        Part part{vector<Range>(joins.size()), vector<Range>(problem.left_out.size())};
        for (size_t u = 0; u < part.unitigs.size(); ++u) {
            part.unitigs[u].most = (char)problem.most[u];
        }
        return part;
    }

private:
    /// A step or a fit, as what it joins: an end of a unitig, which is the oriented unitig that
    /// starts there, or a flank, numbered after them.
    struct Join {
        size_t a, b;
        int64_t cost;
    };

    /// The search of one part, which it splits into smaller ones.
    struct Hunt {
        struct Open {
            Part part;
            Matched matched;
            /// Whether it is two paths.
            bool pair = false;
            /// `Shares::crossed`, where nothing is astray.
            vector<char> crossed;
        };
        /// The parts by the least that a pair in them costs, and then in order.
        std::map<pair<int64_t, size_t>, Open> open;
        size_t made = 0;
        /// The bytes of the open parts, about.
        size_t bytes = 0;
        /// The cheapest pair so far.
        optional<Matched> best;
        /// What a pair can cost at most to be of use.
        int64_t limit = std::numeric_limits<int64_t>::max();
    };

    static size_t bytes_of(const Hunt::Open& open) {
        return sizeof(Hunt::Open) + (open.part.uses.size() + open.part.unitigs.size()) * sizeof(Range)
               + open.matched.uses.size() * sizeof(int) + open.matched.dearer.size() * sizeof(int64_t)
               + open.crossed.size();
    }

    struct Found {
        optional<Matched> pair;
        int64_t least = std::numeric_limits<int64_t>::max();
        bool proved = false;
    };

    /// How often each unit's paths take each join.
    struct Shares {
        vector<vector<int>> of_unit;
        std::set<pair<size_t, size_t>> goes_on;
        /// Where there is no way that takes each path to a flank of its own unit: the ends and flanks
        /// of a part of the matching that has none, marked by 1.
        vector<char> crossed;
        /// Whether it is not known, as there were too many ways.
        bool unknown = false;
    };

    static int64_t whole_cost(double cost) { return std::llround(cost * PER_UNIT); }

    /// Return the cheapest pair in the part, among those that cost `limit` or less, or with `any` the
    /// first that is found. `best` is one that is known already.
    Found cheapest_in(Part part, int64_t limit, bool any = false, optional<Matched> best = std::nullopt);

    /// Match the whole, which says of each step and fit how much dearer it makes any pair. Return
    /// whether there is a matching.
    bool match_whole();

    /// Return a pair as the matching that it is, without what others cost.
    Matched as_matched(const PathPair& pair) const;

    /// Return the ends and flanks that a matching takes and that are not on two paths, one part of
    /// it, or nothing where it is two paths. They are marked by 1.
    optional<vector<char>> astray(const Matched& matched) const;

    /// Add a part to the search, unless nothing in it can be cheap enough.
    void add(Hunt& hunt, Part part);

    /// Add what there is in `from`, whose matching is not two paths of each unit, in smaller parts.
    void split(Hunt& hunt, const Hunt::Open& from);

    /// Return whether each path gets to a flank of its own unit. Where that is not known the search has
    /// to end, and it says that nothing is proved.
    bool ways_known(const Shares& shares) {
        spent += shares.unknown ? 2.0 * std::max(budget, 1.0) : 0.0;
        return !shares.unknown && shares.crossed.empty();
    }

    /// Return a matching without its circles, where that leaves two paths.
    optional<Matched> without_circles(Matched matched) const;

    PathPair as_pair(const Matched& matched);

    /// Share a matching that has nothing astray among the units.
    Shares share_out(const Matched& matched);

    /// Return the number for each end and flank of the part of the matching that it is in.
    vector<size_t> parts_of(const Matched& matched) const;

    /// Return how often a matching takes each unitig.
    vector<int> times_taken(const Matched& matched) const;

    const PathProblem& problem;
    const double budget;
    const size_t most_ways;
    /// The pair that the search began with, and how each unit's paths take it.
    struct Began {
        vector<int> uses;
        vector<vector<int>> of_unit;
    };
    optional<Began> began_with;
    double spent = 0.0;
    size_t matchings = 0;
    vector<Join> joins;
    /// The first flank, and the end of them. Those of a unit are its two before it and its two after it.
    size_t flanks;
    size_t ends;
    /// How the paths of the cheapest pair go on from the ends of unitigs, as the joins there, the
    /// lower first.
    std::set<pair<size_t, size_t>> goes_on;
    /// What the whole's matching says of each step and fit.
    int64_t root = 0;
    vector<int64_t> root_dearer;
};

Search::Search(const PathProblem& p, double b, size_t w)
    : problem(p), budget(b), most_ways(w), flanks(2 * p.left_out.size()), ends(flanks + 4 * (size_t)p.units) {
    for (const PathProblem::Step& step : problem.steps) {
        joins.push_back({step.from ^ 1, step.to, whole_cost(step.cost) + STEP});
    }
    for (const PathProblem::Fit& fit : problem.fits) {
        joins.push_back({flanks + 4 * (fit.strand / 2) + 2 * fit.side + fit.strand % 2,
                         fit.side == 0 ? fit.unitig : fit.unitig ^ 1, whole_cost(fit.cost)});
    }
    root_dearer.assign(joins.size(), 0);
}

optional<Matched> Search::match(const Part& part, int64_t limit) {
    ++matchings;
    Matched found;
    found.uses.assign(joins.size(), 0);
    found.dearer.assign(joins.size(), std::numeric_limits<int64_t>::max() / 4);
    // The first free of the nodes of each end and flank. What is taken anyway uses them up.
    vector<int> used(ends, 0);
    auto places = [&](size_t end) {
        return end >= flanks ? 1 : (int)part.unitigs[end / 2].most;
    };
    int64_t fixed = 0;
    for (size_t j = 0; j < joins.size(); ++j) {
        for (int i = 0; i < part.uses[j].least; ++i) {
            ++used[joins[j].a];
            ++used[joins[j].b];
            ++found.uses[j];
            fixed += joins[j].cost;
        }
    }
    for (size_t end = 0; end < used.size(); ++end) {
        if (used[end] > places(end)) {
            return std::nullopt;
        }
    }
    // The joins that can be taken once more, and the ends that they come to.
    vector<char> met(ends, 0);
    std::fill(met.begin() + (long)flanks, met.end(), 1);
    vector<size_t> free;
    for (size_t j = 0; j < joins.size(); ++j) {
        const Join& join = joins[j];
        const int needs = join.a == join.b ? 2 : 1;
        if (part.uses[j].least < part.uses[j].most
            && used[join.a] + needs <= places(join.a) && used[join.b] + needs <= places(join.b)
            && root_dearer[j] <= limit - root) {
            free.push_back(j);
            met[join.a] = met[join.b] = 1;
        }
    }
    vector<size_t> first(ends, NOWHERE);
    size_t nodes = 0;
    auto open_end = [&](size_t end) {
        first[end] = nodes;
        nodes += (size_t)(places(end) - used[end]);
    };
    auto node = [&](size_t end, int place) { return first[end] + (size_t)(place - used[end]); };
    vector<MatchingEdge> edges;
    vector<size_t> join_of;
    auto add_edge = [&](size_t a, size_t b, int64_t cost, size_t join) {
        edges.push_back({a, b, cost});
        join_of.push_back(join);
    };
    for (size_t u = 0; u < problem.left_out.size(); ++u) {
        const array<size_t, 2> both{2 * u, 2 * u + 1};
        const int64_t cost = whole_cost(problem.left_out[u]);
        const int least = part.unitigs[u].least;
        if (!met[both[0]] && !met[both[1]] && used[both[0]] == used[both[1]]) {
            if (used[both[0]] < least) {
                return std::nullopt;
            }
            fixed += used[both[0]] == 0 ? cost : 0;
            continue;
        }
        open_end(both[0]);
        open_end(both[1]);
        for (int place = std::max({used[both[0]], used[both[1]], least}); place < places(both[0]); ++place) {
            add_edge(node(both[0], place), node(both[1], place), place == 0 ? cost : 0, NOWHERE);
        }
    }
    for (size_t f = flanks; f < ends; ++f) {
        open_end(f);
    }
    for (const size_t j : free) {
        const auto& [a, b, cost] = joins[j];
        if (a == b) {
            add_edge(node(a, 0), node(a, 1), cost, j);
            continue;
        }
        const int more = part.uses[j].most - part.uses[j].least;
        if (more >= std::min(places(a) - used[a], places(b) - used[b])) {
            for (int p = used[a]; p < places(a); ++p) {
                for (int q = used[b]; q < places(b); ++q) {
                    add_edge(node(a, p), node(b, q), cost, j);
                }
            }
            continue;
        }
        // It can be taken once and no more, and both ends have two places. Two nodes between them
        // are matched to each other where it is not taken.
        const size_t near = nodes++, far = nodes++;
        add_edge(near, far, 0, NOWHERE);
        for (int p = used[a]; p < places(a); ++p) {
            add_edge(node(a, p), near, cost, j);
        }
        for (int q = used[b]; q < places(b); ++q) {
            add_edge(far, node(b, q), 0, NOWHERE);
        }
    }
    spent += (double)nodes * (double)edges.size();
    const optional<PerfectMatching> matching = cheapest_perfect_matching(nodes, edges);
    if (!matching) {
        return std::nullopt;
    }
    found.cost = fixed + matching->cost;
    for (size_t k = 0; k < edges.size(); ++k) {
        if (join_of[k] != NOWHERE) {
            found.dearer[join_of[k]] = std::min(found.dearer[join_of[k]], matching->dearer[k]);
            found.uses[join_of[k]] += matching->edge_of[edges[k].a] == k;
        }
    }
    return found;
}

vector<size_t> Search::parts_of(const Matched& matched) const {
    vector<size_t> group(ends);
    std::iota(group.begin(), group.end(), 0);
    auto find = [&](size_t x) {
        while (group[x] != x) {
            x = group[x] = group[group[x]];
        }
        return x;
    };
    for (size_t u = 0; u < flanks; u += 2) {
        group[find(u)] = find(u + 1);
    }
    for (size_t j = 0; j < joins.size(); ++j) {
        if (matched.uses[j] > 0) {
            group[find(joins[j].a)] = find(joins[j].b);
        }
    }
    for (size_t x = 0; x < ends; ++x) {
        group[x] = find(x);
    }
    return group;
}

optional<vector<char>> Search::astray(const Matched& matched) const {
    const vector<size_t> part = parts_of(matched);
    vector<char> taken(ends, 0);
    for (size_t j = 0; j < joins.size(); ++j) {
        if (matched.uses[j] > 0) {
            taken[joins[j].a] = taken[joins[j].b] = 1;
        }
    }
    // The parts with a path, and those where a unit has more flanks on one side than on the other.
    vector<char> on_path(ends, 0), uneven(ends, 0);
    for (size_t unit = flanks; unit < ends; unit += 4) {
        for (size_t f = unit; f < unit + 4; ++f) {
            const auto here = [&](size_t g) { return part[g] == part[f]; };
            on_path[part[f]] = 1;
            uneven[part[f]] |= here(unit) + here(unit + 1) != here(unit + 2) + here(unit + 3);
        }
    }
    // Of more than one, that which can be left by the fewest joins.
    std::map<size_t, size_t> ways;
    for (size_t x = 0; x < ends; ++x) {
        if (taken[x] && (uneven[part[x]] || !on_path[part[x]])) {
            ways[part[x]] = 0;
        }
    }
    if (ways.empty()) {
        return std::nullopt;
    }
    for (const Join& join : joins) {
        const size_t a = part[join.a], b = part[join.b];
        if (a != b) {
            for (const size_t x : {a, b}) {
                if (const auto at = ways.find(x); at != ways.end()) {
                    ++at->second;
                }
            }
        }
    }
    const size_t least = std::ranges::min_element(ways, {}, [](const auto& w) { return w.second; })->first;
    vector<char> in(ends, 0);
    for (size_t x = 0; x < ends; ++x) {
        in[x] = part[x] == least;
    }
    return in;
}

Search::Shares Search::share_out(const Matched& matched) {
    Shares shares;
    if (problem.units == 1) {
        // Any two paths of one unit can be put right.
        return shares;
    }
    // Each time that a join is taken is a wire, and its two ends are twice its number and one more.
    vector<size_t> join_of;
    vector<vector<size_t>> at(ends);
    for (size_t j = 0; j < joins.size(); ++j) {
        for (int i = 0; i < matched.uses[j]; ++i) {
            at[joins[j].a].push_back(2 * join_of.size());
            at[joins[j].b].push_back(2 * join_of.size() + 1);
            join_of.push_back(j);
        }
    }
    // What is at the other end of what has been put together from each end of a wire.
    vector<uint32_t> other(2 * join_of.size());
    for (size_t w = 0; w < other.size(); ++w) {
        other[w] = (uint32_t)(w ^ 1);
    }
    // What is put together as far as a flank ends at that unit and side, whichever strand's it is: the
    // unit's two strands can change places. Twice the unit and one more after it, from here.
    const size_t reached = other.size();
    for (size_t f = flanks; f < ends; ++f) {
        if (at[f].size() == 1) {
            other[at[f][0] ^ 1] = (uint32_t)(reached + (f - flanks) / 2);
        }
    }
    auto connect = [&](vector<uint32_t>& to, size_t v, size_t w) {
        const size_t a = to[v], b = to[w];
        if (a == w) {
            return false;
        }
        if (a < reached) {
            to[a] = (uint32_t)b;
        }
        if (b < reached) {
            to[b] = (uint32_t)a;
        }
        // These two are done with, whatever they were.
        to[v] = to[w] = 0;
        // A path from flank to flank is of one unit, from before it to after it.
        return a < reached || b < reached || (a ^ b) == 1;
    };
    const vector<size_t> part = parts_of(matched);
    std::map<size_t, vector<size_t>> twice;
    std::set<size_t> wrong;
    // How each end of a wire at a unitig goes on.
    vector<size_t> next(other.size(), NOWHERE);
    for (size_t u = 0; u < flanks / 2; ++u) {
        const vector<size_t>&in = at[2 * u], &out = at[2 * u + 1];
        if (in.size() == 1) {
            next[in[0]] = out[0];
            next[out[0]] = in[0];
            if (!connect(other, in[0], out[0])) {
                wrong.insert(part[2 * u]);
            }
        } else if (in.size() == 2) {
            twice[part[2 * u]].push_back(u);
        }
    }
    for (const auto& [group, all] : twice) {
        if (wrong.contains(group)) {
            continue;
        }
        // The unitigs taken twice, each time one that has been come to from the most others.
        vector<size_t> order, left = all;
        std::map<size_t, int> come_to;
        while (!left.empty()) {
            const auto most = std::ranges::max_element(left, {}, [&](size_t u) {
                const auto times = come_to.find(u);
                return times == come_to.end() ? 0 : times->second;
            });
            const size_t u = *most;
            left.erase(most);
            order.push_back(u);
            for (const size_t end : {2 * u, 2 * u + 1}) {
                for (const size_t w : at[end]) {
                    const size_t far = other[w];
                    if (far >= reached) {
                        continue;
                    }
                    const Join& join = joins[join_of[far / 2]];
                    ++come_to[(far % 2 == 0 ? join.a : join.b) / 2];
                }
            }
        }
        // Each way so far, by what it joins, with how many of its turns are not those of `goes_on`,
        // the way that it goes on from, and its last turn.
        struct Way {
            size_t from;
            int turn;
        };
        vector<Way> ways{{NOWHERE, 0}};
        std::map<vector<uint32_t>, pair<int, size_t>> now{{other, {0, 0}}};
        for (const size_t u : order) {
            const vector<size_t>&in = at[2 * u], &out = at[2 * u + 1];
            std::map<vector<uint32_t>, pair<int, size_t>> then;
            for (const auto& [to, known] : now) {
                for (int turn = 0; turn < 2; ++turn) {
                    vector<uint32_t> after = to;
                    if (!connect(after, in[0], out[turn]) || !connect(after, in[1], out[1 - turn])) {
                        continue;
                    }
                    int unlike = known.first;
                    for (int i = 0; i < 2; ++i) {
                        const size_t v = join_of[in[i] / 2], w = join_of[out[i ^ turn] / 2];
                        unlike += !goes_on.contains({std::min(v, w), std::max(v, w)});
                    }
                    const auto [place, fresh] = then.try_emplace(std::move(after), unlike, ways.size());
                    if (fresh) {
                        ways.push_back({known.second, turn});
                    } else if (unlike < place->second.first) {
                        place->second.first = unlike;
                        ways[place->second.second] = {known.second, turn};
                    }
                }
            }
            spent += 2.0 * (double)now.size() * (double)other.size();
            now = std::move(then);
            if (now.size() > most_ways) {
                shares.unknown = true;
                return shares;
            }
        }
        if (now.empty()) {
            wrong.insert(group);
            continue;
        }
        size_t way = std::ranges::min_element(now, {}, [](const auto& one) { return one.second; })->second.second;
        for (size_t k = order.size(); k-- > 0; way = ways[way].from) {
            for (int i = 0; i < 2; ++i) {
                const size_t v = at[2 * order[k]][i], w = at[2 * order[k] + 1][i ^ ways[way].turn];
                next[v] = w;
                next[w] = v;
            }
        }
    }
    if (!wrong.empty()) {
        shares.crossed.assign(ends, 0);
        for (size_t x = 0; x < ends; ++x) {
            shares.crossed[x] = part[x] == *wrong.begin();
        }
        return shares;
    }
    shares.of_unit.assign((size_t)problem.units, vector<int>(joins.size(), 0));
    for (size_t f = flanks; f < ends; ++f) {
        if ((f - flanks) % 4 >= 2) {
            continue;
        }
        vector<int>& uses = shares.of_unit[(f - flanks) / 4];
        for (size_t w = at[f][0]; w != NOWHERE; w = next[w ^ 1]) {
            ++uses[join_of[w / 2]];
            if (const size_t on = next[w ^ 1]; on != NOWHERE) {
                shares.goes_on.insert({std::min(join_of[w / 2], join_of[on / 2]),
                                       std::max(join_of[w / 2], join_of[on / 2])});
            }
        }
    }
    return shares;
}

optional<Matched> Search::without_circles(Matched matched) const {
    while (const optional<vector<char>> in = astray(matched)) {
        if (std::any_of(in->begin() + (long)flanks, in->end(), [](char c) { return c != 0; })) {
            return std::nullopt;
        }
        vector<char> on(flanks, 0);
        for (size_t j = 0; j < joins.size(); ++j) {
            if ((*in)[joins[j].a] && matched.uses[j] > 0) {
                on[joins[j].a] = on[joins[j].b] = 1;
                matched.cost -= matched.uses[j] * joins[j].cost;
                matched.uses[j] = 0;
            }
        }
        for (size_t u = 0; u < flanks / 2; ++u) {
            matched.cost += on[2 * u] || on[2 * u + 1] ? whole_cost(problem.left_out[u]) : 0;
        }
    }
    return matched;
}

void Search::add(Hunt& hunt, Part part) {
    optional<Matched> matched = match(part, hunt.limit);
    if (!matched || matched->cost > hunt.limit) {
        return;
    }
    bool is_pair = !astray(*matched);
    vector<char> crossed;
    if (is_pair) {
        Shares shares = share_out(*matched);
        is_pair = ways_known(shares);
        crossed = std::move(shares.crossed);
    }
    // What is not in this part may still be in the search as a whole, but for what a pair has to
    // take.
    optional<Matched> pair = is_pair ? matched : without_circles(*matched);
    if (pair && !is_pair && !ways_known(share_out(*pair))) {
        pair.reset();
    }
    for (size_t j = 0; pair && j < joins.size(); ++j) {
        if (pair->uses[j] < part.uses[j].least) {
            pair.reset();
        }
    }
    if (pair && !is_pair) {
        const vector<int> times = times_taken(*pair);
        for (size_t u = 0; pair && u < times.size(); ++u) {
            if (times[u] < part.unitigs[u].least) {
                pair.reset();
            }
        }
    }
    if (pair && pair->cost <= hunt.limit && (!hunt.best || pair->cost < hunt.best->cost)) {
        hunt.limit = pair->cost;
        hunt.best = std::move(pair);
    }
    const std::pair<int64_t, size_t> key(matched->cost, hunt.made++);
    Hunt::Open open{std::move(part), std::move(*matched), is_pair, std::move(crossed)};
    hunt.bytes += bytes_of(open);
    hunt.open.emplace(key, std::move(open));
}

void Search::split(Hunt& hunt, const Hunt::Open& from) {
    Part part = from.part;
    const Matched& matched = from.matched;
    const optional<vector<char>> stray = astray(matched);
    const vector<char> in = stray ? *stray : from.crossed;
    if (in.empty()) {
        return;
    }
    if (std::none_of(in.begin() + (long)flanks, in.end(), [](char c) { return c != 0; })) {
        Part without = part;
        for (size_t u = 0; u < flanks / 2; ++u) {
            without.unitigs[u].most = in[2 * u] ? (char)0 : without.unitigs[u].most;
        }
        add(hunt, std::move(without));
    }
    vector<size_t> ways;
    for (size_t j = 0; j < joins.size(); ++j) {
        // No step that leaves the part is taken. Where nothing is astray, one in it can be taken more.
        if ((stray ? in[joins[j].a] != in[joins[j].b] : in[joins[j].a] || in[joins[j].b])
            && part.uses[j].most > matched.uses[j]) {
            ways.push_back(j);
        }
    }
    std::ranges::stable_sort(ways, {}, [&](size_t j) { return matched.dearer[j]; });
    for (const size_t j : ways) {
        if (matched.dearer[j] > hunt.limit - matched.cost) {
            break;
        }
        Part by = part;
        by.uses[j].least = (char)(matched.uses[j] + 1);
        add(hunt, std::move(by));
        part.uses[j].most = (char)matched.uses[j];
    }
}

Search::Found Search::cheapest_in(Part part, int64_t limit, bool any, optional<Matched> best) {
    Hunt hunt;
    hunt.limit = best ? std::min(limit, best->cost) : limit;
    hunt.best = std::move(best);
    add(hunt, std::move(part));
    Found found;
    size_t turn = 0;
    while (true) {
        if (hunt.open.empty() || (hunt.best && hunt.open.begin()->first.first >= hunt.best->cost)) {
            found.proved = true;
            found.least = hunt.best ? hunt.best->cost : found.least;
            break;
        }
        if (spent > budget || hunt.bytes > MOST_OPEN || (any && hunt.best)) {
            found.least = hunt.open.begin()->first.first;
            break;
        }
        // Until there is a pair, go down from the last part made every other time.
        auto at = hunt.open.begin();
        if (!hunt.best && ++turn % 2 != 0) {
            at = std::ranges::max_element(hunt.open, {}, [](const auto& o) { return o.first.second; });
        }
        const Hunt::Open next = std::move(at->second);
        hunt.open.erase(at);
        hunt.bytes -= bytes_of(next);
        split(hunt, next);
    }
    found.pair = std::move(hunt.best);
    return found;
}

vector<int> Search::times_taken(const Matched& matched) const {
    vector<int> times(ends / 2, 0);
    for (size_t j = 0; j < joins.size(); ++j) {
        times[joins[j].a / 2] += matched.uses[j];
        times[joins[j].b / 2] += matched.uses[j];
    }
    times.resize(flanks / 2);
    for (int& count : times) {
        count /= 2;
    }
    return times;
}

PathPair Search::as_pair(const Matched& matched) {
    PathPair pair{.fits = vector<array<size_t, 2>>(2 * (size_t)problem.units)};
    pair.steps.assign(matched.uses.begin(), matched.uses.begin() + (long)problem.steps.size());
    for (size_t f = 0; f < problem.fits.size(); ++f) {
        if (matched.uses[problem.steps.size() + f] > 0) {
            pair.fits[problem.fits[f].strand][problem.fits[f].side] = f;
        }
    }
    if (problem.units > 1) {
        pair.of_unit = share_out(matched).of_unit;
        if (pair.of_unit.empty() && began_with && began_with->uses == matched.uses) {
            // There are too many ways to follow, but of what the search began with one is known.
            pair.of_unit = began_with->of_unit;
        }
        for (vector<int>& uses : pair.of_unit) {
            uses.resize(problem.steps.size());
        }
    }
    pair.cost = (double)matched.cost / PER_UNIT;
    return pair;
}

PathAnswer Search::any() {
    Found found = cheapest_in(whole(), std::numeric_limits<int64_t>::max(), true);
    PathAnswer answer;
    if (found.pair) {
        answer.best = as_pair(*found.pair);
    }
    answer.proved = found.proved;
    answer.matchings = matchings;
    answer.spent = spent;
    return answer;
}

bool Search::match_whole() {
    optional<Matched> relaxed = match(whole(), std::numeric_limits<int64_t>::max());
    if (relaxed) {
        root = relaxed->cost;
        root_dearer = std::move(relaxed->dearer);
    }
    return relaxed.has_value();
}

Matched Search::as_matched(const PathPair& pair) const {
    Matched matched{.uses = pair.steps, .cost = 0, .dearer = {}};
    matched.uses.resize(joins.size(), 0);
    for (const array<size_t, 2>& strand : pair.fits) {
        for (const size_t fit : strand) {
            ++matched.uses[problem.steps.size() + fit];
        }
    }
    for (size_t j = 0; j < joins.size(); ++j) {
        matched.cost += matched.uses[j] * joins[j].cost;
    }
    const vector<int> times = times_taken(matched);
    for (size_t u = 0; u < times.size(); ++u) {
        matched.cost += times[u] == 0 ? whole_cost(problem.left_out[u]) : 0;
    }
    return matched;
}

PathAnswer Search::cheaper_than(double below) {
    PathAnswer answer;
    answer.proved = true;
    if (match_whole()) {
        const Found found = cheapest_in(whole(), whole_cost(below) - 1);
        answer.proved = found.proved;
        if (found.pair) {
            answer.best = as_pair(*found.pair);
        }
    }
    answer.matchings = matchings;
    answer.spent = spent;
    return answer;
}

PathAnswer Search::run(double margin, const optional<PathPair>& start) {
    constexpr double none = std::numeric_limits<double>::infinity();
    constexpr int64_t any = std::numeric_limits<int64_t>::max();
    PathAnswer answer;
    answer.without.assign(joins.size(), none);
    answer.fewer.assign(flanks / 2, none);
    answer.more.assign(flanks / 2, none);
    answer.rejoined.resize(joins.size());
    answer.with_fewer.resize(flanks / 2);
    answer.with_more.resize(flanks / 2);
    if (!match_whole()) {
        answer.proved = answer.margins_proved = true;
        answer.matchings = matchings;
        answer.spent = spent;
        return answer;
    }
    optional<Matched> begin;
    if (start) {
        begin = as_matched(*start);
        began_with = Began{begin->uses, start->of_unit};
    }
    const Found found = cheapest_in(whole(), any, false, std::move(begin));
    answer.proved = found.proved;
    answer.margins_proved = found.proved;
    answer.least = found.pair || !found.proved ? (double)found.least / PER_UNIT : 0.0;
    if (!found.pair) {
        answer.matchings = matchings;
        answer.spent = spent;
        return answer;
    }
    answer.best = as_pair(*found.pair);
    goes_on = share_out(*found.pair).goes_on;
    const int64_t limit = found.pair->cost + whole_cost(margin);
    auto other_in = [&](Part part, double& dearer) {
        if (spent > budget) {
            // Then nothing is known of it, not even that it costs any more.
            answer.margins_proved = false;
            dearer = 0.0;
            return optional<Matched>();
        }
        Found other = cheapest_in(std::move(part), limit);
        answer.margins_proved = answer.margins_proved && other.proved;
        if (other.pair || !other.proved) {
            dearer = (double)std::max<int64_t>(0, other.least - found.pair->cost) / PER_UNIT;
        }
        return other.pair;
    };
    const vector<int> times = times_taken(*found.pair);
    Part same = whole();
    for (size_t u = 0; u < times.size(); ++u) {
        same.unitigs[u] = Range{(char)times[u], (char)times[u]};
    }
    for (size_t j = 0; j < joins.size(); ++j) {
        if (found.pair->uses[j] == 0) {
            continue;
        }
        const Range less{0, (char)(found.pair->uses[j] - 1)};
        Part part = whole();
        part.uses[j] = less;
        other_in(std::move(part), answer.without[j]);
        // Of these only the cheaper ones can be near enough.
        if (answer.without[j] < none) {
            part = same;
            part.uses[j] = less;
            double dearer = none;
            if (const optional<Matched> pair = other_in(std::move(part), dearer)) {
                answer.rejoined[j] = as_pair(*pair);
            }
        }
    }
    // The unitigs that a pair cheap enough could take more often.
    vector<char> near(ends, 0);
    for (size_t j = 0; j < joins.size(); ++j) {
        if (root_dearer[j] <= limit - root) {
            near[joins[j].a] = near[joins[j].b] = 1;
        }
    }
    for (size_t u = 0; u < times.size(); ++u) {
        if (times[u] > 0) {
            Part part = whole();
            part.unitigs[u].most = (char)(times[u] - 1);
            if (const optional<Matched> pair = other_in(std::move(part), answer.fewer[u])) {
                answer.with_fewer[u] = as_pair(*pair);
            }
        }
        if (times[u] < problem.most[u] && near[2 * u] && near[2 * u + 1]) {
            Part part = whole();
            part.unitigs[u].least = (char)(times[u] + 1);
            if (const optional<Matched> pair = other_in(std::move(part), answer.more[u])) {
                answer.with_more[u] = as_pair(*pair);
            }
        }
    }
    answer.matchings = matchings;
    answer.spent = spent;
    return answer;
}

} // namespace

namespace {

/// Units that can take unitigs in common, each to be searched with the others and nothing else.
struct Group {
    vector<size_t> units;
    /// The steps that a path of one of them can take, and their fits, as numbers in the whole problem.
    vector<size_t> steps, fits;
    /// The unitigs these come to.
    vector<size_t> unitigs;
};

/// Return the units in groups that share no unitig that a path can take from flank to flank. Those that
/// no path can take are in none.
vector<Group> groups_of(const PathProblem& problem) {
    const size_t oriented = 2 * problem.left_out.size();
    const auto units = (size_t)problem.units;
    vector<vector<size_t>> on(oriented);
    for (const PathProblem::Step& step : problem.steps) {
        on[step.from].push_back(step.to);
        on[step.to ^ 1].push_back(step.from ^ 1);
    }
    // Where paths can get to from a side's flanks. Back from after the unit is the same, turned round.
    auto reach = [&](size_t unit, int side) {
        vector<char> reached(oriented, 0);
        vector<size_t> stack;
        auto come_to = [&](size_t x) {
            if (!reached[x]) {
                reached[x] = 1;
                stack.push_back(x);
            }
        };
        for (const PathProblem::Fit& fit : problem.fits) {
            if ((size_t)fit.strand / 2 == unit && fit.side == side) {
                come_to(side == 0 ? fit.unitig : fit.unitig ^ 1);
            }
        }
        while (!stack.empty()) {
            const size_t x = stack.back();
            stack.pop_back();
            for (const size_t y : on[x]) {
                come_to(y);
            }
        }
        return reached;
    };
    vector<vector<char>> way(units);
    vector<size_t> group(units);
    std::iota(group.begin(), group.end(), 0);
    vector<size_t> first(problem.left_out.size(), NOWHERE);
    for (size_t unit = 0; unit < units; ++unit) {
        way[unit] = reach(unit, 0);
        const vector<char> back = reach(unit, 1);
        for (size_t x = 0; x < oriented; ++x) {
            way[unit][x] = way[unit][x] && back[x ^ 1];
        }
        for (size_t u = 0; u < first.size(); ++u) {
            if (!way[unit][2 * u] && !way[unit][2 * u + 1]) {
                continue;
            }
            if (first[u] == NOWHERE) {
                first[u] = unit;
            } else {
                const size_t from = group[unit], to = group[first[u]];
                std::ranges::replace(group, from, to);
            }
        }
    }
    vector<Group> groups;
    for (size_t g = 0; g < units; ++g) {
        Group one;
        for (size_t unit = 0; unit < units; ++unit) {
            if (group[unit] == g) {
                one.units.push_back(unit);
            }
        }
        if (one.units.empty()) {
            continue;
        }
        auto any = [&](auto&& takes) { return std::ranges::any_of(one.units, takes); };
        for (size_t s = 0; s < problem.steps.size(); ++s) {
            const auto& [from, to, cost] = problem.steps[s];
            if (any([&](size_t k) {
                    return (way[k][from] && way[k][to]) || (way[k][to ^ 1] && way[k][from ^ 1]);
                })) {
                one.steps.push_back(s);
            }
        }
        for (size_t f = 0; f < problem.fits.size(); ++f) {
            const PathProblem::Fit& fit = problem.fits[f];
            if (group[(size_t)fit.strand / 2] == g && way[(size_t)fit.strand / 2][fit.unitig]) {
                one.fits.push_back(f);
            }
        }
        for (size_t u = 0; u < first.size(); ++u) {
            if (first[u] != NOWHERE && group[first[u]] == g) {
                one.unitigs.push_back(u);
            }
        }
        groups.push_back(std::move(one));
    }
    return groups;
}

/// Return what is to be searched for a group alone.
PathProblem part_for(const PathProblem& problem, const Group& group) {
    PathProblem part;
    part.units = (int)group.units.size();
    vector<size_t> place(problem.left_out.size(), NOWHERE);
    for (const size_t u : group.unitigs) {
        place[u] = part.left_out.size();
        part.left_out.push_back(problem.left_out[u]);
        part.most.push_back(problem.most[u]);
    }
    auto oriented = [&](size_t x) { return 2 * place[x / 2] + x % 2; };
    for (const size_t s : group.steps) {
        const auto& [from, to, cost] = problem.steps[s];
        part.steps.push_back({oriented(from), oriented(to), cost});
    }
    for (const size_t f : group.fits) {
        PathProblem::Fit fit = problem.fits[f];
        const auto unit = std::ranges::find(group.units, (size_t)fit.strand / 2) - group.units.begin();
        fit.strand = 2 * (int)unit + fit.strand % 2;
        fit.unitig = oriented(fit.unitig);
        part.fits.push_back(fit);
    }
    return part;
}

/// Put a group's paths in place of those that `all` has of its units, and return the result.
PathPair with_group(PathPair all, const PathProblem& problem, const Group& group, const PathPair& own) {
    for (size_t i = 0; i < group.steps.size(); ++i) {
        all.steps[group.steps[i]] = own.steps[i];
    }
    for (size_t k = 0; k < group.units.size(); ++k) {
        for (size_t strand = 0; strand < 2; ++strand) {
            for (size_t side = 0; side < 2; ++side) {
                all.fits[2 * group.units[k] + strand][side] = group.fits[own.fits[2 * k + strand][side]];
            }
        }
        for (size_t i = 0; problem.units > 1 && i < group.steps.size(); ++i) {
            all.of_unit[group.units[k]][group.steps[i]]
                = group.units.size() == 1 ? own.steps[i] : own.of_unit.at(k)[i];
        }
    }
    return all;
}

/// Paths for several units to begin the search with: each unit's cheapest by itself, and then, as long
/// as that makes all of them together cheaper, each unit's cheapest again with the others' as they are.
/// There are none where the units take too much of what others need. What it uses is added to `answer`.
optional<PathPair> one_by_one(const PathProblem& problem, double budget, PathAnswer& answer) {
    const auto units = (size_t)problem.units;
    double used = 0.0;
    vector<optional<PathPair>> own(units);
    vector<vector<int>> times(units, vector<int>(problem.left_out.size(), 0));
    // Look for a unit's paths beside those of the others, and return whether there are cheaper ones.
    auto change = [&](size_t unit, bool first) {
        PathProblem one{.left_out = problem.left_out, .most = problem.most, .steps = problem.steps};
        vector<size_t> fit_of;
        for (size_t f = 0; f < problem.fits.size(); ++f) {
            PathProblem::Fit fit = problem.fits[f];
            if ((size_t)fit.strand / 2 == unit) {
                fit.strand %= 2;
                one.fits.push_back(fit);
                fit_of.push_back(f);
            }
        }
        for (size_t u = 0; u < one.most.size(); ++u) {
            for (size_t other = 0; other < units; ++other) {
                if (other != unit && times[other][u] > 0) {
                    one.most[u] -= times[other][u];
                    one.left_out[u] = 0.0;
                }
            }
            // At first it is not known what the units after it are to take.
            one.left_out[u] = first ? 0.0 : one.left_out[u];
        }
        const Group group = groups_of(one).front();
        const PathProblem part = part_for(one, group);
        double now = std::numeric_limits<double>::max() / 4;
        if (!first) {
            now = 0.0;
            for (size_t s = 0; s < one.steps.size(); ++s) {
                now += own[unit]->steps[s] * one.steps[s].cost;
            }
            for (const array<size_t, 2>& strand : own[unit]->fits) {
                now += problem.fits[strand[0]].cost + problem.fits[strand[1]].cost;
            }
            for (const size_t u : group.unitigs) {
                now += times[unit][u] == 0 ? one.left_out[u] : 0.0;
            }
        }
        Search search(part, (budget - used) / (double)(units + 1));
        const PathAnswer found = first ? search.cheaper_than(1e9) : search.cheaper_than(now - 1e-3);
        used += found.spent;
        answer.spent += found.spent;
        answer.matchings += found.matchings;
        if (!found.best) {
            return false;
        }
        PathPair paths{.steps = vector<int>(problem.steps.size(), 0), .fits = vector<array<size_t, 2>>(2)};
        paths = with_group(std::move(paths), one, group, *found.best);
        std::ranges::fill(times[unit], 0);
        for (array<size_t, 2>& strand : paths.fits) {
            for (size_t& fit : strand) {
                fit = fit_of[fit];
            }
            ++times[unit][problem.fits[strand[0]].unitig / 2];
            ++times[unit][problem.fits[strand[1]].unitig / 2];
        }
        for (size_t s = 0; s < paths.steps.size(); ++s) {
            times[unit][problem.steps[s].from / 2] += paths.steps[s];
            times[unit][problem.steps[s].to / 2] += paths.steps[s];
        }
        // Each time that a path passes a unitig it takes both of its ends.
        for (int& count : times[unit]) {
            count /= 2;
        }
        own[unit] = std::move(paths);
        return true;
    };
    for (size_t unit = 0; unit < units; ++unit) {
        if (!change(unit, true)) {
            return std::nullopt;
        }
    }
    for (size_t unit = 0, same = 0; same < units && used < budget; unit = (unit + 1) % units) {
        same = change(unit, false) ? 0 : same + 1;
    }
    PathPair all{.steps = vector<int>(problem.steps.size(), 0)};
    for (const optional<PathPair>& paths : own) {
        for (size_t s = 0; s < all.steps.size(); ++s) {
            all.steps[s] += paths->steps[s];
        }
        all.fits.insert(all.fits.end(), paths->fits.begin(), paths->fits.end());
        all.of_unit.push_back(paths->steps);
    }
    return all;
}

} // namespace

PathAnswer any_paths(const PathProblem& problem, double budget) {
    PathAnswer answer;
    answer.proved = true;
    for (const Group& group : groups_of(problem)) {
        const PathProblem part = part_for(problem, group);
        const PathAnswer own = Search(part, budget - answer.spent).any();
        answer.spent += own.spent;
        answer.matchings += own.matchings;
        if (!own.best) {
            answer.proved = own.proved;
            answer.pathless = group.units;
            return answer;
        }
    }
    return answer;
}

PathAnswer cheapest_paths(const PathProblem& problem, double margin, double budget, size_t most_ways) {
    constexpr double none = std::numeric_limits<double>::infinity();
    const size_t steps = problem.steps.size();
    PathAnswer answer;
    answer.proved = answer.margins_proved = true;
    answer.without.assign(steps + problem.fits.size(), none);
    answer.fewer.assign(problem.left_out.size(), none);
    answer.more = answer.fewer;
    answer.rejoined.resize(answer.without.size());
    answer.with_fewer.resize(answer.fewer.size());
    answer.with_more.resize(answer.more.size());
    vector<Group> groups = groups_of(problem);
    // Those with the least to search come first, as what they leave of the budget is for the others.
    std::ranges::stable_sort(groups, {}, [](const Group& one) { return one.units.size() * one.steps.size(); });
    vector<PathAnswer> parts;
    bool has_paths = true;
    for (const Group& group : groups) {
        // The search of a part keeps to the problem that it is given.
        const PathProblem part = part_for(problem, group);
        // What a group leaves of its share is for those after it.
        const double share = (budget - answer.spent) / (double)(groups.size() - parts.size());
        const double before = answer.spent;
        optional<PathPair> start;
        if (part.units > 1) {
            start = one_by_one(part, share / 4.0, answer);
        }
        parts.push_back(Search(part, share - (answer.spent - before), most_ways).run(margin, start));
        const PathAnswer& own = parts.back();
        answer.spent += own.spent;
        answer.matchings += own.matchings;
        answer.groups.push_back(part.units);
        answer.margins_proved = answer.margins_proved && own.margins_proved;
        answer.least += own.least;
        has_paths = has_paths && own.best;
        if (!own.best) {
            // One that has none for certain says so of all, and one that does not is as good as none.
            answer.pathless.insert(answer.pathless.end(), group.units.begin(), group.units.end());
        }
        if (!own.best && own.proved) {
            answer.pathless = group.units;
            // Then there are none for all of them, whatever the others have.
            answer.proved = answer.margins_proved = true;
            answer.least = 0.0;
            return answer;
        }
        answer.proved = answer.proved && own.proved;
    }
    vector<char> in_one(problem.left_out.size(), 0);
    for (const Group& group : groups) {
        for (const size_t u : group.unitigs) {
            in_one[u] = 1;
        }
    }
    double left = 0.0;
    for (size_t u = 0; u < in_one.size(); ++u) {
        left += in_one[u] ? 0.0 : problem.left_out[u];
    }
    answer.least += left;
    if (!has_paths) {
        return answer;
    }
    PathPair best{.steps = vector<int>(steps, 0),
                  .fits = vector<array<size_t, 2>>(2 * (size_t)problem.units),
                  .of_unit = vector<vector<int>>(problem.units > 1 ? (size_t)problem.units : 0,
                                                 vector<int>(steps, 0)),
                  .cost = left};
    for (size_t g = 0; g < groups.size(); ++g) {
        best = with_group(std::move(best), problem, groups[g], *parts[g].best);
        best.cost += parts[g].best->cost;
    }
    for (size_t g = 0; g < groups.size(); ++g) {
        const Group& group = groups[g];
        PathAnswer& own = parts[g];
        auto whole = [&](const optional<PathPair>& pair) -> optional<PathPair> {
            if (!pair) {
                return std::nullopt;
            }
            PathPair all = with_group(best, problem, group, *pair);
            all.cost = best.cost - own.best->cost + pair->cost;
            return all;
        };
        for (size_t i = 0; i < own.without.size(); ++i) {
            const size_t at = i < group.steps.size() ? group.steps[i] : steps + group.fits[i - group.steps.size()];
            answer.without[at] = own.without[i];
            answer.rejoined[at] = whole(own.rejoined[i]);
        }
        for (size_t i = 0; i < group.unitigs.size(); ++i) {
            const size_t u = group.unitigs[i];
            answer.fewer[u] = own.fewer[i];
            answer.more[u] = own.more[i];
            answer.with_fewer[u] = whole(own.with_fewer[i]);
            answer.with_more[u] = whole(own.with_more[i]);
        }
    }
    answer.best = std::move(best);
    return answer;
}

bool may_have_paths(const PathProblem& problem) {
    Search search(problem, 0.0);
    return search.match(search.whole(), std::numeric_limits<int64_t>::max()).has_value();
}

} // namespace multipass
} // namespace vg

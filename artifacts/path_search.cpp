#include "path_search.hpp"
#include "perfect_matching.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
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

/// The work of `cheapest_paths`.
class Search {
public:
    Search(const PathProblem& problem, double budget);

    PathAnswer run(double margin);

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
        };
        /// The parts by the least that a pair in them costs, and then in order.
        std::map<pair<int64_t, size_t>, Open> open;
        size_t made = 0;
        /// The cheapest pair so far.
        optional<Matched> best;
        /// What a pair can cost at most to be of use.
        int64_t limit = std::numeric_limits<int64_t>::max();
    };

    struct Found {
        optional<Matched> pair;
        int64_t least = std::numeric_limits<int64_t>::max();
        bool proved = false;
    };

    static int64_t whole_cost(double cost) { return std::llround(cost * PER_UNIT); }

    /// Return the cheapest pair in the part, among those that cost `limit` or less.
    Found cheapest_in(Part part, int64_t limit);

    /// Return the ends and flanks that a matching takes and that are not on two paths, one part of
    /// it, or nothing where it is two paths. They are marked by 1.
    optional<vector<char>> astray(const Matched& matched) const;

    /// Add a part to the search, unless nothing in it can be cheap enough.
    void add(Hunt& hunt, Part part);

    /// Add what there is in `from`, whose matching is not two paths, in smaller parts.
    void split(Hunt& hunt, const Hunt::Open& from);

    /// Return a matching without its circles, where that leaves two paths.
    optional<Matched> without_circles(Matched matched) const;

    PathPair as_pair(const Matched& matched) const;

    /// Return how often a matching takes each unitig.
    vector<int> times_taken(const Matched& matched) const;

    const PathProblem& problem;
    const double budget;
    double spent = 0.0;
    size_t matchings = 0;
    vector<Join> joins;
    size_t flanks;
    /// What the whole's matching says of each step and fit.
    int64_t root = 0;
    vector<int64_t> root_dearer;
};

Search::Search(const PathProblem& p, double b)
    : problem(p), budget(b), flanks(2 * p.left_out.size()) {
    for (const PathProblem::Step& step : problem.steps) {
        joins.push_back({step.from ^ 1, step.to, whole_cost(step.cost) + STEP});
    }
    for (const PathProblem::Fit& fit : problem.fits) {
        joins.push_back({flanks + 2 * fit.side + fit.strand,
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
    vector<int> used(flanks + 4, 0);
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
    vector<char> met(flanks + 4, 0);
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
    vector<size_t> first(flanks + 4, NOWHERE);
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
        const array<size_t, 2> ends{2 * u, 2 * u + 1};
        const int64_t cost = whole_cost(problem.left_out[u]);
        const int least = part.unitigs[u].least;
        if (!met[ends[0]] && !met[ends[1]] && used[ends[0]] == used[ends[1]]) {
            if (used[ends[0]] < least) {
                return std::nullopt;
            }
            fixed += used[ends[0]] == 0 ? cost : 0;
            continue;
        }
        open_end(ends[0]);
        open_end(ends[1]);
        for (int place = std::max({used[ends[0]], used[ends[1]], least}); place < places(ends[0]); ++place) {
            add_edge(node(ends[0], place), node(ends[1], place), place == 0 ? cost : 0, NOWHERE);
        }
    }
    for (size_t f = flanks; f < flanks + 4; ++f) {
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

optional<vector<char>> Search::astray(const Matched& matched) const {
    // The parts of the matching, joined through unitigs and joins.
    vector<size_t> group(flanks + 4);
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
    vector<char> taken(flanks + 4, 0);
    for (size_t j = 0; j < joins.size(); ++j) {
        if (matched.uses[j] > 0) {
            group[find(joins[j].a)] = find(joins[j].b);
            taken[joins[j].a] = taken[joins[j].b] = 1;
        }
    }
    vector<int> before(flanks + 4, 0), after(flanks + 4, 0);
    for (size_t strand = 0; strand < 2; ++strand) {
        ++before[find(flanks + strand)];
        ++after[find(flanks + 2 + strand)];
    }
    // Of more than one, that which can be left by the fewest joins.
    std::map<size_t, size_t> ways;
    for (size_t x = 0; x < flanks + 4; ++x) {
        if (taken[x] && (before[find(x)] != after[find(x)] || before[find(x)] == 0)) {
            ways[find(x)] = 0;
        }
    }
    if (ways.empty()) {
        return std::nullopt;
    }
    for (const Join& join : joins) {
        const size_t a = find(join.a), b = find(join.b);
        if (a != b) {
            for (const size_t x : {a, b}) {
                if (const auto at = ways.find(x); at != ways.end()) {
                    ++at->second;
                }
            }
        }
    }
    const size_t least = std::ranges::min_element(ways, {}, [](const auto& w) { return w.second; })->first;
    vector<char> in(flanks + 4, 0);
    for (size_t x = 0; x < flanks + 4; ++x) {
        in[x] = find(x) == least;
    }
    return in;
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
    const bool is_pair = !astray(*matched);
    // What is not in this part may still be in the search as a whole, but for what a pair has to
    // take.
    optional<Matched> pair = is_pair ? matched : without_circles(*matched);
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
    hunt.open.emplace(key, Hunt::Open{std::move(part), std::move(*matched), is_pair});
}

void Search::split(Hunt& hunt, const Hunt::Open& from) {
    Part part = from.part;
    const Matched& matched = from.matched;
    const vector<char> in = *astray(matched);
    if (std::none_of(in.begin() + (long)flanks, in.end(), [](char c) { return c != 0; })) {
        Part without = part;
        for (size_t u = 0; u < flanks / 2; ++u) {
            without.unitigs[u].most = in[2 * u] ? (char)0 : without.unitigs[u].most;
        }
        add(hunt, std::move(without));
    }
    vector<size_t> ways;
    for (size_t j = 0; j < joins.size(); ++j) {
        if (in[joins[j].a] != in[joins[j].b] && part.uses[j].most > 0) {
            ways.push_back(j);
        }
    }
    std::ranges::stable_sort(ways, {}, [&](size_t j) { return matched.dearer[j]; });
    for (const size_t j : ways) {
        if (matched.dearer[j] > hunt.limit - matched.cost) {
            break;
        }
        Part by = part;
        by.uses[j].least = 1;
        add(hunt, std::move(by));
        part.uses[j].most = 0;
    }
}

Search::Found Search::cheapest_in(Part part, int64_t limit) {
    Hunt hunt;
    hunt.limit = limit;
    add(hunt, std::move(part));
    Found found;
    size_t turn = 0;
    while (true) {
        if (hunt.open.empty() || (hunt.best && hunt.open.begin()->first.first >= hunt.best->cost)) {
            found.proved = true;
            found.least = hunt.best ? hunt.best->cost : found.least;
            break;
        }
        if (spent > budget) {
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
        split(hunt, next);
    }
    found.pair = std::move(hunt.best);
    return found;
}

vector<int> Search::times_taken(const Matched& matched) const {
    vector<int> ends(flanks / 2 + 2, 0);
    for (size_t j = 0; j < joins.size(); ++j) {
        ends[joins[j].a / 2] += matched.uses[j];
        ends[joins[j].b / 2] += matched.uses[j];
    }
    ends.resize(flanks / 2);
    for (int& count : ends) {
        count /= 2;
    }
    return ends;
}

PathPair Search::as_pair(const Matched& matched) const {
    PathPair pair;
    pair.steps.assign(matched.uses.begin(), matched.uses.begin() + (long)problem.steps.size());
    for (size_t f = 0; f < problem.fits.size(); ++f) {
        if (matched.uses[problem.steps.size() + f] > 0) {
            pair.fits[problem.fits[f].strand][problem.fits[f].side] = f;
        }
    }
    pair.cost = (double)matched.cost / PER_UNIT;
    return pair;
}

PathAnswer Search::run(double margin) {
    constexpr double none = std::numeric_limits<double>::infinity();
    constexpr int64_t any = std::numeric_limits<int64_t>::max();
    PathAnswer answer;
    answer.without.assign(joins.size(), none);
    answer.fewer.assign(flanks / 2, none);
    answer.more.assign(flanks / 2, none);
    answer.rejoined.resize(joins.size());
    const optional<Matched> relaxed = match(whole(), any);
    if (!relaxed) {
        answer.proved = answer.margins_proved = true;
        answer.matchings = matchings;
        return answer;
    }
    root = relaxed->cost;
    root_dearer = relaxed->dearer;
    const Found found = cheapest_in(whole(), any);
    answer.proved = found.proved;
    answer.margins_proved = found.proved;
    answer.least = found.pair || !found.proved ? (double)found.least / PER_UNIT : 0.0;
    if (!found.pair) {
        answer.matchings = matchings;
        return answer;
    }
    answer.best = as_pair(*found.pair);
    const int64_t limit = found.pair->cost + whole_cost(margin);
    auto other_in = [&](Part part, double& dearer) {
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
    vector<char> near(flanks + 4, 0);
    for (size_t j = 0; j < joins.size(); ++j) {
        if (root_dearer[j] <= limit - root) {
            near[joins[j].a] = near[joins[j].b] = 1;
        }
    }
    for (size_t u = 0; u < times.size(); ++u) {
        if (times[u] > 0) {
            Part part = whole();
            part.unitigs[u].most = (char)(times[u] - 1);
            other_in(std::move(part), answer.fewer[u]);
        }
        if (times[u] < problem.most[u] && near[2 * u] && near[2 * u + 1]) {
            Part part = whole();
            part.unitigs[u].least = (char)(times[u] + 1);
            other_in(std::move(part), answer.more[u]);
        }
    }
    answer.matchings = matchings;
    return answer;
}

} // namespace

PathAnswer cheapest_paths(const PathProblem& problem, double margin, double budget) {
    return Search(problem, budget).run(margin);
}

bool may_have_paths(const PathProblem& problem) {
    Search search(problem, 0.0);
    return search.match(search.whole(), std::numeric_limits<int64_t>::max()).has_value();
}

} // namespace multipass
} // namespace vg

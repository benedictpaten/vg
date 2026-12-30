/// \file
/// Unit tests for the cheapest perfect matching and the search for the cheapest two paths, against
/// listing all there are in small random graphs.

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <vector>

#include "../../src/unittest/catch.hpp"
#include "../path_search.hpp"
#include "../perfect_matching.hpp"

namespace vg::unittest {

using namespace std;
using namespace vg::multipass;

TEST_CASE("The cheapest perfect matching is the cheapest of all", "[path_search][perfect_matching]") {
    std::minstd_rand random(5);
    size_t wrong = 0, none = 0;
    for (int round = 0; round < 5'000; ++round) {
        const size_t nodes = 2 * (1 + random() % 5);
        const size_t dense = 100 + random() % 500, dearest = 1 + random() % 12;
        vector<MatchingEdge> edges;
        for (size_t a = 0; a < nodes; ++a) {
            for (size_t b = a + 1; b < nodes; ++b) {
                while (random() % 1000 < dense) {
                    edges.push_back({a, b, (int64_t)(random() % dearest)});
                }
            }
        }
        // The cheapest matching of each set of nodes.
        constexpr int64_t never = numeric_limits<int64_t>::max() / 4;
        vector<int64_t> cheapest((size_t)1 << nodes, never);
        cheapest[0] = 0;
        for (size_t some = 1; some < cheapest.size(); ++some) {
            for (const MatchingEdge& edge : edges) {
                const size_t two = (size_t)1 << edge.a | (size_t)1 << edge.b;
                if ((some & two) == two) {
                    cheapest[some] = std::min(cheapest[some], cheapest[some ^ two] + edge.cost);
                }
            }
        }
        const optional<PerfectMatching> found = cheapest_perfect_matching(nodes, edges);
        if (!found) {
            ++none;
            wrong += cheapest.back() < never;
            continue;
        }
        wrong += found->cost != cheapest.back();
        int64_t cost = 0;
        for (size_t v = 0; v < nodes; ++v) {
            const MatchingEdge& edge = edges[found->edge_of[v]];
            wrong += (edge.a != v && edge.b != v) || found->edge_of[edge.a] != found->edge_of[edge.b];
            cost += edge.a == v ? edge.cost : 0;
        }
        wrong += cost != found->cost;
        for (size_t k = 0; k < edges.size(); ++k) {
            const size_t rest = (cheapest.size() - 1) ^ (size_t)1 << edges[k].a ^ (size_t)1 << edges[k].b;
            wrong += found->dearer[k] < 0 || found->cost + found->dearer[k] > cheapest[rest] + edges[k].cost;
        }
    }
    REQUIRE(wrong == 0);
    REQUIRE((none > 100 && none < 4'900));
}

namespace {

/// Return what each pair of paths of every unit takes, as how often they take each step and then each
/// fit, and what it costs.
map<vector<int>, double> every_pair(const PathProblem& problem) {
    map<vector<int>, double> pairs;
    set<vector<int>> seen;
    vector<int> used(problem.left_out.size(), 0), taken(problem.steps.size() + problem.fits.size(), 0);
    auto finish = [&]() {
        double cost = 0.0;
        for (size_t s = 0; s < problem.steps.size(); ++s) {
            cost += taken[s] * problem.steps[s].cost;
        }
        for (size_t f = 0; f < problem.fits.size(); ++f) {
            cost += taken[problem.steps.size() + f] * problem.fits[f].cost;
        }
        for (size_t u = 0; u < used.size(); ++u) {
            cost += used[u] == 0 ? problem.left_out[u] : 0.0;
        }
        pairs[taken] = cost;
    };
    function<void(int, size_t, int)> go_on;
    auto take = [&](size_t what, size_t to, const function<void()>& next) {
        if (used[to / 2] < problem.most[to / 2]) {
            ++used[to / 2];
            ++taken[what];
            next();
            --used[to / 2];
            --taken[what];
        }
    };
    auto start = [&](int strand, int stopped) {
        if (strand == 2 * problem.units) {
            finish();
            return;
        }
        for (size_t f = 0; f < problem.fits.size(); ++f) {
            const PathProblem::Fit& fit = problem.fits[f];
            if (fit.strand == strand && fit.side == 0) {
                take(problem.steps.size() + f, fit.unitig, [&]() { go_on(strand, fit.unitig, stopped); });
            }
        }
    };
    // `stopped` is the strands whose flanks after the unit are stopped at already, as bits.
    go_on = [&](int strand, size_t at, int stopped) {
        vector<int> here = taken;
        here.insert(here.end(), {strand, (int)at, stopped});
        if (!seen.insert(here).second) {
            return;
        }
        for (size_t f = 0; f < problem.fits.size(); ++f) {
            const PathProblem::Fit& fit = problem.fits[f];
            if (fit.side == 1 && fit.unitig == at && fit.strand / 2 == strand / 2 && (stopped >> fit.strand & 1) == 0) {
                ++taken[problem.steps.size() + f];
                start(strand + 1, stopped | 1 << fit.strand);
                --taken[problem.steps.size() + f];
            }
        }
        for (size_t s = 0; s < problem.steps.size(); ++s) {
            const PathProblem::Step& step = problem.steps[s];
            if (step.from == at) {
                take(s, step.to, [&]() { go_on(strand, step.to, stopped); });
            }
            if ((step.to ^ 1) == at && step.from != at) {
                take(s, step.from ^ 1, [&]() { go_on(strand, step.from ^ 1, stopped); });
            }
        }
    };
    start(0, 0);
    return pairs;
}

/// Return whether each unit's share of `pair` can be two paths between the unit's own flanks and all
/// the shares are the pair: each unitig's two ends are taken as often as each other by each, and what
/// is taken is one with a flank.
bool shared_out(const PathProblem& problem, const PathPair& pair) {
    vector<int> all(problem.steps.size(), 0);
    if (pair.of_unit.size() != (size_t)problem.units) {
        return false;
    }
    for (int unit = 0; unit < problem.units; ++unit) {
        PathProblem own{.left_out = vector<double>(problem.left_out.size(), 0.0),
                        .most = vector<int>(problem.left_out.size(), 0)};
        const vector<int>& uses = pair.of_unit[unit];
        vector<int> taken;
        for (size_t s = 0; s < uses.size(); ++s) {
            all[s] += uses[s];
            if (uses[s] > 0) {
                own.steps.push_back(problem.steps[s]);
                taken.push_back(uses[s]);
                own.most[problem.steps[s].from / 2] = own.most[problem.steps[s].to / 2] = MOST_USES;
            }
        }
        for (int strand = 2 * unit; strand < 2 * unit + 2; ++strand) {
            for (const size_t f : pair.fits[strand]) {
                const PathProblem::Fit& fit = problem.fits[f];
                own.fits.push_back({fit.strand % 2, fit.side, fit.unitig, 0.0});
                taken.push_back(1);
                own.most[fit.unitig / 2] = MOST_USES;
            }
        }
        if (!every_pair(own).contains(taken)) {
            return false;
        }
    }
    return all == pair.steps;
}

}

TEST_CASE("The cheapest two paths of each unit are the cheapest of all, and the margins what the others cost more",
          "[path_search]") {
    const int units = GENERATE(1, 2, 3);
    std::minstd_rand random(11);
    constexpr double margin = 3.5, near = 1e-4;
    size_t wrong = 0, none = 0, stopped = 0, close = 0, rejoins = 0, not_shared = 0, apart = 0, begun = 0;
    for (int round = 0; round < (units == 1 ? 3'000 : units == 2 ? 4'000 : 15'000); ++round) {
        PathProblem problem{.units = units};
        const size_t unitigs = (size_t)units + random() % (units == 1 ? 4 : 3);
        for (size_t u = 0; u < unitigs; ++u) {
            problem.left_out.push_back((double)(random() % 12));
            problem.most.push_back(random() % 8 != 0 ? MOST_USES : 1);
        }
        for (size_t s = random() % ((units == 1 ? 3 : 8 - units) * unitigs + 1); s > 0; --s) {
            problem.steps.push_back({random() % (2 * unitigs), random() % (2 * unitigs), (double)(random() % 9)});
        }
        for (int f = 0; f < 4 * units; ++f) {
            for (size_t some = 1 + random() % 2; some > 0; --some) {
                problem.fits.push_back({f / 2, f % 2, random() % (2 * unitigs), (double)(random() % 9)});
            }
        }
        const map<vector<int>, double> pairs = every_pair(problem);
        double least = numeric_limits<double>::infinity();
        for (const auto& [taken, cost] : pairs) {
            least = std::min(least, cost);
        }
        auto taken_by = [&](const PathPair& pair) {
            vector<int> taken = pair.steps;
            taken.resize(taken.size() + problem.fits.size());
            for (const auto& strand : pair.fits) {
                for (const size_t fit : strand) {
                    taken[problem.steps.size() + fit] = 1;
                }
            }
            return taken;
        };
        // With little to go on it says so, and what it says is so.
        for (const double budget : {0.0, 1e3, 1e18}) {
            const PathAnswer answer = cheapest_paths(problem, margin, budget);
            not_shared += answer.best && units > 1 && !shared_out(problem, *answer.best);
            stopped += !answer.proved;
            wrong += answer.least > least + near || (budget > 1e6 && !(answer.proved && answer.margins_proved));
            if (answer.best) {
                const auto found = pairs.find(taken_by(*answer.best));
                wrong += found == pairs.end() || std::abs(found->second - answer.best->cost) > near;
                wrong += answer.proved && answer.best->cost > least + near;
            } else {
                wrong += answer.proved && !pairs.empty();
            }
        }
        if (units > 1) {
            // Where no matching of several units can be shared out, there is what the search began with.
            const PathAnswer unshared = cheapest_paths(problem, margin, 1e18, 0);
            wrong += unshared.proved && unshared.best && unshared.best->cost > least + near;
            if (unshared.best) {
                not_shared += !shared_out(problem, *unshared.best);
                wrong += !pairs.contains(taken_by(*unshared.best));
                begun += !unshared.proved;
            } else {
                wrong += unshared.proved && !pairs.empty();
            }
        }
        const PathAnswer any = any_paths(problem, 1e18);
        wrong += !any.proved;
        wrong += any.pathless.empty() == pairs.empty();
        const PathAnswer answer = cheapest_paths(problem, margin, 1e18);
        wrong += answer.pathless.empty() != answer.best.has_value();
        if (!answer.best) {
            ++none;
            continue;
        }
        // Every unit is in one group, and those of several share no unitig.
        wrong += std::accumulate(answer.groups.begin(), answer.groups.end(), 0) != units || answer.spent <= 0.0;
        apart += answer.groups.size() > 1;
        const vector<int> best = taken_by(*answer.best);
        constexpr double never = numeric_limits<double>::infinity();
        auto times_of = [&](const vector<int>& taken) {
            vector<int> ends(unitigs, 0);
            for (size_t s = 0; s < problem.steps.size(); ++s) {
                ends[problem.steps[s].from / 2] += taken[s];
                ends[problem.steps[s].to / 2] += taken[s];
            }
            for (size_t f = 0; f < problem.fits.size(); ++f) {
                ends[problem.fits[f].unitig / 2] += taken[problem.steps.size() + f];
            }
            for (int& count : ends) {
                count /= 2;
            }
            return ends;
        };
        const vector<int> times = times_of(best);
        vector<double> without(best.size(), never), rejoined = without, fewer(unitigs, never), more = fewer;
        for (const auto& [taken, cost] : pairs) {
            if (cost > least + margin) {
                continue;
            }
            const vector<int> its_times = times_of(taken);
            for (size_t j = 0; j < best.size(); ++j) {
                if (taken[j] < best[j]) {
                    without[j] = std::min(without[j], cost - least);
                    if (its_times == times) {
                        rejoined[j] = std::min(rejoined[j], cost - least);
                    }
                }
            }
            for (size_t u = 0; u < unitigs; ++u) {
                double& dearer = its_times[u] < times[u] ? fewer[u] : more[u];
                if (its_times[u] != times[u]) {
                    dearer = std::min(dearer, cost - least);
                }
            }
        }
        auto same = [&](double a, double b) { return a == b || std::abs(a - b) < near; };
        wrong += !std::ranges::equal(answer.without, without, same)
                 || !std::ranges::equal(answer.fewer, fewer, same) || !std::ranges::equal(answer.more, more, same);
        for (size_t j = 0; j < best.size(); ++j) {
            const optional<PathPair>& other = answer.rejoined[j];
            wrong += !same(other ? other->cost - least : never, rejoined[j]);
            wrong += other && (!pairs.contains(taken_by(*other)) || times_of(taken_by(*other)) != times
                               || taken_by(*other)[j] >= best[j]);
            rejoins += other.has_value();
            not_shared += other && units > 1 && !shared_out(problem, *other);
        }
        for (size_t u = 0; u < unitigs; ++u) {
            for (const auto& [other, dearer] : {pair(&answer.with_fewer[u], answer.fewer[u]),
                                                pair(&answer.with_more[u], answer.more[u])}) {
                wrong += !same(*other ? (*other)->cost - least : never, dearer);
                not_shared += *other && units > 1 && !shared_out(problem, **other);
            }
        }
        close += std::isfinite(std::ranges::min(without));
    }
    REQUIRE(wrong == 0);
    REQUIRE(not_shared == 0);
    // There were such cases.
    CAPTURE(units, none, stopped, close, rejoins, apart);
    const size_t some = units == 3 ? 20 : 100;
    REQUIRE((none > some && stopped > some && close > some && rejoins > some));
    REQUIRE((units == 1 ? apart == 0 : apart > 0));
    REQUIRE((begun > 0) == (units > 1));
}

TEST_CASE("Units that share no unitig are searched apart, and have the paths that they have alone",
          "[path_search]") {
    std::minstd_rand random(3);
    size_t wrong = 0, both = 0;
    for (int round = 0; round < 2'000; ++round) {
        // Two problems of one unit each, and one that holds them side by side, and a unitig that no
        // path can take.
        array<PathProblem, 2> alone;
        PathProblem together{.left_out = {2.5}, .most = {MOST_USES}, .steps = {{0, 1, 0.0}}, .units = 2};
        for (int unit = 0; unit < 2; ++unit) {
            PathProblem& problem = alone[unit];
            const size_t unitigs = 1 + random() % 4, first = 2 * together.left_out.size();
            for (size_t u = 0; u < unitigs; ++u) {
                problem.left_out.push_back((double)(random() % 12));
                problem.most.push_back(MOST_USES);
            }
            for (size_t s = random() % (3 * unitigs + 1); s > 0; --s) {
                problem.steps.push_back({random() % (2 * unitigs), random() % (2 * unitigs), (double)(random() % 9)});
            }
            for (int f = 0; f < 4; ++f) {
                problem.fits.push_back({f / 2, f % 2, random() % (2 * unitigs), (double)(random() % 9)});
            }
            together.left_out.insert(together.left_out.end(), problem.left_out.begin(), problem.left_out.end());
            together.most.insert(together.most.end(), problem.most.begin(), problem.most.end());
            for (const PathProblem::Step& step : problem.steps) {
                together.steps.push_back({first + step.from, first + step.to, step.cost});
            }
            for (const PathProblem::Fit& fit : problem.fits) {
                together.fits.push_back({2 * unit + fit.strand, fit.side, first + fit.unitig, fit.cost});
            }
        }
        const PathAnswer answer = cheapest_paths(together, 1.0, 1e18);
        const array<PathAnswer, 2> own{cheapest_paths(alone[0], 1.0, 1e18), cheapest_paths(alone[1], 1.0, 1e18)};
        wrong += !answer.proved || answer.best.has_value() != (own[0].best && own[1].best);
        if (answer.best) {
            ++both;
            wrong += answer.groups != vector<int>{1, 1};
            wrong += std::abs(answer.best->cost - 2.5 - own[0].best->cost - own[1].best->cost) > 1e-4;
        }
    }
    REQUIRE(wrong == 0);
    REQUIRE((both > 100 && both < 1'900));
}

}

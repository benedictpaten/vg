#ifndef VG_ARTIFACTS_PATH_SEARCH_HPP_INCLUDED
#define VG_ARTIFACTS_PATH_SEARCH_HPP_INCLUDED

/** \file
 * The cheapest two paths through a graph of unitigs, one from each strand's flank before a unit and
 * one to each strand's after it, proved to be so.
 *
 * Most of what a pair costs is a sum over the steps and the flank fits that it takes. Three things
 * are not:
 *
 * - A unitig that neither path takes costs what it holds, once, however often the paths could.
 * - Together they take a unitig `MOST_USES` times at most.
 * - Each strand's flank is on one unitig on each side.
 *
 * All three are kept exactly by making the pair a perfect matching. A unitig has two ends, and each
 * end has `MOST_USES` nodes. A step is an edge between the ends that it joins, a flank is a node
 * that its fits join to unitigs' ends, and a time that a unitig is not taken is an edge between its
 * own two ends, which costs what the unitig holds for the first of its times and nothing for the
 * second. So the cheapest matching is the cheapest that enters and leaves each unitig as often, each
 * way round, with nothing taken by halves.
 *
 * What a matching does not keep is that it is all on the two paths. Some of it can be a circle
 * apart, or it can join the two flanks on one side. Some part of it then has not as many flanks
 * before the unit as after it, or has none. Any two paths leave that part by a step that the
 * matching does not take, or are not on it, and the search tries each of these. It goes on from what
 * may be cheapest, so the first two paths it comes to are the cheapest.
 *
 * Of pairs that cost the same, it gives one of fewest steps. Others can still cost as much, or next to
 * it. How much dearer a pair has to be that does without a step says how sure that step is.
 *
 * Which strand goes on which way from where both paths take a unitig is not part of this. All such
 * pairs take the same steps and cost the same.
 *
 * Several units can share the graph, where their reads were assembled together. Each has two paths
 * then, between its own flanks, and all of them are found at once: a unitig is left out only where no
 * unit's path takes it, and `MOST_USES` is for all of them together. One thing more is not kept by a
 * matching. Two paths that go from one unit's flanks to another's can be put right where they meet,
 * by changing tails, but not where they pass the unitig opposite ways round. So the search looks for
 * a way to go on from each unitig that is taken twice that takes each path to a flank of its own
 * unit. Where there is none, any answer has to take some step there more often than the matching does,
 * as what it has beside an answer's own steps can only be circles, which could be left in. The search
 * tries each of these.
 */

#include <array>
#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

namespace vg {
namespace multipass {

/// What is to be searched. An oriented unitig is twice its number, and one more where it is reversed.
struct PathProblem {
    struct Step {
        size_t from = 0;
        size_t to = 0;
        double cost = 0.0;
    };
    struct Fit {
        /// Twice the number of the unit, and one more for its second strand.
        int strand = 0;
        /// 0 before the unit, and 1 after it.
        int side = 0;
        /// The first unitig of a path that starts here, or the last of one that stops.
        size_t unitig = 0;
        double cost = 0.0;
    };
    /// What it costs to take none of each unitig, and how often it can be taken, up to `MOST_USES`.
    std::vector<double> left_out;
    std::vector<int> most;
    std::vector<Step> steps;
    std::vector<Fit> fits;
    /// How many units there are, each with two paths.
    int units = 1;
};

constexpr int MOST_USES = 2;

/// How many ways are followed at once to share a matching out among units. Where there are more, the
/// matching is taken for none, and what is found without it is not proved.
constexpr size_t MOST_WAYS = 1 << 14;

/// Two paths of each unit, as how often they take each step, and the fit of each strand's flank on each
/// side.
struct PathPair {
    std::vector<int> steps;
    std::vector<std::array<size_t, 2>> fits;
    /// How often the paths of each unit take each step, one way that they can, where there are several
    /// units. What two units' paths do between two places that both pass can be the other way about,
    /// for the same steps. That of `PathAnswer::best` is any, and the others' are as like it as can be.
    std::vector<std::vector<int>> of_unit;
    double cost = std::numeric_limits<double>::infinity();
};

struct PathAnswer {
    /// The cheapest pair that was found, if any.
    std::optional<PathPair> best;
    /// No pair costs less than this. It is what `best` costs where that is proved to be cheapest.
    double least = 0.0;
    /// Whether it is certain that `best` is the cheapest, or that there is none.
    bool proved = false;
    /// For each step and then each fit that `best` takes, how much more the cheapest pair costs that
    /// takes it less often, where that is `margin` or less, and infinity for all else.
    std::vector<double> without;
    /// The same for each unitig that `best` takes, and for taking each unitig more often than it does.
    /// Such a pair has other sequence.
    std::vector<double> fewer;
    std::vector<double> more;
    /// The pairs that these two are about, where they were found.
    std::vector<std::optional<PathPair>> with_fewer;
    std::vector<std::optional<PathPair>> with_more;
    /// For each step and fit that `best` takes, the cheapest pair that takes it less often, and yet all
    /// unitigs as often as `best`, where it costs up to `margin` more. Such a pair has the same
    /// sequence joined another way.
    std::vector<std::optional<PathPair>> rejoined;
    /// Whether all of these are certain. Where one is not, it is the least that it can be.
    bool margins_proved = false;
    /// How many matchings were made.
    size_t matchings = 0;
    /// How much of the budget was used.
    double spent = 0.0;
    /// How many units each group has that was searched apart from the others.
    std::vector<int> groups;
    /// Where there is no `best`, the units of a group that has no paths, or if none is certain not to
    /// have any, of all groups for which none were found.
    std::vector<size_t> pathless;
};

/**
 * Return the cheapest pair of paths, and how much more the others cost, up to `margin`.
 *
 * Units that can take no unitig in common are searched apart, and unitigs and steps that no path can
 * take from flank to flank are left out of it first.
 *
 * For several units it begins with paths that are found one unit at a time, each unit's again and
 * again beside those of the others until none gets cheaper. They are only to have an answer early: the
 * search goes on from there and does not depend on them, but for which of two that cost the same it gives.
 *
 * The search stops when it has used `budget`, in edges of the matchings it made times their nodes, and
 * in what it went through to share matchings out among units. All groups have the one budget.
 * What it had found by then is the answer, and not proved. This is a count and not a time so that a
 * call does not depend on what else the machine does.
 */
PathAnswer cheapest_paths(const PathProblem& problem, double margin, double budget,
                          size_t most_ways = MOST_WAYS);

/// Look for any paths at all, and stop at the first. `pathless` of what it returns is empty where there
/// are some, and `proved` says whether it is certain that there are none.
PathAnswer any_paths(const PathProblem& problem, double budget);

/// Return whether each unit's two paths can be made of the graph at all but for circles and for which
/// flanks they join.
bool may_have_paths(const PathProblem& problem);

} // namespace multipass
} // namespace vg

#endif

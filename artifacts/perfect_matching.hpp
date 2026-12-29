#ifndef VG_ARTIFACTS_PERFECT_MATCHING_HPP_INCLUDED
#define VG_ARTIFACTS_PERFECT_MATCHING_HPP_INCLUDED

/** \file
 * The cheapest perfect matching of a graph, by Edmonds's algorithm.
 */

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace vg {
namespace multipass {

/// An edge between two nodes, which are not the same.
struct MatchingEdge {
    size_t a = 0;
    size_t b = 0;
    int64_t cost = 0;
};

/// The cheapest perfect matching of a graph.
struct PerfectMatching {
    /// The edge that each node is matched by.
    std::vector<size_t> edge_of;
    int64_t cost = 0;
    /// For each edge, how much dearer than `cost` any perfect matching that has it is, at least.
    std::vector<int64_t> dearer;
};

/**
 * Return the cheapest perfect matching of `nodes` nodes by `edges`, or nothing where there is none.
 *
 * This is Edmonds's algorithm with a price for each node and each odd set, as Galil describes it
 * ("Efficient algorithms for finding maximum matching in graphs", ACM Computing Surveys, 1986), and
 * takes time in proportion to the nodes times the edges, or to the cube of the nodes. The same input
 * gives the same matching.
 */
std::optional<PerfectMatching> cheapest_perfect_matching(size_t nodes,
                                                         const std::vector<MatchingEdge>& edges);

} // namespace multipass
} // namespace vg

#endif

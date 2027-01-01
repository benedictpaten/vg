#ifndef VG_UNIT_POOLING_HPP_INCLUDED
#define VG_UNIT_POOLING_HPP_INCLUDED

/** \file unit_pooling.hpp
 *
 * The pooling of neighbouring units that share reads, so that they are assembled together.
 */

#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// A unit as `pool_units` sees it: its name, the reads it takes, and where its sites' bound
/// nodes are on the reference path, if they are on one.
struct PoolUnit {
    string name;
    size_t reads = 0;
    /// The bases of those reads.
    size_t bases = 0;
    string path;
    int64_t start = 0;
    int64_t end = 0;
};

/// What `pool_units` found for a pair of units with links: the reads with their primary in
/// `b`'s reads and a secondary record on `a`'s nodes (`a_from_b`), the other way (`b_from_a`),
/// each as a share of the smaller unit's reads, their distance where they are on one path, and
/// whether they are linked, or else why not.
struct PoolLink {
    size_t a = 0;
    size_t b = 0;
    size_t a_from_b = 0;
    size_t b_from_a = 0;
    double a_share = 0;
    double b_share = 0;
    optional<int64_t> distance;
    bool linked = false;
    string why_not;
};

/// The distance between two units on one reference path: the bases between the nearer bound
/// nodes of their sites, 0 where their stretches overlap, or nothing on different paths.
optional<int64_t> pool_distance_of(const PoolUnit& a, const PoolUnit& b);

/// Return `groups` of the numbers below `count`, with those that share one made one: each of more
/// than one number, in order, and in the order of their first.
vector<vector<size_t>> united(const vector<vector<size_t>>& groups, size_t count);

/// Decide which of `units` to pool from `links`, keyed (a, b) with the reads whose primary is in
/// b's reads and that have a secondary record on a's nodes. A pair is linked where each way's
/// reads are at least `fraction` of the smaller unit's reads, and, where `distance` is given, the
/// units are on one path at most that many bases apart. Linked pairs are pooled as connected components: a unit is in
/// one assembly only, so a unit linked to two others pools all three. Return each pair with
/// links, in order, in `found`, and the pools of more than one unit, each in order.
vector<vector<size_t>> pool_units(const vector<PoolUnit>& units,
                                  const map<pair<size_t, size_t>, size_t>& links,
                                  double fraction, const optional<int64_t>& distance,
                                  vector<PoolLink>& found);

/// Take out of `pools`, indices in `units`, those whose units' reads have more than `most` bases in all, and
/// return them: their units are assembled each alone.
vector<vector<size_t>> take_oversized(vector<vector<size_t>>& pools, const vector<PoolUnit>& units,
                                      size_t most);

/// Return, for each unit, how many of the reads named in `secondaries[u]`, those with a secondary
/// record on its nodes, are in no unit's reads, `primaries`: their primary records are elsewhere, in
/// a unit that this call does not have, or in none.
vector<size_t> links_outside(const vector<unordered_set<string>>& secondaries,
                             const vector<unordered_set<string>>& primaries);

/// Return the audit line that says that `reads` such reads have a secondary record on `unit`.
string outside_link_line(const PoolUnit& unit, size_t reads);

/// Return the audit line of `link` between `units`.
string pool_link_line(const vector<PoolUnit>& units, const PoolLink& link);

}

#endif

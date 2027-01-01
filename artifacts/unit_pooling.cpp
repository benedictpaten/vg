#include "unit_pooling.hpp"
#include "assembly_proposer_internal.hpp"
#include "edit_snarl_decomposition_overlay.hpp"
#include "site_read_source.hpp"
#include "staged_site.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <optional>
#include <ostream>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// Return the index in `selected` of the first site of the unit named `name` (its first site's id
/// made safe for a file name), where `root` gives each selected site's unit, or nothing where no
/// unit has that name. Where two units have the name, return the later one.
static optional<size_t> unit_named(std::string_view name, const vector<StagedSite*>& sites,
                                   const vector<size_t>& selected,
                                   const function<size_t(size_t)>& root) {
    optional<size_t> found;
    for (size_t k = 0; k < selected.size(); ++k) {
        if (root(k) == k && file_safe(sites[selected[k]]->id) == name) {
            found = k;
        }
    }
    return found;
}

/// Return the bases of the nodes in `nodes` that `aln` visits, each node counted once. This is the
/// measure by which a read is taken into a unit.
static size_t bases_on_nodes(const HandleGraph& graph, const Alignment& aln,
                             const unordered_set<nid_t>& nodes) {
    unordered_set<nid_t> visited;
    size_t bases = 0;
    for (const Mapping& mapping : aln.path().mapping()) {
        const nid_t id = mapping.position().node_id();
        if (nodes.contains(id) && visited.insert(id).second) {
            bases += graph.get_length(graph.get_handle(id));
        }
    }
    return bases;
}

/// Widen the stretch of reference path that `unit` covers to the bound nodes of `site`, where
/// they are on the site's reference path. The unit takes the path of the first site placed on
/// one. A site on another path leaves the unit's stretch as it is.
static void widen_to_site(const PathPositionHandleGraph& graph,
                          const EditSnarlDecompositionOverlay& decomposition,
                          const StagedSite& site, PoolUnit& unit) {
    if (site.reference.no_reference || !graph.has_path(site.reference.path_name)) {
        return;
    }
    const path_handle_t path = graph.get_path_handle(site.reference.path_name);
    for (const handle_t& bound : {decomposition.get_site_start(site.net),
                                  decomposition.get_site_end(site.net)}) {
        graph.for_each_step_on_handle(bound, [&](const step_handle_t& step) {
            if (graph.get_path_handle_of_step(step) != path) {
                return;
            }
            const int64_t at = graph.get_position_of_step(step);
            const int64_t after = at + (int64_t)graph.get_length(bound);
            if (unit.path.empty()) {
                unit.path = site.reference.path_name;
                unit.start = at;
                unit.end = after;
            } else if (unit.path == site.reference.path_name) {
                unit.start = std::min(unit.start, at);
                unit.end = std::max(unit.end, after);
            }
        });
    }
}

/// Count the reads that link each pair of units, keyed (a, b): the reads named in `primaries[b]`,
/// the reads of unit b, that have a secondary record on unit a's nodes, named in
/// `secondaries[a]`. A read that is also one of unit a's own reads links nothing.
static map<pair<size_t, size_t>, size_t> count_links(const vector<unordered_set<string>>& secondaries,
                                                     const vector<unordered_set<string>>& primaries) {
    unordered_map<string, vector<size_t>> holders;
    for (size_t u = 0; u < primaries.size(); ++u) {
        for (const string& name : primaries[u]) {
            holders[name].push_back(u);
        }
    }
    map<pair<size_t, size_t>, size_t> links;
    for (size_t a = 0; a < secondaries.size(); ++a) {
        for (const string& name : secondaries[a]) {
            const auto found = holders.find(name);
            if (found == holders.end() || primaries[a].contains(name)) {
                continue;
            }
            for (const size_t b : found->second) {
                ++links[{a, b}];
            }
        }
    }
    return links;
}

vector<size_t> links_outside(const vector<unordered_set<string>>& secondaries,
                             const vector<unordered_set<string>>& primaries) {
    unordered_set<string> held;
    for (const unordered_set<string>& names : primaries) {
        held.insert(names.begin(), names.end());
    }
    vector<size_t> outside;
    for (const unordered_set<string>& names : secondaries) {
        outside.push_back(std::ranges::count_if(names, [&](const string& name) {
            return !held.contains(name);
        }));
    }
    return outside;
}

string outside_link_line(const PoolUnit& unit, size_t reads) {
    std::ostringstream line;
    line << std::fixed << std::setprecision(3) << "[vg call] assembly: pool links " << unit.name
         << " (" << unit.reads << " reads): partner outside this call: " << reads
         << " reads that no unit of this call has have a secondary on it ("
         << (double)reads / (double)std::max<size_t>(unit.reads, 1) << " of its reads)";
    return line.str();
}

/// Return the names of the units of `pool`, indices in `units`, separated by commas.
static string unit_names(const vector<size_t>& pool, const vector<PoolUnit>& units) {
    string names;
    for (const size_t u : pool) {
        names += (names.empty() ? "" : ", ") + units[u].name;
    }
    return names;
}

/// Return the bases of the reads of the units of `pool`, a read of several units counted in each.
static size_t pool_bases(const vector<size_t>& pool, const vector<PoolUnit>& units) {
    size_t bases = 0;
    for (const size_t u : pool) {
        bases += units[u].bases;
    }
    return bases;
}

vector<vector<size_t>> take_oversized(vector<vector<size_t>>& pools, const vector<PoolUnit>& units,
                                      size_t most) {
    vector<vector<size_t>> oversized, kept;
    for (vector<size_t>& pool : pools) {
        (pool_bases(pool, units) > most ? oversized : kept).push_back(std::move(pool));
    }
    pools = std::move(kept);
    return oversized;
}

vector<size_t> AssemblyProposer::pool_together(const Parts& parts, const vector<StagedSite*>& sites,
                                               const vector<size_t>& selected,
                                               const vector<array<optional<Window>, 2>>& windows,
                                               const function<size_t(size_t)>& root,
                                               const function<void(size_t, size_t)>& join,
                                               const vector<char>& in_run) const {
    vector<size_t> pooled_sites;
    if (options.auto_pool) {
        // The units as they stand, each as its first site's index in `selected` and its sites',
        // without the repeat runs.
        map<size_t, vector<size_t>> by_root;
        for (size_t k = 0; k < selected.size(); ++k) {
            by_root[root(k)].push_back(k);
        }
        vector<size_t> firsts;
        vector<LinkedUnit> units;
        for (const auto& [first, ks] : by_root) {
            if (std::ranges::any_of(ks, [&](size_t k) { return in_run[k] != 0; })) {
                continue;
            }
            firsts.push_back(first);
            LinkedUnit& unit = units.emplace_back();
            for (const size_t k : ks) {
                unit.members.push_back(selected[k]);
                unit.windows.push_back(&windows[k]);
            }
        }
        for (const vector<size_t>& pool : link_units(parts, sites, units, options.pool_distance)) {
            for (const size_t u : pool) {
                join(firsts[pool.front()], firsts[u]);
                pooled_sites.push_back(firsts[u]);
            }
        }
    }
    // The units `AssemblyOptions::pools` names are made one, as named by their first sites.
    for (const vector<string>& pool : options.pools) {
        optional<size_t> joined;
        for (const string& name : pool) {
            const optional<size_t> found = unit_named(name, sites, selected, root);
            if (!found.has_value()) {
                cerr << "[vg call] assembly: no unit " << name << " to pool" << endl;
                continue;
            }
            if (joined.has_value()) {
                join(*joined, *found);
            }
            joined = root(*found);
            pooled_sites.push_back(*found);
        }
    }
    return pooled_sites;
}

void AssemblyProposer::find_pools(const Parts& parts, const vector<StagedSite*>& sites,
                                  Selected& selected) const {
    vector<size_t> firsts;
    vector<LinkedUnit> units;
    unordered_map<string, size_t> named;
    for (const auto& [first, unit] : selected.units) {
        named[file_safe(sites[unit.members.front()]->id)] = firsts.size();
        firsts.push_back(first);
        LinkedUnit& linked = units.emplace_back(
            LinkedUnit{.members = unit.members, .windows = {}, .span = unit.span.get()});
        for (const array<optional<Window>, 2>& both : unit.windows) {
            linked.windows.push_back(&both);
        }
    }
    vector<vector<size_t>> pools;
    if (options.auto_pool) {
        pools = link_units(parts, sites, units, nullopt);
    }
    for (const vector<string>& pool : options.pools) {
        vector<size_t>& one = pools.emplace_back();
        for (const string& name : pool) {
            const auto found = named.find(name);
            if (found == named.end()) {
                cerr << "[vg call] assembly: no unit " << name << " to pool" << endl;
            } else {
                one.push_back(found->second);
            }
        }
    }
    for (vector<size_t>& pool : united(pools, units.size())) {
        for (size_t& u : pool) {
            u = firsts[u];
            selected.units.at(u).pooled = true;
        }
        selected.pools.push_back(std::move(pool));
    }
}

vector<vector<size_t>> AssemblyProposer::link_units(const Parts& parts,
                                                    const vector<StagedSite*>& sites,
                                                    const vector<LinkedUnit>& units,
                                                    const optional<int64_t>& distance) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    const size_t count = units.size();
    // One unit has no other to be pooled with, but can have a partner outside the call.
    if (count == 0 || (distance && count < 2)) {
        return {};
    }
    vector<unordered_set<nid_t>> nodes(count);
    vector<unordered_set<string>> secondaries(count);
    vector<PoolUnit> described(count);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < count; ++u) {
        const LinkedUnit& given = units[u];
        unordered_set<nid_t> bounds;
        size_t window_nodes = 0;
        nodes[u] = read_nodes(parts, sites, given.members, given.windows, given.span, bounds,
                              window_nodes);
        parts.read_source->for_each_secondary(id_ranges(nodes[u]), [&](const Alignment& aln) {
            if (bases_on_nodes(graph, aln, nodes[u]) >= min_window_bases) {
                secondaries[u].insert(aln.name());
            }
        });
        PoolUnit& unit = described[u];
        unit.name = file_safe(sites[given.members.front()]->id);
        for (const size_t member : given.members) {
            widen_to_site(graph, *parts.sites, *sites[member], unit);
        }
    }
    // A GAF with no secondary records links nothing, and its reads are not fetched again.
    if (std::ranges::all_of(secondaries, [](const unordered_set<string>& names) { return names.empty(); })) {
        return {};
    }
    // Each unit's reads, as `prepare` takes them, but by their names only.
    vector<unordered_set<string>> primaries(count);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < count; ++u) {
        const vector<pair<nid_t, nid_t>> ranges = id_ranges(nodes[u]);
        auto take = [&](const SiteRead& read) {
            if (bases_on_nodes(graph, *read.aln, nodes[u]) >= min_window_bases) {
                if (primaries[u].insert(read.aln->name()).second) {
                    described[u].bases += read.aln->sequence().size();
                }
            }
        };
        parts.read_source->for_each_read_uncounted(ranges, take);
        parts.read_source->for_each_read_below_floor(ranges, take);
        described[u].reads = primaries[u].size();
    }
    const map<pair<size_t, size_t>, size_t> links = count_links(secondaries, primaries);
    vector<PoolLink> found;
    vector<vector<size_t>> pools =
        pool_units(described, links, options.pool_link_fraction, distance, found);
    const vector<vector<size_t>> oversized = take_oversized(pools, described, options.most_pool_bases);
    if (options.report) {
        for (const PoolLink& link : found) {
            cerr << pool_link_line(described, link) << endl;
        }
        for (const vector<size_t>& pool : pools) {
            cerr << "[vg call] assembly: pooled by their reads' secondary records: "
                 << unit_names(pool, described) << " (" << pool_bases(pool, described)
                 << " bases of reads)" << endl;
        }
        for (const vector<size_t>& pool : oversized) {
            cerr << "[vg call] assembly: not pooled, though their reads' secondary records link them, as"
                 << " their reads have " << pool_bases(pool, described) << " bases and a pool at most "
                 << options.most_pool_bases << ": " << unit_names(pool, described) << endl;
        }
        if (!distance) {
            const vector<size_t> outside = links_outside(secondaries, primaries);
            for (size_t u = 0; u < count; ++u) {
                if (outside[u] > 0
                    && (double)outside[u] >= options.pool_link_fraction * (double)described[u].reads) {
                    cerr << outside_link_line(described[u], outside[u]) << endl;
                }
            }
        }
    }
    return pools;
}

optional<int64_t> pool_distance_of(const PoolUnit& a, const PoolUnit& b) {
    if (a.path.empty() || a.path != b.path) {
        return nullopt;
    }
    return std::max<int64_t>({0, b.start - a.end, a.start - b.end});
}

vector<vector<size_t>> united(const vector<vector<size_t>>& groups, size_t count) {
    vector<size_t> root(count);
    std::iota(root.begin(), root.end(), 0);
    std::function<size_t(size_t)> find = [&](size_t x) { return root[x] == x ? x : root[x] = find(root[x]); };
    for (const vector<size_t>& group : groups) {
        for (const size_t one : group) {
            const size_t a = find(group.front());
            const size_t b = find(one);
            root[std::max(a, b)] = std::min(a, b);
        }
    }
    map<size_t, vector<size_t>> components;
    for (size_t u = 0; u < count; ++u) {
        components[find(u)].push_back(u);
    }
    vector<vector<size_t>> pools;
    for (auto& [first, members] : components) {
        if (members.size() > 1) {
            pools.push_back(std::move(members));
        }
    }
    return pools;
}

/// Return what the links between units `a` and `b` show (see `pool_units`): their counts each
/// way, their shares of the smaller unit's reads, the units' distance, and whether they pool.
static PoolLink judge_link(const vector<PoolUnit>& units,
                           const map<pair<size_t, size_t>, size_t>& links, size_t a, size_t b,
                           double fraction, const optional<int64_t>& distance) {
    PoolLink link{.a = a, .b = b};
    const auto count = [&links](size_t x, size_t y) {
        const auto at = links.find({x, y});
        return at == links.end() ? size_t(0) : at->second;
    };
    link.a_from_b = count(a, b);
    link.b_from_a = count(b, a);
    const size_t smaller = std::min(units[a].reads, units[b].reads);
    link.a_share = smaller == 0 ? 0.0 : (double)link.a_from_b / (double)smaller;
    link.b_share = smaller == 0 ? 0.0 : (double)link.b_from_a / (double)smaller;
    link.distance = pool_distance_of(units[a], units[b]);
    if (link.a_share < fraction && link.b_share < fraction) {
        link.why_not = "links below the share both ways";
    } else if (link.a_share < fraction || link.b_share < fraction) {
        link.why_not = "links below the share one way";
    } else if (distance && !link.distance) {
        link.why_not = "not on one reference path";
    } else if (distance && *link.distance > *distance) {
        link.why_not = "too far apart";
    } else {
        link.linked = true;
    }
    return link;
}

vector<vector<size_t>> pool_units(const vector<PoolUnit>& units,
                                  const map<pair<size_t, size_t>, size_t>& links,
                                  double fraction, const optional<int64_t>& distance,
                                  vector<PoolLink>& found) {
    found.clear();
    // Each pair with links either way, once.
    std::set<pair<size_t, size_t>> pairs;
    for (const auto& [ends, count] : links) {
        if (count > 0 && ends.first != ends.second) {
            pairs.emplace(std::min(ends.first, ends.second), std::max(ends.first, ends.second));
        }
    }
    vector<vector<size_t>> linked;
    for (const auto& [a, b] : pairs) {
        PoolLink link = judge_link(units, links, a, b, fraction, distance);
        if (link.linked) {
            linked.push_back({a, b});
        }
        found.push_back(std::move(link));
    }
    return united(linked, units.size());
}

string pool_link_line(const vector<PoolUnit>& units, const PoolLink& link) {
    std::ostringstream line;
    line << std::fixed << std::setprecision(3);
    const PoolUnit& a = units[link.a];
    const PoolUnit& b = units[link.b];
    line << "[vg call] assembly: pool links " << a.name << " (" << a.reads << " reads) and " << b.name << " ("
         << b.reads << " reads): " << link.a_from_b << " reads of " << b.name << " with a secondary on "
         << a.name << " (" << link.a_share << " of the smaller unit's reads), " << link.b_from_a
         << " the other way (" << link.b_share << "); distance ";
    if (link.distance.has_value()) {
        line << *link.distance << " bp on " << a.path;
    } else {
        line << "none, on " << (a.path.empty() ? "no path" : a.path) << " and " << (b.path.empty() ? "no path" : b.path);
    }
    line << ": " << (link.linked ? "pooled" : "not pooled, " + link.why_not);
    return line.str();
}

}

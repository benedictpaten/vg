#include "assembly_selection.hpp"
#include "assembly_proposer_internal.hpp"
#include "allele_splicer.hpp"
#include "assembly_report.hpp"
#include "materialized_site.hpp"
#include "site_run.hpp"
#include "site_read_source.hpp"
#include "site_values.hpp"
#include "strand_window.hpp"
#include "walk_alignment.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <functional>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

double local_share(const vector<size_t>& step_lengths, const vector<ReadMarks>& reads,
                   size_t window, bool departures) {
    // The stretches each step lies in.
    vector<pair<size_t, size_t>> stretches(step_lengths.size());
    size_t at = 0;
    size_t last = 0;
    for (size_t i = 0; i < step_lengths.size(); ++i) {
        const size_t length = std::max<size_t>(step_lengths[i], 1);
        stretches[i] = {at / window, (at + length - 1) / window};
        last = std::max(last, stretches[i].second);
        at += step_lengths[i];
    }
    if (step_lengths.empty()) {
        return 0.0;
    }
    // For each stretch, the reads that visit it and those that have a large indel in it, each
    // counted once.
    vector<size_t> visiting(last + 1, 0);
    vector<size_t> marked(last + 1, 0);
    vector<size_t> seen(last + 1, SIZE_MAX);
    vector<size_t> seen_mark(last + 1, SIZE_MAX);
    for (size_t r = 0; r < reads.size(); ++r) {
        for (const size_t step : reads[r].visited) {
            for (size_t w = stretches[step].first; w <= stretches[step].second; ++w) {
                if (seen[w] != r) {
                    seen[w] = r;
                    ++visiting[w];
                }
            }
        }
        auto mark = [&](const vector<size_t>& steps) {
            for (const size_t step : steps) {
                for (size_t w = stretches[step].first; w <= stretches[step].second; ++w) {
                    if (seen_mark[w] != r) {
                        seen_mark[w] = r;
                        ++marked[w];
                    }
                }
            }
        };
        mark(reads[r].events);
        if (departures) {
            mark(reads[r].departures);
        }
    }
    size_t best = 0;
    for (size_t w = 1; w <= last; ++w) {
        if (marked[w] > marked[best]) {
            best = w;
        }
    }
    return marked[best] == 0 ? 0.0
                             : (double)marked[best] / (double)std::max(visiting[best], marked[best]);
}

vector<size_t> large_indel_mappings(const Alignment& aln) {
    vector<size_t> found;
    for (int m = 0; m < aln.path().mapping_size(); ++m) {
        for (const Edit& edit : aln.path().mapping(m).edit()) {
            const size_t read_bases = (size_t)edit.to_length();
            const size_t graph_bases = (size_t)edit.from_length();
            const size_t indel = read_bases > graph_bases ? read_bases - graph_bases
                                                          : graph_bases - read_bases;
            if (indel >= LARGE_INDEL_MIN_LENGTH) {
                found.push_back((size_t)m);
                break;
            }
        }
    }
    return found;
}

vector<size_t> departure_mappings(const Alignment& aln, const WalkOrientations& walks,
                                  size_t min_length, const WalkOrientations& bounds) {
    const Path& path = aln.path();
    const int count = path.mapping_size();
    // Each mapping's orientations on the walks, read the read's way (0 where its node is on
    // neither walk), and its graph bases; the first and last mappings inside the site; and the
    // first and last there or on a bound.
    vector<uint8_t> way(count, 0);
    vector<size_t> bases(count, 0);
    size_t along = 0;
    size_t against = 0;
    int first_on = -1;
    int last_on = -1;
    int first_at = -1;
    int last_at = -1;
    for (int m = 0; m < count; ++m) {
        const Mapping& mapping = path.mapping(m);
        bases[m] = (size_t)std::max(0, mapping_from_length(mapping));
        const nid_t node = mapping.position().node_id();
        const auto inside = walks.find(node);
        const auto bound = bounds.find(node);
        uint8_t taken = (uint8_t)((inside != walks.end() ? inside->second : 0)
                                  | (bound != bounds.end() ? bound->second : 0));
        if (taken == 0) {
            continue;
        }
        if (mapping.position().is_reverse()) {
            taken = (uint8_t)(((taken & 1) << 1) | ((taken & 2) >> 1));
        }
        way[m] = taken;
        first_at = first_at < 0 ? m : first_at;
        last_at = m;
        if (inside != walks.end()) {
            first_on = first_on < 0 ? m : first_on;
            last_on = m;
        }
    }
    if (first_on < 0) {
        return {};
    }
    // What the read has beyond a bound it enters or leaves the site by goes the bound's way.
    if (first_at < first_on) {
        bases[first_at] = std::accumulate(bases.begin(), bases.begin() + first_at + 1, (size_t)0);
    }
    if (last_at > last_on) {
        bases[last_at] = std::accumulate(bases.begin() + last_at, bases.end(), (size_t)0);
    }
    for (int m = first_at; m <= last_at; ++m) {
        along += way[m] == 1 ? bases[m] : 0;
        against += way[m] == 2 ? bases[m] : 0;
    }
    // The orientation, of the read's, that no walk takes where the read is read its own way.
    const uint8_t other = along >= against ? 2 : 1;
    auto departs = [&](int m) {
        return way[m] == other || (way[m] == 0 && m > first_on && m < last_on);
    };
    vector<size_t> found;
    for (int m = 0; m < count;) {
        if (!departs(m)) {
            ++m;
            continue;
        }
        int end = m;
        size_t run = 0;
        while (end < count && departs(end)) {
            run += bases[end];
            ++end;
        }
        if (run >= min_length) {
            if (m > 0 && way[m - 1] != 0) {
                found.push_back((size_t)(m - 1));
            }
            for (int k = m; k < end; ++k) {
                if (way[k] != 0) {
                    found.push_back((size_t)k);
                }
            }
            if (end < count && way[end] != 0) {
                found.push_back((size_t)end);
            }
        }
        m = end;
    }
    return found;
}

vector<size_t> join_sites(const vector<optional<size_t>>& run_of, const vector<char>& keeps_ends,
                          const vector<vector<pair<nid_t, nid_t>>>& ranges) {
    vector<size_t> unit_of(run_of.size());
    std::iota(unit_of.begin(), unit_of.end(), 0);
    std::function<size_t(size_t)> root = [&](size_t x) {
        return unit_of[x] == x ? x : unit_of[x] = root(unit_of[x]);
    };
    // Each unit's root is its first site, whatever order its sites are joined in.
    auto join = [&](size_t x, size_t y) {
        const size_t a = root(x);
        const size_t b = root(y);
        if (a != b) {
            unit_of[std::max(a, b)] = std::min(a, b);
        }
    };
    unordered_map<size_t, size_t> first_of_run;
    // Two windows share a node where two of their ranges overlap: the ranges of every window, sorted
    // by their first ids, are swept once, and one that starts at or before the end of the
    // furthest-reaching so far shares a node with it.
    vector<std::tuple<nid_t, nid_t, size_t>> swept;
    for (size_t k = 0; k < run_of.size(); ++k) {
        if (run_of[k]) {
            join(k, first_of_run.emplace(*run_of[k], k).first->second);
        }
        if (!keeps_ends[k]) {
            for (const auto& [first, last] : ranges[k]) {
                swept.emplace_back(first, last, k);
            }
        }
    }
    std::ranges::sort(swept);
    bool reached = false;
    nid_t reach = 0;
    size_t reacher = 0;
    for (const auto& [first, last, k] : swept) {
        if (reached && first <= reach) {
            join(k, reacher);
        }
        if (!reached || last > reach) {
            reached = true;
            reach = last;
            reacher = k;
        }
    }
    for (size_t k = 0; k < unit_of.size(); ++k) {
        root(k);
    }
    return unit_of;
}

AssemblyProposer::SiteShares AssemblyProposer::share_at(const Parts& parts,
                                                         const AlleleSplicer& splicer,
                                                         const StagedSite& site) const {
    const HandleGraph& graph = *parts.graph;
    SiteShares found;
    // Each strand's steps inside the site, and the step each of their nodes first is; and the
    // orientations either walk takes each node inside the site in, and each bound node.
    vector<size_t> lengths[2];
    unordered_map<nid_t, size_t> step_of[2];
    WalkOrientations orientations;
    WalkOrientations bounds;
    auto take = [&](WalkOrientations& nodes, handle_t node) {
        nodes[graph.get_id(node)] |= graph.get_is_reverse(node) ? 2 : 1;
    };
    for (int strand = 0; strand < 2; ++strand) {
        Traversal walk;
        StepSequences steps;
        if (!splicer.strand_walk(site, strand, walk, steps) || walk.size() < 3) {
            continue;
        }
        for (size_t k = 1; k + 1 < walk.size(); ++k) {
            const nid_t id = graph.get_id(walk[k]);
            step_of[strand].try_emplace(id, k - 1);
            lengths[strand].push_back(steps.empty() ? graph.get_length(walk[k]) : steps[k].size());
            take(orientations, walk[k]);
        }
        take(bounds, walk.front());
        take(bounds, walk.back());
    }
    if (orientations.empty()) {
        return found;
    }
    vector<nid_t> inside;
    inside.reserve(orientations.size());
    for (const auto& [id, taken] : orientations) {
        inside.push_back(id);
    }
    const vector<pair<nid_t, nid_t>> ranges =
        id_ranges(unordered_set<nid_t>(inside.begin(), inside.end()));
    // Each read's marks on the steps of the strands it goes to, as for the read sets.
    const array<bool, 2> has{!lengths[0].empty(), !lengths[1].empty()};
    const size_t phase_set = parts.read_strands->phase_set_of(site.record_key);
    vector<ReadMarks> marks[2];
    parts.read_source->for_each_read_uncounted(ranges, [&](const SiteRead& read) {
        const Alignment& aln = *read.aln;
        const array<bool, 2> sets =
            read_sets_of(parts.read_strands->read_strand_of(aln.name()), phase_set, has);
        const vector<size_t> events = large_indel_mappings(aln);
        const vector<size_t> departures =
            departure_mappings(aln, orientations, LARGE_INDEL_MIN_LENGTH, bounds);
        for (int strand = 0; strand < 2; ++strand) {
            if (!sets[strand]) {
                continue;
            }
            ReadMarks marked;
            // The step of each mapping on the strand's walk, by mapping.
            vector<optional<size_t>> on(aln.path().mapping_size());
            for (int m = 0; m < aln.path().mapping_size(); ++m) {
                const auto step = step_of[strand].find(aln.path().mapping(m).position().node_id());
                if (step != step_of[strand].end()) {
                    marked.visited.push_back(step->second);
                    on[m] = step->second;
                }
            }
            if (marked.visited.empty()) {
                continue;
            }
            for (const size_t m : events) {
                if (on[m]) {
                    marked.events.push_back(*on[m]);
                }
            }
            // A departure on a node of the other strand's walk alone is marked at the nearest
            // mapping on this strand's walk.
            for (const size_t m : departures) {
                for (size_t d = 0; d < on.size(); ++d) {
                    if (m >= d && on[m - d]) {
                        marked.departures.push_back(*on[m - d]);
                        break;
                    }
                    if (m + d < on.size() && on[m + d]) {
                        marked.departures.push_back(*on[m + d]);
                        break;
                    }
                }
            }
            marks[strand].push_back(std::move(marked));
        }
    });
    for (int strand = 0; strand < 2; ++strand) {
        found.reads[strand] = marks[strand].size();
        found.indels[strand] = local_share(lengths[strand], marks[strand], signal_window, false);
        found.shares[strand] = local_share(lengths[strand], marks[strand], signal_window, true);
    }
    return found;
}

ChainStep next_on_chain(const HandleGraph& graph, const handle_t& end, size_t self,
                        const unordered_map<handle_t, size_t>& starts,
                        const unordered_set<handle_t>& uncalled, size_t max_bases,
                        const CrossUncalled& cross) {
    ChainStep step;
    auto starts_site = [&](const handle_t& node) {
        const auto starting = starts.find(node);
        if (starting == starts.end() || starting->second == self) {
            return false;
        }
        step.next = starting->second;
        return true;
    };
    size_t bases = 0;
    bool reached = walk_to_next_site(graph, end, max_bases, starts_site, step.junction, bases);
    while (!reached && cross && uncalled.contains(step.junction.back())) {
        // Go on along the crossing of the site with no call.
        const optional<UncalledCrossing> crossing = cross(step.junction.back());
        if (!crossing || crossing->nodes.size() < 2) {
            break;
        }
        for (size_t i = 1; i < crossing->nodes.size(); ++i) {
            step.junction.push_back(crossing->nodes[i]);
            bases += graph.get_length(step.junction.back());
        }
        step.crossed.push_back(crossing->record_key);
        step.crossed_nodes.insert(step.crossed_nodes.end(), crossing->inside.begin(), crossing->inside.end());
        if (bases > max_bases) {
            break;
        }
        vector<handle_t> onwards;
        size_t more = 0;
        reached = walk_to_next_site(graph, step.junction.back(), max_bases - bases, starts_site,
                                    onwards, more);
        step.junction.insert(step.junction.end(), onwards.begin() + 1, onwards.end());
        bases += more - graph.get_length(onwards.front());
    }
    return step;
}

optional<SiteRun> chain_run(const HandleGraph& graph, const vector<handle_t>& ends,
                            const unordered_map<handle_t, size_t>& starts,
                            const unordered_set<handle_t>& uncalled,
                            const vector<size_t>& selected, const unordered_set<nid_t>& window,
                            size_t max_bases, SpanRefusal& refusal, const CrossUncalled& cross) {
    const unordered_set<size_t> wanted(selected.begin(), selected.end());
    // From each selected site, the sites passed up to the next selected one, that one last, and
    // the junctions before each.
    unordered_map<size_t, SiteRun> onward;
    unordered_set<size_t> followed;
    bool stopped_uncalled = false;
    for (const size_t from : selected) {
        SiteRun hops;
        size_t at = from;
        while (hops.members.size() <= starts.size()) {
            ChainStep step = next_on_chain(graph, ends[at], at, starts, uncalled, max_bases, cross);
            vector<handle_t>& nodes = step.junction;
            if (!step.next) {
                stopped_uncalled = stopped_uncalled || uncalled.contains(nodes.back());
                break;
            }
            const size_t found = *step.next;
            if (!window.contains(graph.get_id(nodes.back()))) {
                break;
            }
            hops.junctions.push_back(std::move(nodes));
            hops.members.push_back(found);
            hops.crossed.insert(hops.crossed.end(), step.crossed.begin(), step.crossed.end());
            hops.crossed_nodes.insert(hops.crossed_nodes.end(), step.crossed_nodes.begin(),
                                      step.crossed_nodes.end());
            if (wanted.contains(found)) {
                followed.insert(found);
                onward[from] = std::move(hops);
                break;
            }
            at = found;
        }
    }
    // The run starts at the one selected site no other is followed by, and goes on until every
    // selected site is in it.
    vector<size_t> heads;
    for (const size_t site : selected) {
        if (!followed.contains(site)) {
            heads.push_back(site);
        }
    }
    SiteRun run;
    if (heads.size() == 1) {
        run.members.push_back(heads.front());
        size_t reached = 1;
        for (auto next = onward.find(heads.front()); next != onward.end();
             next = onward.find(run.members.back())) {
            run.members.insert(run.members.end(), next->second.members.begin(),
                               next->second.members.end());
            run.junctions.insert(run.junctions.end(), next->second.junctions.begin(),
                                 next->second.junctions.end());
            run.crossed.insert(run.crossed.end(), next->second.crossed.begin(),
                               next->second.crossed.end());
            run.crossed_nodes.insert(run.crossed_nodes.end(), next->second.crossed_nodes.begin(),
                                     next->second.crossed_nodes.end());
            if (++reached > selected.size()) {
                break;
            }
        }
        if (reached == selected.size()) {
            return run;
        }
    }
    refusal = stopped_uncalled ? SpanRefusal::uncalled : SpanRefusal::chain;
    return std::nullopt;
}

AssemblyProposer::Selection::Selection() = default;
AssemblyProposer::Selection::Selection(Selection&&) noexcept = default;
AssemblyProposer::Selection& AssemblyProposer::Selection::operator=(Selection&&) noexcept = default;
AssemblyProposer::Selection::~Selection() = default;

AssemblyProposer::Selection AssemblyProposer::select(const Parts& parts,
                                                     const AlleleSplicer& splicer,
                                                     const vector<StagedSite*>& top_level,
                                                     const vector<StagedSite*>& sites,
                                                     const vector<RepeatRun>& repeats) {
    counted = AssemblyCounts();
    counted.sites = sites.size();
    Selection selection;
    if (sites.empty()) {
        return selection;
    }
    selection.held = std::make_unique<Selected>();
    selection.held->splicer = &splicer;
    const PathPositionHandleGraph& graph = *parts.graph;
    StrandWalks& walks = selection.held->walks;
    for (const StagedSite* site : top_level) {
        walks.entered[parts.sites->get_site_start(site->net)] = {site, false};
        walks.entered[graph.flip(parts.sites->get_site_end(site->net))] = {site, true};
    }
    unordered_map<handle_t, const StagedSite*> by_start;
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (site.placement.level == 0 && !parts.sites->is_edit(site.net)) {
            by_start.emplace(parts.sites->get_site_start(site.net), &site);
        }
        if (!site.dropped && site.placement.level == 0 && parts.sites->is_edit(site.net)
            && !site.alleles.walks.empty()
            && parts.phase_table->rendered(site.record_key) != nullptr) {
            for (const handle_t& node : site.alleles.walks.front()) {
                walks.edits_on[graph.get_id(node)].push_back(&site);
            }
        }
    });
    walks.cross = crossing_of(graph, *parts.sites, by_start);
    // Select the sites, and find their windows. A site's share and each strand's window do not
    // depend on another's, so they are found on threads: first each site's share, and then each
    // strand's window of each site selected, those of the sites whose shares took longest first,
    // since a site over many megabases takes a minute or more for each strand. The selected sites
    // are then taken in their order.
    vector<char> chosen(sites.size(), 0);
    unordered_map<const StagedSite*, size_t> run_of_site;
    unordered_set<const StagedSite*> run_members;
    for (size_t r = 0; r < repeats.size(); ++r) {
        for (const StagedSite* site : repeats[r].sites) {
            run_of_site.emplace(site, r);
        }
        run_members.insert(repeats[r].members.begin(), repeats[r].members.end());
    }
    vector<double> took(sites.size(), 0.0);
    vector<SiteShares> said(sites.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < sites.size(); ++i) {
        const auto started = std::chrono::steady_clock::now();
        said[i] = share_at(parts, splicer, *sites[i]);
        chosen[i] = said[i].share() >= min_share || run_members.contains(sites[i]);
        took[i] = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    }
    // Each site whose reads come near selecting it, with what they say.
    for (size_t i = 0; i < sites.size(); ++i) {
        const SiteShares& one = said[i];
        if (std::max({one.share(), one.indels[0], one.indels[1]}) < min_share / 2) {
            continue;
        }
        std::ostringstream line;
        line << std::fixed << std::setprecision(3) << "[vg call] assembly: site " << sites[i]->id
             << " reads " << one.reads[0] << "," << one.reads[1] << " large-indel share "
             << one.indels[0] << "," << one.indels[1] << " with departures " << one.shares[0]
             << "," << one.shares[1] << (chosen[i] ? ": selected" : ": not selected");
        cerr << line.str() << endl;
    }
    vector<pair<size_t, int>> strands;
    for (size_t i = 0; i < sites.size(); ++i) {
        if (chosen[i]) {
            strands.emplace_back(i, 0);
            strands.emplace_back(i, 1);
        }
    }
    std::ranges::stable_sort(strands, std::greater<>(),
                             [&](const pair<size_t, int>& one) { return took[one.first]; });
    vector<array<optional<Window>, 2>> site_windows(sites.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t k = 0; k < strands.size(); ++k) {
        const auto [i, strand] = strands[k];
        site_windows[i][strand] = window_of(parts, splicer, walks, *sites[i], strand);
    }
    vector<unordered_set<nid_t>> site_nodes(sites.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < sites.size(); ++i) {
        for (int strand = 0; strand < 2; ++strand) {
            if (site_windows[i][strand]) {
                site_nodes[i].insert(site_windows[i][strand]->nodes.begin(),
                                     site_windows[i][strand]->nodes.end());
            }
        }
    }
    vector<size_t> selected;
    vector<array<optional<Window>, 2>> windows;
    vector<unordered_set<nid_t>> window_nodes;
    for (size_t i = 0; i < sites.size(); ++i) {
        if (site_nodes[i].empty()) {
            continue;
        }
        selected.push_back(i);
        windows.push_back(std::move(site_windows[i]));
        window_nodes.push_back(std::move(site_nodes[i]));
    }
    counted.selected = selected.size();
    // The units, each named by its first site.
    vector<char> in_run(selected.size(), 0);
    vector<optional<size_t>> runs_of(selected.size());
    vector<char> keeps_ends(selected.size(), 0);
    vector<vector<pair<nid_t, nid_t>>> ranges_of(selected.size());
    for (size_t k = 0; k < selected.size(); ++k) {
        const auto run = run_of_site.find(sites[selected[k]]);
        if (run != run_of_site.end()) {
            in_run[k] = 1;
            runs_of[k] = run->second;
            keeps_ends[k] = !repeats[run->second].divergent;
        }
        ranges_of[k] = id_ranges(window_nodes[k]);
    }
    vector<size_t> unit_of = join_sites(runs_of, keeps_ends, ranges_of);
    std::function<size_t(size_t)> root = [&](size_t x) {
        return unit_of[x] == x ? x : unit_of[x] = root(unit_of[x]);
    };
    // Make the units of the selected sites `x` and `y` one, named by the lower of their roots.
    auto join = [&](size_t x, size_t y) {
        const size_t a = root(x);
        const size_t b = root(y);
        if (a != b) {
            unit_of[std::max(a, b)] = std::min(a, b);
        }
    };
    vector<size_t> pooled_sites;
    if (options.pool_near) {
        pooled_sites = pool_together(parts, sites, selected, windows, root, join, in_run);
    }
    vector<char> pooled(selected.size(), 0);
    for (const size_t k : pooled_sites) {
        pooled[root(k)] = 1;
    }
    map<size_t, Unit>& units = selection.held->units;
    unordered_map<const StagedSite*, size_t> top_index;
    for (size_t t = 0; t < top_level.size(); ++t) {
        top_index[top_level[t]] = t;
    }
    for (size_t k = 0; k < selected.size(); ++k) {
        Unit& unit = units[root(k)];
        unit.pooled = pooled[root(k)];
        unit.repeat = unit.repeat || in_run[k];
        unit.divergent = unit.divergent
                         || (in_run[k] && repeats[run_of_site.at(sites[selected[k]])].divergent);
        unit.members.push_back(selected[k]);
        unit.top_members.push_back(top_index.at(sites[selected[k]]));
        unit.windows.push_back(std::move(windows[k]));
    }
    counted.units = units.size();
    index_chains(parts, top_level, *selection.held);
    find_spans(parts, splicer, *selection.held);
    if (!options.pool_near) {
        find_pools(parts, sites, *selection.held);
    }
    return selection;
}

vector<RepeatRun> AssemblyProposer::repeat_runs(
        const Parts& parts, const AlleleSplicer& splicer,
        const vector<StagedSite*>& top_level) const {
    const RepeatUnitOptions& rule = options.repeat_units;
    const PathPositionHandleGraph& graph = *parts.graph;
    auto for_each_walk = [&](const StagedSite& site, const function<void(const Traversal&)>& visit) {
        for (int strand = 0; strand < 2; ++strand) {
            Traversal walk;
            StepSequences steps;
            if (splicer.strand_walk(site, strand, walk, steps) && walk.size() >= 2) {
                visit(walk);
            }
        }
    };
    // The next site of each site's chain, across the junction between them and any site with no
    // call that the strands are written across.
    unordered_map<handle_t, size_t> starts;
    for (size_t t = 0; t < top_level.size(); ++t) {
        starts[parts.sites->get_site_start(top_level[t]->net)] = t;
    }
    unordered_set<handle_t> uncalled;
    unordered_map<handle_t, const StagedSite*> uncalled_sites;
    parts.staged_sites->for_each([&](const StagedSite& site) {
        if (site.placement.level == 0 && !parts.sites->is_edit(site.net)) {
            const handle_t start = parts.sites->get_site_start(site.net);
            if (!starts.contains(start)) {
                uncalled.insert(start);
                uncalled_sites.emplace(start, &site);
            }
        }
    });
    const CrossUncalled cross = crossing_of(graph, *parts.sites, uncalled_sites);
    auto step_from = [&](size_t t) {
        return next_on_chain(graph, parts.sites->get_site_end(top_level[t]->net), t, starts,
                             uncalled, flank_bases, cross);
    };
    // The bases of each site's called walks, the mean of the strands', without its end bound, and
    // whether a strand has a walk across it; and with them those of the junction after it, without
    // the next site's start bound, so that each base of the strands is counted once.
    vector<double> lengths(top_level.size(), 0.0);
    vector<char> walked(top_level.size(), 0);
    vector<size_t> next(top_level.size(), SIZE_MAX);
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t t = 0; t < top_level.size(); ++t) {
        size_t walks = 0;
        for_each_walk(*top_level[t], [&](const Traversal& walk) {
            ++walks;
            for (size_t i = 0; i + 1 < walk.size(); ++i) {
                lengths[t] += (double)graph.get_length(walk[i]);
            }
        });
        lengths[t] /= (double)std::max<size_t>(walks, 1);
        walked[t] = walks > 0;
        const ChainStep step = step_from(t);
        if (step.next) {
            next[t] = *step.next;
            for (size_t i = 0; i + 1 < step.junction.size(); ++i) {
                lengths[t] += (double)graph.get_length(step.junction[i]);
            }
        }
    }
    vector<char> followed(top_level.size(), 0);
    for (const size_t t : next) {
        if (t != SIZE_MAX) {
            followed[t] = 1;
        }
    }
    // Each chain's sites in blocks of `block_bases` bases or a little more, or of one long site.
    constexpr double block_bases = 10'000;
    // The nodes whose reads are fetched at once have about this many bases.
    constexpr double fetch_bases = 1'000'000;
    struct Chain {
        vector<size_t> sites;
        /// The place in `sites` where each block starts, and the end.
        vector<size_t> starts;
        vector<ChainBlock> blocks;
        /// The same blocks, as the reads that differ from the graph are counted.
        vector<DivergentBlock> divergent;
    };
    vector<Chain> chains;
    for (size_t t = 0; t < top_level.size(); ++t) {
        if (followed[t]) {
            continue;
        }
        Chain chain;
        double bases = 0.0;
        for (size_t at = t; at != SIZE_MAX; at = next[at]) {
            bases += lengths[at];
            chain.sites.push_back(at);
        }
        if (bases < 2 * rule.window) {
            continue;
        }
        for (size_t s = 0; s < chain.sites.size(); ++s) {
            const double length = lengths[chain.sites[s]];
            if (chain.blocks.empty() || chain.blocks.back().length >= block_bases
                || (length >= block_bases && chain.blocks.back().length > 0.0)) {
                chain.starts.push_back(s);
                chain.blocks.emplace_back();
            }
            chain.blocks.back().length += length;
        }
        chain.starts.push_back(chain.sites.size());
        for (const ChainBlock& block : chain.blocks) {
            chain.divergent.push_back({.length = block.length});
        }
        chains.push_back(std::move(chain));
    }
    // The block of each node of the called walks and junctions of the blocks `from` to before `to`:
    // the first it is in.
    auto nodes_of = [&](const Chain& chain, size_t from, size_t to) {
        unordered_map<nid_t, size_t> block_of;
        for (size_t b = from; b < to; ++b) {
            for (size_t s = chain.starts[b]; s < chain.starts[b + 1]; ++s) {
                for_each_walk(*top_level[chain.sites[s]], [&](const Traversal& walk) {
                    for (size_t i = 0; i + 1 < walk.size(); ++i) {
                        block_of.emplace(graph.get_id(walk[i]), b);
                    }
                });
                if (next[chain.sites[s]] != SIZE_MAX) {
                    const ChainStep step = step_from(chain.sites[s]);
                    for (size_t i = 0; i + 1 < step.junction.size(); ++i) {
                        block_of.emplace(graph.get_id(step.junction[i]), b);
                    }
                }
            }
        }
        return block_of;
    };
    auto ranges_of = [](const unordered_map<nid_t, size_t>& block_of) {
        unordered_set<nid_t> ids;
        for (const auto& [id, block] : block_of) {
            ids.insert(id);
        }
        return id_ranges(ids);
    };
    // Every primary record's bases on each block, those below the mapping quality floor too, which a
    // repeat's reads often are; and which stretch of each read is on each block by a primary record
    // of uncertain placement, and by a secondary one.
    vector<vector<ReadOnBlock>> parts_of(chains.size());
    vector<std::tuple<size_t, size_t, size_t>> fetches;
    for (size_t c = 0; c < chains.size(); ++c) {
        const vector<ChainBlock>& blocks = chains[c].blocks;
        for (size_t from = 0; from < blocks.size();) {
            size_t to = from;
            for (double bases = 0.0; to < blocks.size() && bases < fetch_bases; ++to) {
                bases += blocks[to].length;
            }
            fetches.emplace_back(c, from, to);
            from = to;
        }
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t f = 0; f < fetches.size(); ++f) {
        const auto [c, from, to] = fetches[f];
        const unordered_map<nid_t, size_t> block_of = nodes_of(chains[c], from, to);
        const vector<pair<nid_t, nid_t>> ranges = ranges_of(block_of);
        vector<ChainBlock>& blocks = chains[c].blocks;
        vector<ReadOnBlock> found;
        auto count = [&](const Alignment& aln, bool secondary) {
            const bool uncertain = !secondary && aln.mapping_quality() < rule.certain_mapq;
            // The record's part on each block, the last one it was on first.
            const size_t first = found.size();
            // A primary record's aligned bases on each block, and how many are substitutions.
            struct Compared {
                size_t block;
                size_t aligned = 0;
                size_t substituted = 0;
            };
            vector<Compared> compared;
            size_t at = 0;
            for (const Mapping& mapping : aln.path().mapping()) {
                const size_t from = at;
                at += mapping_to_length(mapping);
                const auto on = block_of.find(mapping.position().node_id());
                if (on == block_of.end()) {
                    continue;
                }
                if (!secondary && options.divergent_units.share > 0.0) {
                    auto one = std::ranges::find(compared, on->second, &Compared::block);
                    if (one == compared.end()) {
                        one = compared.insert(compared.end(), Compared{on->second});
                    }
                    for (const Edit& edit : mapping.edit()) {
                        if (edit.from_length() == edit.to_length()) {
                            one->aligned += edit.from_length();
                            one->substituted += edit.sequence().empty() ? 0 : edit.from_length();
                        }
                    }
                }
                if (!secondary) {
                    const double bases = (double)mapping_from_length(mapping);
                    blocks[on->second].primary += bases;
                    blocks[on->second].uncertain += uncertain ? bases : 0.0;
                }
                if (!secondary && !uncertain) {
                    continue;
                }
                const auto part = std::find_if(found.begin() + first, found.end(), [&](const auto& one) {
                    return one.block == on->second;
                });
                if (part == found.end()) {
                    found.push_back(ReadOnBlock{std::hash<string>()(aln.name()), on->second, from, at,
                                                secondary});
                } else {
                    part->to = at;
                }
            }
            if (!compared.empty()) {
                const double expected = expected_error(aln.quality());
                for (const Compared& one : compared) {
                    judge_read(chains[c].divergent[one.block], one.aligned, one.substituted, expected,
                               options.divergent_units);
                }
            }
        };
        auto primary = [&](const SiteRead& read) { count(*read.aln, false); };
        parts.read_source->for_each_read_uncounted(ranges, primary);
        parts.read_source->for_each_read_below_floor(ranges, primary);
        parts.read_source->for_each_secondary(ranges, [&](const Alignment& aln) { count(aln, true); });
#pragma omp critical (repeat_runs)
        parts_of[c].insert(parts_of[c].end(), found.begin(), found.end());
    }
    vector<RepeatRun> found;
    for (size_t c = 0; c < chains.size(); ++c) {
        const Chain& chain = chains[c];
        const BlockLinks links = block_links(std::move(parts_of[c]), chain.blocks.size());
        vector<std::tuple<size_t, size_t, bool>> units;
        const vector<pair<size_t, size_t>> of_repeats = repeat_units(chain.blocks, links, rule);
        for (const auto& [first, last] : of_repeats) {
            units.emplace_back(first, last, false);
        }
        for (const auto& [first, last] :
             apart_from(divergent_units(chain.divergent, options.divergent_units), of_repeats)) {
            units.emplace_back(first, last, true);
        }
        for (const auto& [first, last, divergent] : units) {
            // The first and the last site that a strand crosses, and between them each site that
            // the next one is more than half a flank of bases after the one taken before it.
            RepeatRun run;
            run.divergent = divergent;
            vector<StagedSite*>& members = run.members;
            double bases = 0.0;
            size_t before = SIZE_MAX;
            double since = 0.0;
            for (size_t s = chain.starts[first]; s < chain.starts[last + 1]; ++s) {
                const size_t t = chain.sites[s];
                run.sites.insert(top_level[t]);
                bases += lengths[t];
                if (!walked[t]) {
                    since += lengths[t];
                    continue;
                }
                if (before == SIZE_MAX) {
                    members.push_back(top_level[t]);
                    since = lengths[t];
                } else {
                    if (since > (double)flank_bases / 2 && members.back() != top_level[before]) {
                        members.push_back(top_level[before]);
                        since = lengths[before];
                    }
                    since += lengths[t];
                }
                before = t;
            }
            if (before == SIZE_MAX) {
                continue;
            }
            if (members.back() != top_level[before]) {
                members.push_back(top_level[before]);
            }
            std::ostringstream line;
            line << "[vg call] assembly: " << (divergent ? "divergent" : "repeat") << " unit "
                 << members.front()->id << ".." << members.back()->id << " bases " << (size_t)bases;
            if (divergent) {
                line << std::fixed << std::setprecision(2) << "; share of divergent reads and bases by block";
                for (size_t b = first; b <= last; ++b) {
                    line << ' ' << chain.divergent[b].share() << '/' << (size_t)chain.divergent[b].length;
                }
            }
            cerr << line.str() << endl;
            found.push_back(std::move(run));
        }
    }
    return found;
}

void AssemblyProposer::index_chains(const Parts& parts, const vector<StagedSite*>& top_level,
                                    Selected& selected) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    selected.top_level = top_level;
    for (size_t t = 0; t < top_level.size(); ++t) {
        selected.starts_of.push_back(parts.sites->get_site_start(top_level[t]->net));
        selected.ends_of.push_back(parts.sites->get_site_end(top_level[t]->net));
        selected.starts[selected.starts_of.back()] = t;
        selected.flipped_ends[graph.flip(selected.ends_of.back())] = t;
    }
    parts.staged_sites->for_each([&](StagedSite& site) {
        if (parts.sites->is_edit(site.net)) {
            if (!site.dropped && !site.alleles.walks.empty()) {
                for (const handle_t& node : site.alleles.walks.front()) {
                    selected.edits_on[graph.get_id(node)].push_back(&site);
                }
            }
        } else if (site.placement.level == 0) {
            const handle_t start = parts.sites->get_site_start(site.net);
            if (!selected.starts.contains(start)) {
                selected.uncalled.insert(start);
                selected.uncalled_sites.emplace(start, &site);
            }
        }
    });
    for (const auto& [first, unit] : selected.units) {
        for (const size_t t : unit.top_members) {
            for (const handle_t& bound : {selected.starts_of[t], selected.ends_of[t]}) {
                selected.selected_bounds[graph.get_id(bound)].push_back(t);
            }
        }
    }
}

optional<SiteRun> run_of(const HandleGraph& graph, const PhaseTable& phases,
                         const vector<StagedSite*>& top_level, const vector<handle_t>& ends,
                         const unordered_map<handle_t, size_t>& starts,
                         const unordered_set<handle_t>& uncalled, const vector<size_t>& selected,
                         const unordered_set<nid_t>& window, size_t max_bases,
                         const unordered_set<size_t>& claimed, SpanRefusal& refusal,
                         const CrossUncalled& cross) {
    optional<SiteRun> run = chain_run(graph, ends, starts, uncalled, selected, window, max_bases,
                                      refusal, cross);
    if (!run) {
        return std::nullopt;
    }
    if (std::ranges::any_of(run->members, [&](size_t t) { return claimed.contains(t); })) {
        refusal = SpanRefusal::claimed;
        return std::nullopt;
    }
    bool alike = placed_alike(top_level, *run);
    for (size_t m = 1; alike && m < run->members.size(); ++m) {
        alike = same_phase(phases, *top_level[run->members[m - 1]], *top_level[run->members[m]]);
    }
    if (!alike) {
        refusal = SpanRefusal::phase;
        return std::nullopt;
    }
    return run;
}

array<vector<BoundCandidate>, 2> bound_candidates(
        const HandleGraph& graph, const vector<handle_t>& starts_of, const vector<handle_t>& ends_of,
        const unordered_map<handle_t, size_t>& starts,
        const unordered_map<handle_t, size_t>& flipped_ends, size_t head, size_t tail,
        size_t max_bases, const function<bool(const handle_t&)>& stops,
        const function<optional<ScaffoldBoundPair>(int, const handle_t&)>& position,
        size_t& stopped, bool pass_over) {
    array<vector<BoundCandidate>, 2> found;
    for (int side = 0; side < 2; ++side) {
        // After the run the chain is read forwards, from end bound to start bound; before it,
        // backwards, from start bound to end bound.
        const unordered_map<handle_t, size_t>& next_of = side == 1 ? starts : flipped_ends;
        size_t at = side == 1 ? tail : head;
        // The bases of the junctions since the last place, which no strand's guide has fewer of.
        size_t passed = 0;
        for (size_t hops = 0; hops < starts_of.size() && passed <= max_bases; ++hops) {
            const handle_t from = side == 1 ? ends_of[at] : graph.flip(starts_of[at]);
            vector<handle_t> nodes;
            size_t bases = 0;
            size_t next = at;
            const bool reached = walk_to_next_site(
                graph, from, max_bases,
                [&](const handle_t& node) {
                    const auto found_site = next_of.find(node);
                    if (found_site == next_of.end() || found_site->second == at) {
                        return false;
                    }
                    next = found_site->second;
                    return true;
                },
                nodes, bases);
            if (!reached) {
                break;
            }
            const handle_t bound = side == 1 ? ends_of[next] : starts_of[next];
            if (stops(bound)) {
                ++stopped;
                break;
            }
            const optional<ScaffoldBoundPair> pair = position(side, bound);
            if (!pair && !pass_over) {
                break;
            }
            passed = pair ? 0 : passed + bases;
            if (pair) {
                found[side].push_back(BoundCandidate{next, *pair});
            }
            at = next;
        }
    }
    return found;
}

void AssemblyProposer::find_spans(const Parts& parts, const AlleleSplicer& splicer,
                                  Selected& selected) {
    if (std::ranges::none_of(selected.units, [](const auto& unit) {
            return unit.second.members.size() > 1 || unit.second.repeat;
        })) {
        return;
    }
    const PathPositionHandleGraph& graph = *parts.graph;
    // Each unit of several sites is walked on its own thread, as nothing it reads changes, the
    // biggest windows first, since a run over many megabases takes the longest; why each one is
    // refused is counted afterwards, in the order of the units.
    vector<Unit*> several;
    for (auto& [first, unit] : selected.units) {
        if ((unit.members.size() > 1 || unit.repeat) && !unit.pooled) {
            several.push_back(&unit);
        }
    }
    vector<size_t> window_size(several.size(), 0);
    for (size_t s = 0; s < several.size(); ++s) {
        for (const array<optional<Window>, 2>& both : several[s]->windows) {
            for (const optional<Window>& strand : both) {
                window_size[s] += strand ? strand->nodes.size() : 0;
            }
        }
    }
    vector<size_t> walk_order(several.size());
    std::iota(walk_order.begin(), walk_order.end(), 0);
    std::ranges::stable_sort(walk_order, std::greater<>(),
                             [&](size_t s) { return window_size[s]; });
    vector<optional<SpanRefusal>> refused(several.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t w = 0; w < walk_order.size(); ++w) {
        const size_t s = walk_order[w];
        Unit& unit = *several[s];
        auto refuse = [&](SpanRefusal why) { refused[s] = why; };
        unordered_set<nid_t> window;
        for (const array<optional<Window>, 2>& both : unit.windows) {
            for (const optional<Window>& strand : both) {
                if (strand) {
                    window.insert(strand->nodes.begin(), strand->nodes.end());
                }
            }
        }
        SpanRefusal why = SpanRefusal::chain;
        const optional<SiteRun> run =
            run_of(graph, *parts.phase_table, selected.top_level, selected.ends_of,
                   selected.starts, selected.uncalled, unit.top_members, window, flank_bases, {},
                   why, crossing_of(graph, *parts.sites, selected.uncalled_sites));
        if (!run) {
            refuse(why);
            continue;
        }
        auto position = [&](size_t t) {
            return (size_t)(std::ranges::find(unit.top_members, t) - unit.top_members.begin());
        };
        vector<const array<optional<Window>, 2>*> windows;
        for (const array<optional<Window>, 2>& both : unit.windows) {
            windows.push_back(&both);
        }
        unique_ptr<Span> span = make_span(parts, splicer, selected, *run,
                                          unit.windows[position(run->members.front())],
                                          unit.windows[position(run->members.back())], windows);
        if (!span) {
            refuse(SpanRefusal::walk);
            continue;
        }
        unit.span = std::move(span);
    }
    counted.several += several.size();
    for (const optional<SpanRefusal>& why : refused) {
        if (why) {
            ++counted.apart[(size_t)*why];
        }
    }
}

unique_ptr<AssemblyProposer::Span> AssemblyProposer::make_span(
        const Parts& parts, const AlleleSplicer& splicer, const Selected& selected,
        const SiteRun& run, const array<optional<Window>, 2>& head_windows,
        const array<optional<Window>, 2>& tail_windows,
        const vector<const array<optional<Window>, 2>*>& windows) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    auto span = std::make_unique<Span>();
    span->run = run;
    for (const size_t t : run.members) {
        span->sites.push_back(selected.top_level[t]);
    }
    const StagedSite& head = *span->sites.front();
    const StagedSite& tail = *span->sites.back();
    bool walked = graph.has_path(head.reference.path_name);
    for (int strand = 0; strand < 2 && walked; ++strand) {
        const size_t crossing = std::ranges::count_if(windows, [&](const auto* both) {
            return (*both)[strand].has_value();
        });
        if (crossing == 0) {
            continue;
        }
        walked = crossing == windows.size();
        // The strand's walk across the run: its walk across each site, with the junctions.
        Traversal expected;
        for (size_t m = 0; walked && m < run.members.size(); ++m) {
            Traversal walk;
            StepSequences steps;
            walked = splicer.strand_walk(*span->sites[m], strand, walk, steps)
                     && walk.size() >= 2;
            if (m > 0) {
                expected.insert(expected.end(), run.junctions[m - 1].begin() + 1,
                                run.junctions[m - 1].end());
            }
            expected.insert(expected.end(), walk.begin() + (m > 0 ? 1 : 0), walk.end());
        }
        if (!walked) {
            break;
        }
        // The window across the run: the first site's, its walk followed to the last site's
        // end bound with the strand's bases, and the last site's flank after it.
        Window across = *head_windows[strand];
        walked = across.walk.size() <= expected.size()
                 && std::equal(across.walk.begin(), across.walk.end(), expected.begin());
        size_t next = across.walk.size();
        // The bases of the steps between the run's bounds, so far: all but the first.
        int64_t spelled = 0;
        for (size_t i = 1; i < across.steps.size(); ++i) {
            spelled += (int64_t)across.steps[i].size();
        }
        UncalledNotes notes(selected.walks.cross, [&]() { return spelled; });
        walk_on(graph, splicer, selected.walks.entered, selected.walks.edits_on, across.walk.back(), strand,
                &head, [&](handle_t node, const string& bases) {
                    if (!walked || next >= expected.size() || node != expected[next]) {
                        walked = false;
                        return false;
                    }
                    notes.at(node);
                    across.walk.push_back(node);
                    across.steps.push_back(bases);
                    spelled += (int64_t)bases.size();
                    return ++next < expected.size();
                }, nullptr, [&](const handle_t& node) { return notes.enter(node); });
        walked = walked && next == expected.size();
        if (!walked) {
            break;
        }
        const Window& last = *tail_windows[strand];
        across.after = last.after;
        across.end_bound = last.end_bound;
        across.guide_after = last.guide_after;
        across.path_ends = last.path_ends;
        across.end_starts = last.end_starts;
        across.uncalled = std::move(notes.found);
        across.uncalled_after = last.uncalled_after;
        // Its nodes are those of every site's window and of the walk, each once.
        unordered_set<nid_t> seen;
        vector<nid_t> nodes;
        vector<nid_t> near;
        auto add = [&](vector<nid_t>& into, nid_t id) {
            if (seen.insert(id).second) {
                into.push_back(id);
            }
        };
        for (const array<optional<Window>, 2>* both : windows) {
            for (const nid_t id : (*both)[strand]->nodes) {
                add(nodes, id);
            }
        }
        for (const handle_t& node : across.walk) {
            add(nodes, graph.get_id(node));
        }
        // A read of a site with no call may be on any walk of it.
        for (const nid_t id : run.crossed_nodes) {
            add(nodes, id);
        }
        seen.clear();
        for (const array<optional<Window>, 2>* both : windows) {
            for (const nid_t id : (*both)[strand]->near) {
                add(near, id);
            }
        }
        for (const handle_t& node : across.walk) {
            add(near, graph.get_id(node));
        }
        for (const nid_t id : run.crossed_nodes) {
            add(near, id);
        }
        across.nodes = std::move(nodes);
        across.near = std::move(near);
        span->windows[strand] = std::move(across);
    }
    if (!walked || (!span->windows[0] && !span->windows[1])) {
        return nullptr;
    }
    // The reference allele of the run's site, by which its records are placed, has what the reference path
    // has between the members, which need not be how the strands are taken across a site with no call.
    if (!run.crossed.empty()) {
        const path_handle_t path = graph.get_path_handle(head.reference.path_name);
        size_t bases[2] = {0, 0};
        for (const vector<handle_t>& junction : run.junctions) {
            optional<vector<handle_t>> on_path = path_between(graph, path, junction.front(), junction.back(),
                                                               flank_bases);
            if (!on_path) {
                return nullptr;
            }
            for (const handle_t& node : junction) {
                bases[0] += graph.get_length(node);
            }
            for (const handle_t& node : *on_path) {
                bases[1] += graph.get_length(node);
            }
            span->run.reference_junctions.push_back(std::move(*on_path));
        }
        if (options.report) {
            std::ostringstream line;
            line << "[vg call] assembly: run " << head.id << ".." << tail.id << " crosses " << run.crossed.size()
                 << " sites with no call: " << bases[0] << " bases between its members on the strands, "
                 << bases[1] << " on the reference\n";
#pragma omp critical(cerr)
            cerr << line.str();
        }
    }
    // A change called at an edit site between two sites is in the strands' bases across the
    // run where the site has a phase, which says which strand carries it. One with no phase
    // does not keep the sites apart: it is counted, and removed with the run.
    edits_between(graph, *parts.phase_table, selected.edits_on, span->run, span->edits_between,
                  &span->unphased_edits);
    // The sites with no call that the junctions cross are removed with the run too.
    span->edits_between.insert(span->edits_between.end(), run.crossed.begin(), run.crossed.end());
    span->label = head.id + ".." + tail.id;
    return span;
}

}

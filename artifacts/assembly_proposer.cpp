#include "assembly_proposer.hpp"
#include "assembly_crew.hpp"
#include "assembly_proposer_internal.hpp"
#include "allele_placement.hpp"
#include "allele_realign.hpp"
#include "external_program.hpp"
#include "output_file.hpp"
#include "read_strands.hpp"
#include "repeat_content.hpp"
#include "stage_timer.hpp"
#include "unit_tails.hpp"
#include "region_marks.hpp"
#include "site_read_source.hpp"
#include "site_run.hpp"
#include "string_aligner.hpp"
#include "walk_alignment.hpp"
#include "../src/snarls.hpp"
#include "../src/statistics.hpp"
#include "../src/utility.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <ostream>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <typeinfo>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

vector<PhaseBreak> shared_stretches(const array<vector<ScaffoldInterval>, 2>& provenance) {
    // The name of a contig ends with the way round that it is taken.
    auto same = [](const ScaffoldInterval& a, const ScaffoldInterval& b) {
        return a.from_contig && b.from_contig
               && string_view(a.source).substr(0, a.source.size() - 1)
                      == string_view(b.source).substr(0, b.source.size() - 1)
               && (a.source != b.source || (a.source_from < b.source_to && b.source_from < a.source_to));
    };
    vector<PhaseBreak> shared;
    for (const ScaffoldInterval& a : provenance[0]) {
        for (const ScaffoldInterval& b : provenance[1]) {
            if (!same(a, b)) {
                continue;
            }
            // One after another on both is one stretch.
            if (!shared.empty() && shared.back().stretch[0].second == a.from && shared.back().stretch[1].second == b.from) {
                shared.back().stretch[0].second = a.to;
                shared.back().stretch[1].second = b.to;
            } else {
                shared.push_back(PhaseBreak{.stretch = {pair(a.from, a.to), pair(b.from, b.to)}, .cut = {0, 0}});
            }
        }
    }
    return shared;
}

vector<PhaseBreak> open_crossings(const array<vector<ScaffoldInterval>, 2>& provenance) {
    vector<PhaseBreak> crossings;
    // The overlap is before the unitig that is gone on to, whose bases from its end on are the allele's.
    auto overlap = [](const ScaffoldInterval& next) {
        return pair(next.from - std::min(next.from, (size_t)std::max<int64_t>(next.source_from, 0)), next.from);
    };
    for (const ScaffoldInterval& a : provenance[0]) {
        const auto b = std::ranges::find(provenance[1], a.crossing, &ScaffoldInterval::crossing);
        if (a.crossing > 0 && b != provenance[1].end()) {
            crossings.push_back(PhaseBreak{.stretch = {overlap(a), overlap(*b)}, .cut = {0, 0}});
        }
    }
    return crossings;
}

/// Return the words for the report on where the phase set of a site ends within it, and why. `shared` is
/// how many stretches of unitigs both its alleles take, where they are paths, and `fit` what the reads say
/// of them.
static string ended_text(const PairBreaks& breaks, const optional<size_t>& shared, const PairFit& fit) {
    std::ostringstream text;
    text << ": phase set ended at " << breaks.breaks.size() << " places: ";
    if (shared) {
        text << *shared << " stretches both strands take; " << fit.unlinked_crossings
             << " places where they could change unitigs not linked by reads; start "
             << (fit.unlinked_ends[0] ? "not linked by reads" : "linked") << "; end "
             << (fit.unlinked_ends[1] ? "not linked by reads" : "linked");
    } else {
        text << "no reads link across, alleles not paths";
    }
    text << "; at";
    for (const PhaseBreak& at : breaks.breaks) {
        text << ' ' << at.stretch[0].first << '-' << at.stretch[0].second << ','
             << at.stretch[1].first << '-' << at.stretch[1].second;
    }
    return text.str();
}

size_t write_reads(const string& directory, const map<string, TakenRead>& reads,
                          const vector<string>& names) {
    const bool qualities = std::ranges::all_of(names, [&](const string& name) {
        return reads.at(name).quality.size() == reads.at(name).sequence.size();
    });
    const string reads_path = directory + (qualities ? "/reads.fq" : "/reads.fa");
    ofstream out = open_output_file(reads_path);
    size_t bases = 0;
    for (const string& name : names) {
        const TakenRead& read = reads.at(name);
        write_read(out, name, read.sequence, read.quality, qualities);
        bases += read.sequence.size();
    }
    close_output_file(out, reads_path);
    return bases;
}

/// Return a source of the reads that `write_reads` wrote to `directory`.
static ReadSource written_reads(const string& directory) {
    const string fastq = directory + "/reads.fq";
    return reads_of_file(std::filesystem::exists(fastq) ? fastq : directory + "/reads.fa");
}

UnitPathOptions path_options(const AssemblyOptions& options, const string& directory) {
    return {.telomere = options.telomere,
            .joining_reads = options.read_joins ? written_reads(directory) : ReadSource()};
}

/// Return the lines, each after `about`, that say what the reads say of the overlaps `unlinked`: first how
/// many there are, and then each that they can say something of.
static string overlap_lines(const vector<UnlinkedOverlap>& unlinked, const string& about) {
    if (unlinked.empty()) {
        return "";
    }
    std::ostringstream lines;
    size_t vouched = 0, tested = 0;
    for (const UnlinkedOverlap& overlap : unlinked) {
        vouched += overlap.reads.vouched();
        tested += overlap.reads.tested;
    }
    lines << about << ": overlaps of ends without links " << unlinked.size() << ", reads can tell of "
          << tested << ", taken " << vouched << endl;
    for (const UnlinkedOverlap& overlap : unlinked) {
        lines << about << ": overlap " << overlap.from << ' ' << overlap.to << ' ' << overlap.bases
              << " bases, differences at its ends " << overlap.differences << ", reads across "
              << overlap.reads.across << ", other ways " << overlap.reads.other_after << " after, "
              << overlap.reads.other_before << " before: "
              << (overlap.reads.vouched() ? "taken" : overlap.reads.tested ? "undecided" : "undecided, untested")
              << endl;
    }
    return lines.str();
}

/// Return `graph` without the tails of its unitigs that keep two from being joined (`without_tails`), with
/// what was looked at, and the time it took by the clock, written to `report`, each line after `about`. Return
/// nothing where that fails, which `failures` counts.
static optional<TailGraphs> tails_left_off(const UnitigGraph& graph, const PathAligner& align,
                                           const string& directory, const UnitPathOptions& how, bool hifi,
                                           const string& about, ostream& report,
                                           std::atomic<size_t>& failures) {
    const auto start = std::chrono::steady_clock::now();
    optional<TailGraphs> without;
    try {
        WithoutTails found = without_tails(graph, align, minimap2_read_aligner(directory, omp_get_max_threads(), hifi),
                                           how);
        report << tail_lines(found, about);
        without = std::move(found);
    } catch (const std::exception& error) {
        report << about << ": its tails are not looked at: " << reason_of(error) << endl;
        ++failures;
    }
    if (how.joining_reads) {
        std::ostringstream line;
        line << std::fixed << std::setprecision(1) << about << ": tails looked at in "
             << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << " s" << endl;
        report << line.str();
    }
    return without;
}

/// Mark on `paths`, those through `graph` with the joins `best` of `sets`, where the strands could go on the other
/// way round with those of a set `near` it, as good but for the score, and say so in `report`, after `about`. No set
/// has both ways, as two joins at one end are never made together.
static void mark_near_sets(UnitPaths& paths, const UnitigGraph& graph, const vector<TailJoins>& sets, size_t best,
                           const vector<size_t>& near, const string& about, ostream& report) {
    if (near.empty()) {
        return;
    }
    auto crossings = [&]() {
        size_t marked = 0;
        for (const ScaffoldInterval& stretch : paths.alleles[0]->provenance) {
            marked += stretch.crossing > 0;
        }
        return marked;
    };
    vector<UnitigLink> ways = graph.links;
    for (const size_t set : near) {
        for (const UnitigGraph::TailJoin& join : sets[set].joins) {
            ways.push_back(join.link);
        }
    }
    for (const UnitigGraph::TailJoin& join : sets[best].joins) {
        ways.push_back(join.link);
    }
    const size_t before = crossings();
    for (optional<ScaffoldedAllele>& allele : paths.alleles) {
        for (ScaffoldInterval& stretch : allele->provenance) {
            stretch.crossing = 0;
        }
        // Another set's allele could be this strand's.
        allele->one_piece = false;
    }
    mark_crossings(paths.alleles, ways);
    report << about << ": only the score tells the open joins that are taken from " << near.size()
           << " other sets, so the strands could change unitigs at " << crossings() << " places in place of " << before << endl;
}

unordered_set<nid_t> unit_read_nodes(const HandleGraph& graph,
                                     const vector<pair<handle_t, handle_t>>& site_bounds,
                                     unordered_set<nid_t> window) {
    for (const auto& [start, end] : site_bounds) {
        const unordered_set<nid_t> inside = site_contents(graph, start, end, true).first;
        window.insert(inside.begin(), inside.end());
    }
    return window;
}

bool has_large_change(const Placement& placed) {
    return std::ranges::any_of(placed.runs, [](const AlignmentRun& run) {
        return (run.op == AlignmentOp::Insertion || run.op == AlignmentOp::Deletion)
               && run.length >= LARGE_INDEL_MIN_LENGTH;
    });
}

array<bool, 2> strands_to_propose(const array<optional<Placement>, 2>& placed,
                                  const array<bool, 2>& differs, bool any_change) {
    const bool large = any_change || std::ranges::any_of(placed, [](const optional<Placement>& strand) {
        return strand && has_large_change(*strand);
    });
    array<bool, 2> proposed{false, false};
    for (size_t strand = 0; strand < 2; ++strand) {
        proposed[strand] = large && placed[strand] && differs[strand];
    }
    return proposed;
}

vector<SiteProposals> AssemblyProposer::propose(const Parts& parts,
                                                const vector<StagedSite*>& sites,
                                                Selection&& selection,
                                                const function<void(SiteProposals&)>& build) {
    vector<SiteProposals> proposed;
    if (!selection.held) {
        return proposed;
    }
    // Each unit's reads are written, assembled, and then its alleles are cut, placed and aligned,
    // as many units at once as the threads allow, each job when and on the threads the dispatcher
    // says.
    vector<vector<Unit*>> units;
    // The units of a pool take the place of its first.
    unordered_map<size_t, const vector<size_t>*> pool_of;
    for (const vector<size_t>& pool : selection.held->pools) {
        for (const size_t first : pool) {
            pool_of.emplace(first, &pool);
        }
    }
    for (auto& [first, unit] : selection.held->units) {
        const auto pool = pool_of.find(first);
        if (pool == pool_of.end()) {
            units.push_back({&unit});
        } else if (pool->second->front() == first) {
            units.emplace_back();
            for (const size_t one : *pool->second) {
                units.back().push_back(&selection.held->units.at(one));
            }
        }
    }
    // With no unit, no assembly takes a genome size, so the staged sites are not walked and no
    // depth is reported.
    const AssemblyCoverage chosen = units.empty() ? AssemblyCoverage{} : chosen_coverage(parts);
    vector<WindowFootprint> footprints(units.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t u = 0; u < units.size(); ++u) {
        for (const Unit* unit : units[u]) {
            const WindowFootprint one = footprint(parts, *sites[unit->members.front()], *unit);
            footprints[u].window_bases += one.window_bases;
            footprints[u].span_bases += one.span_bases;
            footprints[u].repeats.repeated += one.repeats.repeated;
            footprints[u].repeats.high_copy += one.repeats.high_copy;
        }
    }
    const int threads = std::max(omp_get_max_threads(), assembler_threads);
    AssemblyJobDispatcher dispatcher(
        footprints, options.assembler->datasheet(),
        AssemblyJobDispatcher::Limits{.threads = threads, .least = assembler_threads,
                                      .finish_most = finish_threads, .writers = preparing_threads},
        [this, &units](size_t unit, int assembly) {
            return options.assembler->well_under_way(units[unit].front()->assemblies[assembly].directory);
        });
    Crew crew(*this, parts, sites, *selection.held, build, units, std::move(dispatcher),
              chosen.coverage);
    // A worker runs one job at a time: as many as there are of the largest number of assemblies
    // and finishes the threads can hold at once, and of the units' reads written at once.
    crew.run(std::max<size_t>(1, std::min<size_t>(3 * units.size(),
                                                  (size_t)(threads / assembler_threads
                                                           + preparing_threads))));
    crew.take_results(proposed, counted);
    counted.programs_failed = failures;
    std::ranges::sort(proposed, {}, [](const SiteProposals& run) { return run.run.members.front(); });
    return proposed;
}

array<bool, 2> read_sets_of(const optional<pair<int, size_t>>& strand, size_t phase_set,
                            const array<bool, 2>& has) {
    array<bool, 2> sets = has;
    if (strand && phase_set != NO_PHASE_SET && strand->second == phase_set && has[0] && has[1]) {
        sets[1 - strand->first] = false;
    }
    return sets;
}

bool assembled_apart(bool per_strand, size_t phase_set, const array<bool, 2>& has) {
    return per_strand && !(phase_set == NO_PHASE_SET && has[0] && has[1]);
}

string file_safe(const string& name) {
    string safe = name;
    for (char& c : safe) {
        if (!std::isalnum((unsigned char)c) && c != '.' && c != '-') {
            c = '_';
        }
    }
    return safe;
}

/// Return the N50 of `lengths`.
static size_t n50_of(vector<size_t> lengths) {
    std::ranges::sort(lengths, std::greater<>());
    const size_t total = std::accumulate(lengths.begin(), lengths.end(), size_t(0));
    size_t sum = 0;
    for (const size_t length : lengths) {
        sum += length;
        if (2 * sum >= total) {
            return length;
        }
    }
    return 0;
}

unordered_set<nid_t> AssemblyProposer::read_nodes(const Parts& parts, const vector<StagedSite*>& sites,
                                                const vector<size_t>& members,
                                                const vector<const array<optional<Window>, 2>*>& windows,
                                                const Span* span, unordered_set<nid_t>& bounds,
                                                size_t& window_nodes) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    unordered_set<nid_t> in_window;
    for (const array<optional<Window>, 2>* pointed : windows) {
        const array<optional<Window>, 2>& both = *pointed;
        for (int strand = 0; strand < 2; ++strand) {
            if (both[strand]) {
                in_window.insert(both[strand]->nodes.begin(), both[strand]->nodes.end());
                bounds.insert(graph.get_id(both[strand]->walk.front()));
                bounds.insert(graph.get_id(both[strand]->walk.back()));
            }
        }
    }
    // A unit made one site also takes the reads on the strands' walks across its run.
    if (span) {
        for (const optional<Window>& across : span->windows) {
            if (across) {
                in_window.insert(across->nodes.begin(), across->nodes.end());
            }
        }
    }
    // Every node of the unit's sites, and of the sites its run crosses, whatever walk is called
    // there: a read placed on any of them is the unit's.
    window_nodes = in_window.size();
    if (!options.walk_reads) {
        vector<pair<handle_t, handle_t>> site_bounds;
        auto add = [&](const StagedSite& site) {
            if (!parts.sites->is_edit(site.net)) {
                site_bounds.emplace_back(parts.sites->get_site_start(site.net),
                                         parts.sites->get_site_end(site.net));
            }
        };
        for (const size_t member : members) {
            add(*sites[member]);
        }
        if (span) {
            for (const StagedSite* site : span->sites) {
                add(*site);
            }
        }
        in_window = unit_read_nodes(graph, site_bounds, std::move(in_window));
    }
    return in_window;
}

unordered_set<nid_t> AssemblyProposer::nodes_between_flanks(const Parts& parts,
                                                          const vector<StagedSite*>& sites,
                                                          const Unit& unit) const {
    unordered_set<nid_t> nodes;
    vector<pair<handle_t, handle_t>> site_bounds;
    auto add_walks = [&](const array<optional<Window>, 2>& windows) {
        for (const optional<Window>& window : windows) {
            if (window) {
                for (const handle_t& node : window->walk) {
                    nodes.insert(parts.graph->get_id(node));
                }
            }
        }
    };
    auto add_site = [&](const StagedSite& site) {
        if (!parts.sites->is_edit(site.net)) {
            site_bounds.emplace_back(parts.sites->get_site_start(site.net),
                                     parts.sites->get_site_end(site.net));
        }
    };
    for (size_t k = 0; k < unit.members.size(); ++k) {
        add_walks(unit.windows[k]);
        add_site(*sites[unit.members[k]]);
    }
    if (unit.span) {
        add_walks(unit.span->windows);
        for (const StagedSite* site : unit.span->sites) {
            add_site(*site);
        }
    }
    return unit_read_nodes(*parts.graph, site_bounds, std::move(nodes));
}

void AssemblyProposer::prepare(const Parts& parts, const vector<StagedSite*>& sites,
                               const vector<Unit*>& pool) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    Unit& unit = *pool.front();
    // The bound nodes of each unit's sites, which a read spanning the unit visits, and the nodes
    // the reads are taken on, those of every unit.
    vector<unordered_set<nid_t>> bounds(pool.size());
    // Where each unit is charged by its own reads, the nodes of each itself, without its flanks.
    const bool charge_own = pool.size() > 1 || options.charge_own_reads;
    vector<unordered_set<nid_t>> itself(pool.size());
    unordered_set<nid_t> in_window;
    // Each site of the units, with its windows.
    vector<pair<const StagedSite*, const array<optional<Window>, 2>*>> members;
    for (size_t p = 0; p < pool.size(); ++p) {
        Unit& one = *pool[p];
        one.name = file_safe(sites[one.members.front()]->id);
        vector<const array<optional<Window>, 2>*> windows;
        for (size_t k = 0; k < one.members.size(); ++k) {
            windows.push_back(&one.windows[k]);
            members.emplace_back(sites[one.members[k]], &one.windows[k]);
        }
        size_t window_nodes = 0;
        unordered_set<nid_t> nodes = read_nodes(parts, sites, one.members, windows,
                                                one.span.get(), bounds[p], window_nodes);
        unit.site_nodes += nodes.size() - window_nodes;
        if (pool.size() == 1) {
            in_window = std::move(nodes);
        } else {
            in_window.insert(nodes.begin(), nodes.end());
        }
        if (charge_own) {
            itself[p] = nodes_between_flanks(parts, sites, one);
        }
    }
    const vector<pair<nid_t, nid_t>> ranges = id_ranges(in_window);
    map<string, TakenRead> taken;
    // The reads the mapping quality floor drops, which are assembled and scored nowhere.
    map<string, TakenRead> below_floor;
    auto take = [&](const SiteRead& read, map<string, TakenRead>& into, bool scored) {
        const Alignment& aln = *read.aln;
        unordered_set<nid_t> nodes;
        for (const Mapping& mapping : aln.path().mapping()) {
            nodes.insert(mapping.position().node_id());
        }
        size_t on_window = 0;
        for (const nid_t id : nodes) {
            on_window += in_window.contains(id) ? graph.get_length(graph.get_handle(id)) : 0;
        }
        for (size_t p = 0; p < pool.size(); ++p) {
            pool[p]->spanned = pool[p]->spanned
                               || (scored && std::ranges::all_of(bounds[p], [&](nid_t id) {
                                      return nodes.contains(id);
                                  }));
        }
        if (on_window < min_window_bases) {
            unit.short_reads.note(0, on_window, min_window_bases);
            return;
        }
        for (size_t p = 0; p < pool.size() && charge_own; ++p) {
            size_t on_unit = 0;
            for (const nid_t id : nodes) {
                on_unit += itself[p].contains(id) ? graph.get_length(graph.get_handle(id)) : 0;
            }
            if (on_unit >= min_window_bases) {
                pool[p]->own_reads.insert(aln.name());
            }
        }
        const auto [kept, first] = into.try_emplace(aln.name());
        kept->second.several = !first;
        kept->second.sequence = aln.sequence();
        kept->second.quality = aln.quality();
    };
    for_each_unit_read(*parts.read_source, ranges, [&](const SiteRead& read, bool passes) {
        take(read, passes ? taken : below_floor, passes);
    });
    // A read below the floor is taken where no record of it passes.
    size_t added = 0;
    for (auto& [read_name, read] : below_floor) {
        const bool several = read.several;
        if (taken.try_emplace(read_name, std::move(read)).second && !several) {
            ++added;
        }
    }
    // For the report and the kept directory: each read's strand, phase set and the strands it
    // counts on at each site of the unit, and whether it was taken.
    const bool keep = !options.keep_directory.empty();
    size_t several = 0;
    for (const auto& read : taken) {
        several += read.second.several ? 1 : 0;
    }
    vector<string> read_lines;
    if (options.report || keep) {
        vector<size_t> lengths;
        size_t bases = 0, labelled[2] = {0, 0}, unlabelled = 0;
        for (const auto& [read_name, read] : taken) {
            const auto strand = parts.read_strands->read_strand_of(read_name);
            string line = read_name + '\t' + (strand ? std::to_string(strand->first) : "-") + '\t'
                          + (strand ? std::to_string(strand->second) : "-") + '\t';
            for (size_t k = 0; k < members.size(); ++k) {
                const StagedSite& site = *members[k].first;
                const array<optional<Window>, 2>& both = *members[k].second;
                const array<bool, 2> sets = read_sets_of(
                    strand, parts.read_strands->phase_set_of(site.record_key),
                    {both[0].has_value(), both[1].has_value()});
                line += (k == 0 ? "" : ";") + site.id + ":" + (sets[0] ? "0" : "")
                        + (sets[1] ? "1" : "");
            }
            line += read.several ? "\tdiscarded-several-records" : "\tassembled";
            read_lines.push_back(std::move(line));
            if (read.several) {
                continue;
            }
            lengths.push_back(read.sequence.size());
            bases += read.sequence.size();
            ++(strand ? labelled[strand->first] : unlabelled);
        }
        if (options.report) {
            std::ostringstream line;
            line << "[vg call] assembly unit " << unit.name << ": " << members.size()
                 << " sites, reads " << lengths.size() << " bases " << bases << " N50 "
                 << n50_of(lengths) << " strand0 " << labelled[0] << " strand1 " << labelled[1]
                 << " unlabelled " << unlabelled << " discarded-several " << several
                 << " below-floor " << added << " site-nodes " << unit.site_nodes;
            for (size_t p = 1; p < pool.size(); ++p) {
                line << (p == 1 ? " assembled together with " : ",") << pool[p]->name;
            }
            line << '\n';
            unit.report = line.str();
        }
    }
    std::erase_if(taken, [](const auto& read) { return read.second.several; });
    if (taken.empty()) {
        return;
    }
    vector<string> names;
    for (const auto& [read_name, read] : taken) {
        names.push_back(read_name);
    }
    unit.directory = temp_file::create_directory();
    // The units' phase set, where all their sites share one, and the strands their sites have.
    size_t phase_set = parts.read_strands->phase_set_of(members.front().first->record_key);
    array<bool, 2> has{false, false};
    for (const auto& [site, both] : members) {
        if (parts.read_strands->phase_set_of(site->record_key) != phase_set) {
            phase_set = NO_PHASE_SET;
        }
        for (int strand = 0; strand < 2; ++strand) {
            has[strand] = has[strand] || (*both)[strand].has_value();
        }
    }
    // A strand of one unit is no strand of another's, so units assembled together are not taken apart.
    const bool apart = pool.size() == 1 && !unit.repeat
                       && assembled_apart(options.per_strand, phase_set, has);
    for (Unit* one : pool) {
        one->unseparated = options.per_strand && !apart;
    }
    if (!apart) {
        // Reads of units whose sites differ in ploidy cover the fewest copies of any of them.
        int copies = members.front().first->ploidy;
        for (const auto& [site, both] : members) {
            copies = std::min(copies, site->ploidy);
        }
        const size_t bases = write_reads(unit.directory, taken, names);
        unit.assemblies.push_back(
            Assembly{.directory = unit.directory, .bases = bases, .copies = copies});
    } else {
        // Each strand's reads: those `read_sets_of` puts on it.
        vector<string> strand_names[2];
        for (const string& read_name : names) {
            const array<bool, 2> sets =
                read_sets_of(parts.read_strands->read_strand_of(read_name), phase_set, has);
            for (int strand = 0; strand < 2; ++strand) {
                if (sets[strand]) {
                    strand_names[strand].push_back(read_name);
                }
            }
        }
        for (int strand = 0; strand < 2; ++strand) {
            if (strand_names[strand].empty()) {
                continue;
            }
            const string directory = unit.directory + "/strand" + std::to_string(strand);
            std::filesystem::create_directory(directory);
            const size_t bases = write_reads(directory, taken, strand_names[strand]);
            unit.assemblies.push_back(
                Assembly{.directory = directory, .strand = strand, .bases = bases, .copies = 1});
        }
    }
    if (keep) {
        ofstream out(unit.directory + "/reads.tsv");
        out << "name\tstrand\tphase_set\tsite_read_sets\ttaken\n";
        for (const string& line : read_lines) {
            out << line << '\n';
        }
    }
}

void AssemblyProposer::finish_pool(const Parts& parts, const vector<StagedSite*>& sites,
                                   const vector<Unit*>& pool, const Selected& selected,
                                   vector<SiteProposals>& proposed,
                                   const function<void(SiteProposals&)>& build,
                                   AssemblyCounts& counts, ostream& report,
                                   const RealignRunner& run_tasks) const {
    Unit& first = *pool.front();
    const auto trimmed = make_shared<TrimmedGraph>();
    for (Unit* unit : pool) {
        unit->trimmed = trimmed;
    }
    // An assembly that failed is reported, counted and kept once, whatever the units it was for.
    for (const Assembly& assembly : first.assemblies) {
        if (assembly.result.error.empty()) {
            continue;
        }
        ++failures;
        report << "[vg call] assembly unit " << first.name;
        if (pool.size() > 1) {
            report << ", assembled together with";
            for (size_t p = 1; p < pool.size(); ++p) {
                report << (p > 1 ? ", " : " ") << pool[p]->name;
            }
            report << ",";
        }
        report << " failed: " << assembly.result.error
               << (options.keep_directory.empty() ? keep_failed_run(assembly.directory, options.keep_failed)
                                                  : "\nIts files are kept in " + options.keep_directory + "/" + first.name)
               << endl;
    }
    auto charge = [](Unit& unit) {
        for (Assembly& assembly : unit.assemblies) {
            assembly.result.unitigs.share = own_shares(assembly.result.unitig_reads, unit.own_reads);
        }
    };
    // Do `work`, which finishes `unit` into `own`. Where it throws, the unit is given up: what it proposed
    // and counted is taken back, with the sites it made, and its sites are left as called.
    auto or_give_up = [&](Unit& unit, vector<SiteProposals>& own, const function<void()>& work) {
        const AssemblyCounts before = counts;
        try {
            work();
        } catch (const std::exception& error) {
            report << "[vg call] assembly unit " << unit.name << ": given up, and its sites left as called: "
                   << reason_of(error) << endl;
            for (const SiteProposals& one : own) {
                if (one.site) {
                    parts.tree_genotyper->remove_merged_site(*one.site);
                }
            }
            own.clear();
            counts = before;
            ++counts.given_up;
            ++failures;
            if (!unit.directory.empty() && !unit.directory_shared) {
                temp_file::remove(unit.directory);
            }
        }
    };
    if (pool.size() == 1) {
        vector<SiteProposals> own;
        or_give_up(first, own, [&]() {
            if (options.charge_own_reads) {
                charge(first);
            }
            finish(parts, sites, first, selected, own, build, counts, report, run_tasks);
        });
        std::ranges::move(own, std::back_inserter(proposed));
        first = Unit();
        return;
    }
    // Each unit's alleles are made of the one assembly, between the unit's own flanks.
    vector<Assembly> assemblies = std::move(first.assemblies);
    try {
        trace_pool(parts, sites, selected, pool, assemblies, report, run_tasks);
    } catch (const std::exception& error) {
        report << "[vg call] assembly: pool of " << first.name << ": its units are traced one by one: "
               << reason_of(error) << endl;
        ++failures;
        for (Unit* unit : pool) {
            unit->pool_paths.reset();
        }
    }
    PoolAlleles together{.name = first.name, .left = pool.size()};
    // Its reads are in the first unit's directory, and any unit may be traced with them.
    const string shared = first.directory;
    const bool has_reads = !shared.empty();
    first.directory_shared = has_reads;
    for (size_t p = 0; p < pool.size(); ++p) {
        Unit& unit = *pool[p];
        if (p + 1 < pool.size()) {
            unit.assemblies = assemblies;
        } else {
            unit.assemblies = std::move(assemblies);
        }
        vector<SiteProposals> own;
        or_give_up(unit, own, [&]() {
            charge(unit);
            if (p > 0 && has_reads) {
                unit.directory = temp_file::create_directory();
            }
            finish(parts, sites, unit, selected, own, build, counts, report, run_tasks, &together);
        });
        std::ranges::move(own, std::back_inserter(proposed));
        // The unit's windows and contigs are let go once its alleles are made.
        unit = Unit();
    }
    if (has_reads) {
        temp_file::remove(shared);
    }
}

AssemblyCoverage AssemblyProposer::chosen_coverage(const Parts& parts) const {
    const AssemblyCoverage chosen = assembly_coverage(
        options.coverage,
        [&parts]() { return two_copy_read_depth(*parts.staged_sites, *parts.sites); },
        options.min_depth_sites);
    if (!options.report || !chosen.measured.has_value()) {
        return chosen;
    }
    const ReadDepth& depth = *chosen.measured;
    // Format the line in its own stream, so that `std::fixed` and the precision stay off `cerr`.
    std::ostringstream line;
    line << "[vg call] assembly: ";
    if (depth.sites == 0) {
        line << "no top-level site called at two copies has reads";
    } else {
        line << "the median read depth (DP) of " << depth.sites << " top-level site"
             << (depth.sites == 1 ? "" : "s") << " called at two copies is " << std::fixed
             << std::setprecision(1) << depth.median << "x";
    }
    if (chosen.coverage > 0.0) {
        line << ", taken as the base coverage";
    } else {
        if (depth.sites > 0 && depth.sites < options.min_depth_sites) {
            line << "; it is taken as the base coverage only from " << options.min_depth_sites
                 << " sites or more";
        }
        line << ", so the assembler finds each assembly's coverage itself";
    }
    cerr << line.str() << endl;
    return chosen;
}

ReadAssembler::Contigs AssemblyProposer::assemble(const Assembly& assembly, const string& directory,
                                                  int threads, double coverage,
                                                  const std::atomic<bool>* stop) const {
    const bool qualities = std::filesystem::exists(assembly.directory + "/reads.fq");
    const string reads = qualities ? "reads.fq" : "reads.fa";
    // A copy runs in a directory of its own, so it is given the path of the assembly's reads.
    const string path = directory == assembly.directory
                            ? reads
                            : std::filesystem::absolute(assembly.directory + "/" + reads).string();
    return options.assembler->assemble(
        directory, path, threads, !assembly.strand.has_value(),
        assembly_genome_size(assembly.bases, coverage, assembly.copies), stop);
}

void for_each_unit_read(const SiteReadSource& source, const vector<pair<nid_t, nid_t>>& ranges,
                        const function<void(const SiteRead&, bool)>& visit) {
    source.for_each_read_uncounted(ranges, [&](const SiteRead& read) { visit(read, true); });
    source.for_each_read_below_floor(ranges, [&](const SiteRead& read) { visit(read, false); });
}

vector<ReadRecord> records_near(const SiteReadSource& source, const unordered_set<nid_t>& on_site,
                               unordered_set<nid_t> near) {
    // A read can lie on nodes of the site that no strand's walk takes: it is scored there too.
    near.insert(on_site.begin(), on_site.end());
    const vector<pair<nid_t, nid_t>> ranges = id_ranges(near);
    auto of_site = [&](const function<void(const function<void(const SiteRead&)>&)>& fetch) {
        vector<ReadRecord> records;
        unordered_set<string> on_site_reads;
        fetch([&](const SiteRead& read) {
            const Alignment& aln = *read.aln;
            for (const Mapping& mapping : aln.path().mapping()) {
                if (on_site.contains(mapping.position().node_id())) {
                    on_site_reads.insert(aln.name());
                    break;
                }
            }
            records.emplace_back(aln);
        });
        std::erase_if(records, [&](const ReadRecord& read) {
            return !on_site_reads.contains(read.name);
        });
        return records;
    };
    vector<ReadRecord> records = of_site([&](const function<void(const SiteRead&)>& visit) {
        source.for_each_read_uncounted(ranges, visit);
    });
    unordered_set<string> passing;
    for (const ReadRecord& read : records) {
        passing.insert(read.name);
    }
    for (ReadRecord& read : of_site([&](const function<void(const SiteRead&)>& visit) {
             source.for_each_read_below_floor(ranges, visit);
         })) {
        if (!passing.contains(read.name)) {
            records.push_back(std::move(read));
        }
    }
    return records;
}

vector<ReadRecord> AssemblyProposer::region_of(const Parts& parts,
                                              const vector<const StagedSite*>& scored,
                                              const array<optional<Window>, 2>& windows) const {
    const HandleGraph& graph = *parts.graph;
    // The site's nodes, which the reads scored at it visit, and the nodes near it.
    unordered_set<nid_t> on_site;
    unordered_set<nid_t> near;
    for (const StagedSite* site : scored) {
        for (const Traversal& walk : site->alleles.walks) {
            for (const handle_t& node : walk) {
                on_site.insert(graph.get_id(node));
            }
        }
    }
    for (const optional<Window>& window : windows) {
        if (window) {
            for (const handle_t& node : window->walk) {
                on_site.insert(graph.get_id(node));
            }
            near.insert(window->near.begin(), window->near.end());
        }
    }
    return records_near(*parts.read_source, on_site, std::move(near));
}

array<vector<BoundCandidate>, 2> AssemblyProposer::candidates_of(
        const Parts& parts, const Selected& selected, const vector<size_t>& members,
        const array<optional<Window>, 2>& windows, size_t& stopped, bool pass_over) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    // A bound may move to the outer bound node of a top-level site of the chain beyond it, where
    // each strand's guide has the node, up to the bound of another site or run the proposer
    // assembles.
    auto stops = [&](const handle_t& node) {
        const auto found = selected.selected_bounds.find(graph.get_id(node));
        return found != selected.selected_bounds.end()
               && std::ranges::any_of(found->second, [&](size_t t) {
                      return std::ranges::find(members, t) == members.end();
                  });
    };
    auto position = [&](int side, const handle_t& node) -> optional<ScaffoldBoundPair> {
        ScaffoldBoundPair pair{0, 0};
        bool any = false;
        for (int strand = 0; strand < 2; ++strand) {
            if (const optional<Window>& window = windows[strand]) {
                const unordered_map<handle_t, size_t>& on = side == 0 ? window->start_ends
                                                                      : window->end_starts;
                const auto found = on.find(node);
                if (found == on.end()) {
                    return std::nullopt;
                }
                pair[strand] = side == 0 ? found->second
                                         : window->guide_before.size()
                                               + called_bases(window->steps).size() + found->second;
                any = true;
            }
        }
        return any ? optional<ScaffoldBoundPair>(pair) : std::nullopt;
    };
    return bound_candidates(graph, selected.starts_of, selected.ends_of,
                                       selected.starts, selected.flipped_ends, members.front(),
                                       members.back(), flank_bases, stops, position,
                                       stopped, pass_over);
}

AssemblyProposer::Scaffolding AssemblyProposer::scaffold(const Parts& parts,
                                                         const Selected& selected,
                                                         const vector<ScaffoldContig>& contigs,
                                                         const string& label,
                                                         const vector<size_t>& members,
                                                         const array<optional<Window>, 2>& windows) const {
    Scaffolding done{.label = label, .members = members, .windows = &windows};
    array<optional<ScaffoldGuide>, 2> guides;
    for (int strand = 0; strand < 2; ++strand) {
        if (const optional<Window>& window = windows[strand]) {
            guides[strand] = ScaffoldGuide{window->guide_before, called_bases(window->steps),
                                           window->guide_after};
        }
    }
    if (contigs.empty()) {
        return done;
    }
    done.candidates = candidates_of(parts, selected, members, windows, done.candidates_stopped);
    for (const vector<BoundCandidate>& side : done.candidates) {
        for (const BoundCandidate& candidate : side) {
            done.pairs.push_back(candidate.pair);
        }
    }
    std::ranges::sort(done.pairs);
    done.result = scaffold_alleles(guides, contigs, done.pairs,
                                   ScaffoldOptions{.flank_partition = options.partition});
    restate_fills(parts, windows, done.result.alleles);
    return done;
}

/// What `AssemblyProposer::propose_strands` counts of the strands' alleles.
static constexpr array<size_t AssemblyCounts::*, 8> STRAND_COUNTS{
    &AssemblyCounts::alleles, &AssemblyCounts::kept, &AssemblyCounts::dropped,
    &AssemblyCounts::refused, &AssemblyCounts::realign_failed, &AssemblyCounts::abut_joins,
    &AssemblyCounts::fill_joins, &AssemblyCounts::fill_bases};

/// Return those of `counts`.
static array<size_t, 8> strand_counts(const AssemblyCounts& counts) {
    array<size_t, 8> values;
    for (size_t i = 0; i < values.size(); ++i) {
        values[i] = counts.*STRAND_COUNTS[i];
    }
    return values;
}

/// Set those of `counts` to `values`.
static void set_strand_counts(AssemblyCounts& counts, const array<size_t, 8>& values) {
    for (size_t i = 0; i < values.size(); ++i) {
        counts.*STRAND_COUNTS[i] = values[i];
    }
}

optional<SpanRefusal> AssemblyProposer::file_run(
        const Parts& parts, Unit& unit, const Span& span, const ScaffoldResult& built,
        vector<SiteProposals>& proposed, const function<void(SiteProposals&)>& build,
        AssemblyCounts& counts, ostream& report,
        const RealignRunner& run_tasks, bool* refused, PathCheck* check) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    const StagedSite& first = *span.sites.front();
    SiteProposals run{.run = span.run, .edits_between = span.edits_between};
    // A run is counted by what it files: its strands, their joins and their alleles only where
    // its site is filed.
    const array<size_t, 8> strands_before = strand_counts(counts);
    const size_t alleles_before = unit.alleles.size();
    run.proposals = propose_strands(
        parts, unit.name, span.label, span.sites,
        parts.sites->get_site_start(first.net),
        parts.sites->get_site_end(span.sites.back()->net), span.windows, built.alleles, counts,
        unit.alleles, report, run_tasks, nullptr, &run.refused, check, unit.divergent);
    if (refused != nullptr) {
        *refused = run.refused[0] || run.refused[1];
    }
    SpanRefusal why = SpanRefusal::none_kept;
    if (!run.proposals.empty()) {
        // What each strand is called as across the run: its bases across the window, with
        // the changes called at the edit sites between the sites.
        for (int strand = 0; strand < 2; ++strand) {
            if (const optional<Window>& window = span.windows[strand]) {
                const ScaffoldedAllele filed = as_called(parts, *window);
                AlleleProposal called{.strand = strand,
                                      .allele = filed.bases, .walk = window->walk};
                const bool proposes = std::ranges::find(run.proposals, strand, &AlleleProposal::strand)
                                      != run.proposals.end();
                if (options.report && !proposes && filed.uncalled_reference + filed.uncalled_shortest > 0) {
                    report << "[vg call] assembly unit " << unit.name << " site " << span.label << " strand "
                           << strand << ": left as called, crossing sites with no call, "
                           << filed.uncalled_reference << " as the reference does and " << filed.uncalled_shortest
                           << " that it does not cross by the shortest walk" << (filed.uncalled_notes.empty() ? "" : ":")
                           << filed.uncalled_notes << endl;
                }
                if (filed.uncalled_reference > 0) {
                    // Its walk is the stand-in's, with the changes to it that make it these bases.
                    optional<Placement> placed = place_on_called_walk(
                        graph, window->walk, parts.sites->get_site_start(first.net),
                        parts.sites->get_site_end(span.sites.back()->net), filed.bases);
                    if (placed) {
                        called.edits = std::move(placed->edits);
                    } else {
                        called.walk.reset();
                    }
                }
                for (size_t i = 0; i < window->walk.size() && filed.uncalled_reference == 0; ++i) {
                    const string node = graph.get_sequence(window->walk[i]);
                    if (window->steps[i] != node) {
                        called.edits.push_back(AlleleEdit{.step = i, .at = 0,
                                                          .removed = node.size(),
                                                          .added = window->steps[i]});
                    }
                }
                run.called.push_back(std::move(called));
            }
        }
        StageTimer timed("unit " + unit.name + ": site made", 2.0);
        build(run);
        why = SpanRefusal::not_made;
    }
    if (run.site) {
        counts.unphased_edits += span.unphased_edits;
        if (options.report && span.unphased_edits > 0) {
            report << "[vg call] assembly unit " << unit.name << " site " << span.label << ": "
                   << span.unphased_edits << " edit sites with an unphased change called between"
                   << " its snarls, removed with them and written only where an assembled"
                   << " allele carries the change" << endl;
        }
        proposed.push_back(std::move(run));
        return std::nullopt;
    }
    set_strand_counts(counts, strands_before);
    unit.alleles.resize(alleles_before);
    return why;
}

unique_ptr<AssemblyProposer::Span> AssemblyProposer::grow(
        const Parts& parts, Unit& unit, const Selected& selected,
        const vector<ScaffoldContig>& contigs, Scaffolding& done,
        const array<optional<Window>, 2>& head_windows,
        const array<optional<Window>, 2>& tail_windows,
        const vector<const array<optional<Window>, 2>*>& windows,
        vector<SiteProposals>& proposed, const function<void(SiteProposals&)>& build,
        AssemblyCounts& counts, ostream& report,
        const RealignRunner& run_tasks) const {
    const ScaffoldResult& result = done.result;
    if (!result.moves[0] && !result.moves[1]) {
        return nullptr;
    }
    const PathPositionHandleGraph& graph = *parts.graph;
    const array<optional<Window>, 2>& given = *done.windows;
    // The sites whose outer bounds the moved bounds are at.
    array<size_t, 2> ends{done.members.front(), done.members.back()};
    SpanRefusal why = SpanRefusal::chain;
    bool found = true;
    for (int side = 0; side < 2; ++side) {
        if (const optional<ScaffoldBoundMove>& move = result.moves[side]) {
            const auto at = std::ranges::find_if(done.candidates[side], [&](const auto& candidate) {
                for (int strand = 0; strand < 2; ++strand) {
                    if (given[strand] && candidate.pair[strand] != move->pair[strand]) {
                        return false;
                    }
                }
                return true;
            });
            found = found && at != done.candidates[side].end();
            if (at != done.candidates[side].end()) {
                ends[side] = at->site;
            }
        }
    }
    // The windows of the sites the run now starts and ends at, and every window its nodes hold.
    array<array<optional<Window>, 2>, 2> moved_windows;
    vector<const array<optional<Window>, 2>*> all = windows;
    for (int side = 0; side < 2 && found; ++side) {
        if (result.moves[side]) {
            for (int strand = 0; strand < 2; ++strand) {
                moved_windows[side][strand] = window_of(parts, *selected.splicer, selected.walks,
                                                        *selected.top_level[ends[side]], strand);
            }
            all.insert(side == 0 ? all.begin() : all.end(), &moved_windows[side]);
        }
    }
    unique_ptr<Span> grown;
    if (found) {
        unordered_set<nid_t> window;
        for (const array<optional<Window>, 2>* both : all) {
            for (const optional<Window>& strand : *both) {
                if (strand) {
                    window.insert(strand->nodes.begin(), strand->nodes.end());
                }
            }
        }
        vector<size_t> chosen = done.members;
        if (result.moves[0]) {
            chosen.insert(chosen.begin(), ends[0]);
        }
        if (result.moves[1]) {
            chosen.push_back(ends[1]);
        }
        const optional<SiteRun> run =
            run_of(graph, *parts.phase_table, selected.top_level, selected.ends_of,
                   selected.starts, selected.uncalled, chosen, window, flank_bases,
                   unit.claimed, why,
                   crossing_of(graph, *parts.sites, selected.uncalled_sites));
        if (run) {
            grown = make_span(parts, *selected.splicer, selected, *run,
                              result.moves[0] ? moved_windows[0] : head_windows,
                              result.moves[1] ? moved_windows[1] : tail_windows, all);
            why = SpanRefusal::walk;
        }
    }
    // Where a strand's called bases are not the guide's: which strand, and where they differ.
    string unspelled;
    if (grown) {
        // Each strand's called bases across the grown run are the guide's between the bounds
        // its allele was built for.
        for (int strand = 0; strand < 2 && grown; ++strand) {
            const optional<ScaffoldedAllele>& allele = result.alleles[strand];
            if (!allele || !given[strand]) {
                continue;
            }
            const Window& guide = *given[strand];
            const string joined = guide.guide_before + called_bases(guide.steps) + guide.guide_after;
            if (!grown->windows[strand] || allele->end < allele->start
                || allele->end > joined.size()) {
                grown.reset();
                why = SpanRefusal::spelled;
                unspelled = "strand " + std::to_string(strand)
                            + " has no window or bounds on the guide";
                continue;
            }
            const string called = called_bases(grown->windows[strand]->steps);
            const std::string_view between =
                std::string_view(joined).substr(allele->start, allele->end - allele->start);
            if (called != between) {
                const size_t differ =
                    std::mismatch(called.begin(), called.end(), between.begin(), between.end()).first
                    - called.begin();
                grown.reset();
                why = SpanRefusal::spelled;
                unspelled = "strand " + std::to_string(strand) + " called "
                            + std::to_string(called.size()) + " bases, guide " + std::to_string(between.size()) + " from "
                            + std::to_string(allele->start) + ", first difference at "
                            + std::to_string(differ);
            }
        }
    }
    if (grown) {
        PathCheck check{.scaffolded = [&]() {
            return scaffold(parts, selected, contigs, grown->label, grown->run.members, grown->windows)
                .result.alleles;
        }, .unopposed = done.unopposed};
        if (const optional<SpanRefusal> refused = file_run(parts, unit, *grown, result, proposed,
                                                           build, counts, report, run_tasks, nullptr,
                                                           done.traced ? &check : nullptr)) {
            grown.reset();
            why = *refused;
        }
    }
    if (options.report) {
        report << "[vg call] assembly unit " << unit.name << " site " << done.label
               << ": bounds moved";
        for (int side = 0; side < 2; ++side) {
            if (result.moves[side]) {
                report << (side == 0 ? " start to " : " end to ")
                       << (found ? selected.top_level[ends[side]]->id : string("?"));
            }
        }
        if (grown) {
            report << ", made one site as " << grown->label << endl;
        } else {
            report << ", not made" << (unspelled.empty() ? "" : " (" + unspelled + ")")
                   << ", so scaffolded again with its bounds where they were" << endl;
        }
    }
    if (grown) {
        ++counts.grown;
        counts.grown_sites += grown->run.members.size();
        unit.claimed.insert(grown->run.members.begin(), grown->run.members.end());
        return grown;
    }
    ++counts.growth_refused[(size_t)why];
    // The site or run is scaffolded again with its bounds where they are.
    array<optional<ScaffoldGuide>, 2> guides;
    for (int strand = 0; strand < 2; ++strand) {
        if (given[strand]) {
            guides[strand] = ScaffoldGuide{given[strand]->guide_before,
                                           called_bases(given[strand]->steps),
                                           given[strand]->guide_after};
        }
    }
    done.result = scaffold_alleles(guides, contigs, {});
    restate_fills(parts, given, done.result.alleles);
    return nullptr;
}

vector<double> own_shares(const vector<vector<string>>& unitig_reads,
                          const unordered_set<string>& own) {
    vector<double> shares;
    for (const vector<string>& reads : unitig_reads) {
        const auto count = std::ranges::count_if(reads, [&](const string& name) {
            return own.contains(name);
        });
        shares.push_back(reads.empty() ? 0.0 : (double)count / (double)reads.size());
    }
    return shares;
}

map<string, ContigUse> contig_uses(const ScaffoldResult& result,
                                   const unordered_map<string, size_t>& lengths) {
    map<string, ContigUse> uses;
    for (const optional<ScaffoldedAllele>& allele : result.alleles) {
        if (!allele) {
            continue;
        }
        for (const ScaffoldInterval& piece : allele->provenance) {
            // The source is the contig's name with its orientation, `+` or `-`, and its
            // coordinates are in that orientation.
            if (!piece.from_contig || piece.to <= piece.from || piece.source.size() < 2) {
                continue;
            }
            const string name = piece.source.substr(0, piece.source.size() - 1);
            ContigUse& use = uses[name];
            use.bases += piece.to - piece.from;
            int64_t from = piece.source_from + piece.source_cut;
            int64_t to = piece.source_to + piece.source_cut;
            if (const auto length = lengths.find(name);
                piece.source.back() == '-' && length != lengths.end()) {
                from = int64_t(length->second) - piece.source_to - piece.source_cut;
                to = int64_t(length->second) - piece.source_from - piece.source_cut;
            }
            use.pieces.emplace_back(from, to);
        }
    }
    return uses;
}

/// Return whether two sites' uses of one contig take stretches of it that overlap by
/// `SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1` bases or more, enough for a flank landing.
static bool stretches_overlap(const ContigUse& a, const ContigUse& b) {
    const int64_t least = SCAFFOLD_KMER + SCAFFOLD_MIN_ANCHORS - 1;
    for (const auto& [a_from, a_to] : a.pieces) {
        for (const auto& [b_from, b_to] : b.pieces) {
            if (std::min(a_to, b_to) - std::max(a_from, b_from) >= least) {
                return true;
            }
        }
    }
    return false;
}

vector<vector<string>> contigs_given_elsewhere(const vector<map<string, ContigUse>>& uses) {
    vector<std::set<string>> barred(uses.size());
    for (size_t i = 0; i < uses.size(); ++i) {
        for (size_t j = i + 1; j < uses.size(); ++j) {
            for (const auto& [name, at_i] : uses[i]) {
                const auto at_j = uses[j].find(name);
                if (at_j != uses[j].end() && stretches_overlap(at_i, at_j->second)) {
                    // The site with fewer of its bases gives it up, the later one on a tie.
                    barred[at_j->second.bases > at_i.bases ? i : j].insert(name);
                }
            }
        }
    }
    vector<vector<string>> elsewhere;
    for (const std::set<string>& names : barred) {
        elsewhere.emplace_back(names.begin(), names.end());
    }
    return elsewhere;
}

vector<vector<ScaffoldContig>> AssemblyProposer::rescaffold_apart(
    const Parts& parts, const Selected& selected, const vector<StagedSite*>& sites,
    const Unit& unit, const vector<ScaffoldContig>& contigs, vector<Scaffolding>& done,
    AssemblyCounts& counts) const {
    const size_t members = unit.members.size();
    vector<vector<ScaffoldContig>> site_contigs(members, contigs);
    unordered_map<string, size_t> lengths;
    for (const ScaffoldContig& contig : contigs) {
        lengths[contig.name] = contig.bases.size();
    }
    // The contigs each site has given up so far.
    vector<unordered_set<string>> barred(members);
    for (size_t round = 0; round < members; ++round) {
        vector<map<string, ContigUse>> given;
        for (size_t k = 0; k < members; ++k) {
            // The paths of a site take pieces, which are no contigs of the others'.
            given.push_back(done[k].traced ? map<string, ContigUse>()
                                           : contig_uses(done[k].result, lengths));
        }
        const vector<vector<string>> elsewhere = contigs_given_elsewhere(given);
        if (std::ranges::all_of(elsewhere, [](const vector<string>& names) { return names.empty(); })) {
            break;
        }
        for (size_t k = 0; k < members; ++k) {
            if (elsewhere[k].empty()) {
                continue;
            }
            barred[k].insert(elsewhere[k].begin(), elsewhere[k].end());
            ++counts.partition_rescaffolds;
            site_contigs[k].clear();
            std::ranges::copy_if(contigs, std::back_inserter(site_contigs[k]),
                                 [&](const ScaffoldContig& contig) {
                                     return !barred[k].contains(contig.name);
                                 });
            done[k] = scaffold(parts, selected, site_contigs[k], sites[unit.members[k]]->id,
                               {unit.top_members[k]}, unit.windows[k]);
        }
    }
    return site_contigs;
}

string AssemblyProposer::surely_called(const Parts& parts, const Selected& selected,
                                       const unordered_set<size_t>& crossed,
                                       const Window& window) const {
    string called;
    // The end bound of the site with no call that the walk is in.
    optional<handle_t> until;
    for (size_t i = 0; i < window.walk.size(); ++i) {
        const handle_t& node = window.walk[i];
        const auto entering = selected.uncalled_sites.find(node);
        if (!until && entering != selected.uncalled_sites.end()
            && crossed.contains(entering->second->record_key)) {
            until = parts.sites->get_site_end(entering->second->net);
        }
        const auto edits = selected.edits_on.find(parts.graph->get_id(node));
        const bool unsure = until
                            || (edits != selected.edits_on.end()
                                && std::ranges::any_of(edits->second, [&](const StagedSite* edit) {
                                       return parts.phase_table->rendered(edit->record_key) == nullptr
                                              && (edit->genotype.empty()
                                                  || std::ranges::any_of(edit->genotype, [&](int allele) {
                                                         return allele != edit->alleles.ref_allele;
                                                     }));
                                   }));
        if (until == node) {
            until.reset();
        }
        if (i > 0 && i + 1 < window.walk.size()) {
            called += unsure ? string(window.steps[i].size(), 'N') : window.steps[i];
        }
    }
    return called;
}

RunLengthCounts AssemblyProposer::keep_run_lengths(
        const Parts& parts, const Selected& selected, const unordered_set<size_t>& crossed,
        const array<optional<Window>, 2>& windows, array<optional<ScaffoldedAllele>, 2>& alleles,
        const array<optional<ScaffoldBoundPair>, 2>& moves) const {
    RunLengthCounts lengths;
    if (options.homopolymer_min_run == 0 || !windows[0] || !windows[1]) {
        return lengths;
    }
    // The assembler's reads miscount long runs, and nothing after this corrects them.
    StageTimer timed("alleles' run lengths", 2.0);
    array<string, 2> called;
    for (int strand = 0; strand < 2; ++strand) {
        called[strand] = surely_called(parts, selected, crossed, *windows[strand]);
        // The assembly does not have what is called of a flank up to a moved bound.
        const size_t start = windows[strand]->guide_before.size();
        const size_t end = start + called_bases(windows[strand]->steps).size();
        if (moves[0]) {
            called[strand].insert(0, start - (*moves[0])[strand], 'N');
        }
        if (moves[1]) {
            called[strand].append((*moves[1])[strand] - end, 'N');
        }
    }
    for (optional<ScaffoldedAllele>& allele : alleles) {
        if (!allele || allele->contig_bases == 0) {
            continue;
        }
        // Where each stretch ends, before and after.
        vector<size_t> ends;
        for (const ScaffoldInterval& stretch : allele->provenance) {
            ends.push_back(stretch.to);
        }
        allele->bases = keep_called_run_lengths(
            allele->bases, called,
            {align_anchored(called[0], allele->bases), align_anchored(called[1], allele->bases)},
            options.homopolymer_min_run, lengths, &ends);
        for (size_t k = 0; k < ends.size(); ++k) {
            allele->provenance[k].from = k == 0 ? 0 : ends[k - 1];
            allele->provenance[k].to = ends[k];
        }
    }
    return lengths;
}

array<ScaffoldGuide, 2> AssemblyProposer::guides_of(const array<optional<Window>, 2>& windows) {
    array<ScaffoldGuide, 2> guides;
    for (int strand = 0; strand < 2; ++strand) {
        const Window& window = *windows[strand];
        guides[strand] = ScaffoldGuide{window.guide_before, called_bases(window.steps),
                                       window.guide_after, window.path_starts, window.path_ends};
    }
    return guides;
}

optional<size_t> AssemblyProposer::flank_to_unit(const Parts& parts, const Selected& selected,
                                                 const Window& window, const StagedSite& outer,
                                                 int strand, bool after,
                                                 const vector<unordered_set<nid_t>>& units,
                                                 size_t own) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    size_t clear = after ? window.end_bound : window.start_bound;
    bool reached = false;
    walk_on(graph, *selected.splicer, selected.walks.entered, selected.walks.edits_on,
            after ? window.walk.back() : graph.flip(window.walk.front()), strand, &outer,
            [&](handle_t node, const string& bases) {
                for (size_t u = 0; u < units.size() && !reached; ++u) {
                    reached = u != own && units[u].contains(graph.get_id(node));
                }
                clear += reached ? 0 : bases.size();
                return !reached && clear < flank_bases;
            }, nullptr, selected.walks.cross);
    return reached ? std::optional<size_t>(clear) : std::nullopt;
}

bool better_paths(const PoolPaths& moved, const PoolPaths& paths) {
    auto rank = [](const PoolPaths& of) {
        const auto lacking = std::ranges::count_if(of.units, [](const UnitPaths& unit) {
            return !unit.declined.empty();
        });
        return tuple(!of.declined.empty(), lacking, of.cost);
    };
    const auto [none, lacking, cost] = rank(moved);
    const auto [was_none, was_lacking, was_cost] = rank(paths);
    return !none && lacking < (long)moved.units.size()
           && (was_none || lacking < was_lacking || (lacking == was_lacking && cost + 1e-6 < was_cost));
}

/// Return how many bases of each strand's flank, before the unit (first) and after it, come before the
/// stretch of it that is most like a unitig or contig (`PathHit::alike`), or nothing for a flank that is
/// like none: 0 where that is near enough to the unit for a path to end there (`trace_unit`), or where the
/// chromosome ends. Another copy's unitig can align nearer to the unit, but is not as much like the flank.
static array<array<optional<size_t>, 2>, 2> flanks_unlike(const vector<NamedBases>& assembled,
                                                          const array<ScaffoldGuide, 2>& guides,
                                                          const PathAligner& align,
                                                          const UnitPathOptions& options) {
    array<array<optional<size_t>, 2>, 2> unlike;
    vector<NamedBases> flanks;
    for (int side = 0; side < 2; ++side) {
        const bool at_end = std::ranges::all_of(guides, [&](const ScaffoldGuide& guide) {
            return (side == 0 ? guide.path_starts : guide.path_ends)
                   && (side == 0 ? guide.before : guide.after).size() < options.min_overlap;
        });
        for (int strand = 0; strand < 2; ++strand) {
            if (at_end) {
                unlike[side][strand] = 0;
                continue;
            }
            const string& flank = side == 0 ? guides[strand].before : guides[strand].after;
            const size_t near = std::min(options.near_flank, flank.size());
            flanks.emplace_back(std::to_string(side) + std::to_string(strand),
                                side == 0 ? flank.substr(flank.size() - near) : flank.substr(0, near));
        }
    }
    if (flanks.empty()) {
        return unlike;
    }
    array<array<size_t, 2>, 2> most{};
    for (const PathHit& hit : align(flanks, assembled)) {
        const auto [from, to] = hit.alike();
        if (to - from < options.min_overlap) {
            continue;
        }
        const int side = hit.query[0] - '0', strand = hit.query[1] - '0';
        const size_t alike = hit.like(from, to);
        const size_t beyond = side == 0 ? hit.query_length - to : from;
        const size_t out = beyond <= options.end_slack ? 0 : beyond;
        if (alike > most[side][strand] || (alike == most[side][strand] && out < unlike[side][strand].value_or(out))) {
            most[side][strand] = alike;
            unlike[side][strand] = out;
        }
    }
    return unlike;
}

optional<GrownGuides> grown_to_assembly(const UnitigGraph& graph, const vector<NamedBases>& contigs,
                                        const array<ScaffoldGuide, 2>& guides,
                                        const array<vector<BoundCandidate>, 2>& candidates,
                                        const PathAligner& align, const UnitPathOptions& options) {
    vector<NamedBases> assembled;
    for (const auto& [name, bases] : graph.unitigs) {
        assembled.emplace_back(name + "+", bases);
        assembled.emplace_back(name + "-", reverse_complement(bases));
    }
    assembled.insert(assembled.end(), contigs.begin(), contigs.end());
    GrownGuides grown{.guides = guides};
    while (!assembled.empty()) {
        const auto unlike = flanks_unlike(assembled, grown.guides, align, options);
        bool moved = false;
        for (int side = 0; side < 2; ++side) {
            if (!unlike[side][0] || !unlike[side][1]) {
                return nullopt;
            }
            if (*unlike[side][0] == 0 && *unlike[side][1] == 0) {
                continue;
            }
            // The first place at which both strands are past what is unlike the assembly.
            const auto place = std::ranges::find_if(candidates[side], [&](const BoundCandidate& at) {
                for (int strand = 0; strand < 2; ++strand) {
                    const ScaffoldGuide& guide = grown.guides[strand];
                    const size_t start = guide.before.size(), end = start + guide.called.size();
                    const size_t all = end + guide.after.size();
                    if (side == 0 ? at.pair[strand] + *unlike[side][strand] > start
                                  : at.pair[strand] < end + *unlike[side][strand] || at.pair[strand] > all) {
                        return false;
                    }
                }
                return true;
            });
            if (place == candidates[side].end()) {
                return nullopt;
            }
            for (int strand = 0; strand < 2; ++strand) {
                ScaffoldGuide& guide = grown.guides[strand];
                if (side == 0) {
                    guide.called.insert(0, guide.before, place->pair[strand]);
                    guide.before.resize(place->pair[strand]);
                } else {
                    const size_t more = place->pair[strand] - guide.before.size() - guide.called.size();
                    guide.called.append(guide.after, 0, more);
                    guide.after.erase(0, more);
                }
            }
            grown.moves[side] = place->pair;
            moved = true;
        }
        if (!moved) {
            break;
        }
    }
    return grown.moves[0] || grown.moves[1] ? optional<GrownGuides>(std::move(grown)) : nullopt;
}

/// Return where `moves` are, as the report says it: how far on each strand from the bounds of
/// `guides`.
static string moves_text(const array<optional<ScaffoldBoundPair>, 2>& moves,
                         const array<ScaffoldGuide, 2>& guides) {
    std::ostringstream text;
    for (int side = 0; side < 2; ++side) {
        if (moves[side]) {
            const auto by = [&](int strand) {
                const size_t start = guides[strand].before.size(), at = (*moves[side])[strand];
                return side == 0 ? start - at : at - start - guides[strand].called.size();
            };
            text << (side == 0 ? " its start by " : " its end by ") << by(0) << ',' << by(1);
        }
    }
    return text.str();
}

/// Return what a report says of a unit that was looked at grown to `moves`, and whether it stays so.
static string growth_text(const array<optional<ScaffoldBoundPair>, 2>& moves, const array<ScaffoldGuide, 2>& guides,
                          bool better, double cost, double was) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(1) << ": its assembly does not have what is called next to it, so it "
         << (better ? "grows," : "was looked at grown but does not grow,") << moves_text(moves, guides)
         << "; cost " << cost << " against " << was;
    return text.str();
}

void AssemblyProposer::trace_pool(const Parts& parts, const vector<StagedSite*>& sites,
                                  const Selected& selected, const vector<Unit*>& pool, const vector<Assembly>& assemblies,
                                  ostream& report, const RealignRunner& run_tasks) const {
    if (options.builder != AlleleBuilder::graph || assemblies.size() != 1
        || assemblies.front().strand || !assemblies.front().result.error.empty()) {
        return;
    }
    const ReadAssembler::Contigs& assembled = assemblies.front().result;
    // The units that are one site or run, called on both strands, with what is known of each.
    struct Traced {
        Unit* unit;
        array<ScaffoldGuide, 2> guides;
        // The bases taken off the start of each strand's flank before it.
        array<size_t, 2> cut{0, 0};
        // Where its bounds moved, on its strands' whole flanks.
        array<optional<ScaffoldBoundPair>, 2> moves;
    };
    vector<Traced> together;
    vector<unordered_set<nid_t>> itself;
    for (const Unit* unit : pool) {
        itself.push_back(nodes_between_flanks(parts, sites, *unit));
    }
    for (size_t p = 0; p < pool.size(); ++p) {
        Unit& unit = *pool[p];
        const array<optional<Window>, 2>* windows =
            unit.span ? &unit.span->windows : unit.members.size() == 1 ? &unit.windows.front() : nullptr;
        string why = windows == nullptr ? "it is not one site or run"
                     : !(*windows)[0] || !(*windows)[1] ? "it is not called on both strands" : "";
        Traced one{.unit = &unit};
        if (why.empty()) {
            // Nothing like a flank is charged for, so a flank stops where another unit starts.
            one.guides = guides_of(*windows);
            const array<const StagedSite*, 2> outer{
                unit.span ? unit.span->sites.front() : sites[unit.members.front()],
                unit.span ? unit.span->sites.back() : sites[unit.members.front()]};
            for (int strand = 0; strand < 2; ++strand) {
                const Window& window = *(*windows)[strand];
                for (const bool after : {false, true}) {
                    const optional<size_t> clear = flank_to_unit(parts, selected, window, *outer[after],
                                                                 strand, after, itself, p);
                    string& guide = after ? one.guides[strand].after : one.guides[strand].before;
                    if (!clear || *clear >= guide.size()) {
                        continue;
                    }
                    report << "[vg call] assembly unit " << unit.name << " strand " << strand
                           << ": its flank " << (after ? "after" : "before") << " it stops after "
                           << *clear << " of " << guide.size()
                           << " bases, where another unit assembled with it is" << endl;
                    one.cut[strand] += after ? 0 : guide.size() - *clear;
                    guide = after ? guide.substr(0, *clear) : guide.substr(guide.size() - *clear);
                    (after ? one.guides[strand].path_ends : one.guides[strand].path_starts) = false;
                    if (*clear < UnitPathOptions().min_overlap) {
                        // The end of the graph's paths would be taken for that of a chromosome.
                        why = "another unit is next to it";
                    }
                }
            }
        }
        if (!why.empty()) {
            report << "[vg call] assembly unit " << unit.name << ": its paths are found without those"
                   << " of the units assembled with it, as " << why << endl;
            continue;
        }
        unit.pool_windows = windows;
        together.push_back(std::move(one));
    }
    vector<NamedBases> named;
    for (int haplotype = 0; haplotype < 2; ++haplotype) {
        for (const auto& [name, bases] : assembled.haplotypes[haplotype]) {
            named.emplace_back("hap" + std::to_string(haplotype + 1) + ":" + name, bases);
        }
    }
    const PathAligner align = minimap2_aligner(pool.front()->directory, omp_get_max_threads());
    const UnitPathOptions how = path_options(options, assemblies.front().directory);
    TailGraphs graphs{.graph = assembled.unitigs};
    if (together.size() > 1) {
        graphs = pool.front()->trimmed->of(assembled.unitigs, [&]() {
            return tails_left_off(assembled.unitigs, align, pool.front()->directory, how, options.hifi,
                                  "[vg call] assembly: pool of " + together.front().unit->name, report, failures);
        });
    }
    UnitigGraph graph = std::move(graphs.graph);
    // Grow a unit to where the assembly has what is called next to it, and return whether it did.
    auto grow = [&](Traced& one) {
        // The candidates' places are on the whole flanks.
        const vector<size_t> members = one.unit->span ? one.unit->span->run.members
                                                      : vector<size_t>{one.unit->top_members.front()};
        size_t stopped = 0;
        array<vector<BoundCandidate>, 2> candidates =
            candidates_of(parts, selected, members, *one.unit->pool_windows, stopped, true);
        for (vector<BoundCandidate>& side : candidates) {
            std::erase_if(side, [&](const BoundCandidate& at) {
                return at.pair[0] < one.cut[0] || at.pair[1] < one.cut[1];
            });
            for (BoundCandidate& at : side) {
                at.pair = {at.pair[0] - one.cut[0], at.pair[1] - one.cut[1]};
            }
        }
        try {
            if (optional<GrownGuides> grown = grown_to_assembly(graph, named, one.guides, candidates, align)) {
                report << "[vg call] assembly unit " << one.unit->name << ": its assembly does not have what is"
                       << " called next to it, so it is also looked at grown," << moves_text(grown->moves, one.guides)
                       << endl;
                one.guides = std::move(grown->guides);
                one.moves = grown->moves;
                for (optional<ScaffoldBoundPair>& move : one.moves) {
                    if (move) {
                        *move = {(*move)[0] + one.cut[0], (*move)[1] + one.cut[1]};
                    }
                }
                return true;
            }
        } catch (const std::exception& error) {
            report << "[vg call] assembly unit " << one.unit->name << ": " << reason_of(error) << endl;
            ++failures;
        }
        return false;
    };
    auto search = [&](const vector<Traced>& units) {
        unordered_set<string> own;
        vector<array<ScaffoldGuide, 2>> guides;
        for (const Traced& one : units) {
            own.insert(one.unit->own_reads.begin(), one.unit->own_reads.end());
            guides.push_back(one.guides);
        }
        graph.share = own_shares(assembled.unitig_reads, own);
        const auto start = std::chrono::steady_clock::now();
        PoolPaths found;
        try {
            found = trace_units(graph, named, guides, align, how);
            report << overlap_lines(found.unlinked, "[vg call] assembly: pool of "
                                                        + units.front().unit->name);
        } catch (const std::exception& error) {
            found.declined = reason_of(error);
            ++failures;
        }
        const std::chrono::duration<double> took = std::chrono::steady_clock::now() - start;
        std::ostringstream line;
        line << std::fixed << std::setprecision(1) << "[vg call] assembly: paths of "
             << units.size() << " units together, " << units.front().unit->name << " first: "
             << (found.declined.empty() ? "found" : found.declined) << "; unitigs "
             << graph.unitigs.size() << "; cost " << found.cost << "; proved " << found.proved
             << (found.proved || !found.declined.empty() ? ""
                 : ", " + std::to_string((size_t)std::ceil(found.cost - found.least))
                       + " above the least there could be")
             << "; searched apart";
        for (const int units : found.groups) {
            line << ' ' << units;
        }
        line << "; spent " << std::scientific << found.spent << std::fixed << " in " << found.matchings
             << " matchings"
             << "; open unitigs " << found.open_unitigs << ',' << found.open_bases
             << "; shared unitigs " << found.shared_unitigs << ',' << found.shared_bases
             << "; joins by reads " << (how.joining_reads ? "on" : "off") << "; "
             << took.count() << " s" << endl;
        report << line.str();
        return found;
    };
    // A unit that has no paths is left out and the rest searched again, so that they are not charged for
    // what it leaves. One whose paths were not found may have some, so its reads still count.
    auto search_all = [&](vector<Traced> together, optional<size_t> open) {
        bool looked = false;
        while (together.size() > 1) {
            PoolPaths found = search(together);
            if (!looked) {
                looked = true;
                vector<Traced> grown = together;
                bool any = false;
                for (Traced& one : grown) {
                    any = grow(one) || any;
                }
                if (any) {
                    PoolPaths moved = search(grown);
                    const bool better = better_paths(moved, found);
                    report << "[vg call] assembly: pool of " << together.front().unit->name << ": the units are "
                           << (better ? "grown" : "left as they are") << endl;
                    if (better) {
                        together = std::move(grown);
                        found = std::move(moved);
                    }
                }
            }
            if (!found.declined.empty() || found.units.size() != together.size()) {
                break;
            }
            vector<Traced> rest;
            for (size_t u = 0; u < together.size(); ++u) {
                if (found.units[u].declined != "nopath") {
                    rest.push_back(std::move(together[u]));
                }
            }
            if (rest.size() == together.size()) {
                for (size_t u = 0; u < rest.size(); ++u) {
                    UnitPaths& paths = found.units[u];
                    if (!paths.declined.empty()) {
                        report << "[vg call] assembly unit " << rest[u].unit->name << ": its paths are found without"
                               << " those of the units assembled with it, as together they are "
                               << paths.declined << endl;
                        continue;
                    }
                    for (int strand = 0; strand < 2; ++strand) {
                        if (optional<ScaffoldedAllele>& allele = paths.alleles[strand]) {
                            allele->start += rest[u].cut[strand];
                            allele->end += rest[u].cut[strand];
                        }
                    }
                    if (open) {
                        rest[u].unit->pool_open[*open] = FoundPaths{.paths = std::move(paths), .moves = rest[u].moves};
                        continue;
                    }
                    rest[u].unit->pool_moves = rest[u].moves;
                    rest[u].unit->pool_paths = std::move(paths);
                }
                break;
            }
            together = std::move(rest);
        }
    };
    search_all(together, nullopt);
    for (Unit* unit : pool) {
        unit->pool_open.assign(graphs.with_open.size(), nullopt);
    }
    for (size_t open = 0; open < graphs.with_open.size(); ++open) {
        report << "[vg call] assembly: pool of " << pool.front()->name << ": its paths are also looked for with set "
               << open + 1 << " of " << graphs.with_open.size() << " of the " << graphs.open
               << " joins of ends without tails that reads leave open" << endl;
        graph = without_tails(assembled.unitigs, graphs.with_open[open]);
        const auto start = std::chrono::steady_clock::now();
        try {
            search_all(together, open);
            report << "[vg call] assembly: pool of " << pool.front()->name << " with open joins " << open + 1
                   << ": looked for in " << since(start) << endl;
        } catch (const std::exception& error) {
            // The paths without them are still good.
            report << "[vg call] assembly: pool of " << pool.front()->name << " with its open joins: "
                   << reason_of(error) << endl;
            ++failures;
        }
    }
    if (graphs.with_open.empty()) {
        return;
    }
    vector<Unit*> traced;
    std::ranges::copy_if(pool, std::back_inserter(traced), [](const Unit* unit) { return unit->pool_paths.has_value(); });
    vector<map<string, size_t>> without;
    vector<optional<map<string, size_t>>> with(traced.size());
    vector<optional<OpenSet>> best(traced.size());
    for (size_t u = 0; u < traced.size(); ++u) {
        Unit& unit = *traced[u];
        without.push_back(unit.pool_paths->taken);
        const vector<size_t> members = unit.span ? unit.span->run.members : vector<size_t>{unit.top_members.front()};
        best[u] = best_with_open(parts, selected, members, *unit.pool_windows,
                                 FoundPaths{.paths = *unit.pool_paths, .moves = unit.pool_moves}, unit.pool_open, run_tasks,
                                 "[vg call] assembly unit " + unit.name + " site "
                                     + (unit.span ? unit.span->label : sites[unit.members.front()]->id),
                                 report);
        if (best[u]) {
            with[u] = unit.pool_open[best[u]->best]->paths.taken;
        }
    }
    const vector<char> keeps = keeping_choices(without, with, [&](const string& unitig, const vector<size_t>& back) {
        report << "[vg call] assembly: pool of " << pool.front()->name << ": its units take " << unitig
               << " more than twice, so these go back to their paths without open joins:";
        for (const size_t u : back) {
            report << ' ' << traced[u]->name;
        }
        report << endl;
    });
    for (size_t u = 0; u < traced.size(); ++u) {
        if (keeps[u]) {
            FoundPaths& chosen = *traced[u]->pool_open[best[u]->best];
            mark_near_sets(chosen.paths, assembled.unitigs, graphs.with_open, best[u]->best, best[u]->near,
                           "[vg call] assembly unit " + traced[u]->name, report);
            traced[u]->pool_paths = std::move(chosen.paths);
            traced[u]->pool_moves = chosen.moves;
        }
        traced[u]->pool_open.clear();
    }
}

AssemblyProposer::Scaffolding AssemblyProposer::trace(
        const Parts& parts, const Selected& selected, const Unit& unit,
        const vector<ScaffoldContig>& contigs, const string& label, const vector<size_t>& members,
        const unordered_set<size_t>& crossed, const array<optional<Window>, 2>& windows,
        AssemblyCounts& counts, ostream& report, const RealignRunner& run_tasks) const {
    FoundPaths chosen;
    // The same with each set of the joins that reads leave open.
    vector<optional<FoundPaths>> with_open;
    vector<TailJoins> open_sets;
    UnitPaths& paths = chosen.paths;
    RunLengthCounts lengths;
    const bool with_pool = unit.pool_paths && unit.pool_windows == &windows;
    array<optional<ScaffoldBoundPair>, 2>& moves = chosen.moves;
    array<vector<BoundCandidate>, 2> candidates;
    size_t stopped = 0;
    if (windows[0] && windows[1]) {
        candidates = candidates_of(parts, selected, members, windows, stopped, true);
    }
    if (with_pool) {
        paths = *unit.pool_paths;
        moves = unit.pool_moves;
    } else if (unit.assemblies.size() != 1 || unit.assemblies.front().strand) {
        paths.declined = "strands_apart";
    } else if (!windows[0] || !windows[1]) {
        paths.declined = "one_strand";
    } else {
        StageTimer timed("unit " + unit.name + ": paths traced", 2.0);
        array<ScaffoldGuide, 2> guides = guides_of(windows);
        vector<NamedBases> named;
        for (const ScaffoldContig& contig : contigs) {
            named.emplace_back(contig.name, contig.bases);
        }
        const PathAligner align = minimap2_aligner(unit.directory, omp_get_max_threads());
        const UnitPathOptions how = path_options(options, unit.assemblies.front().directory);
        // The paths through a graph, of the unit as it stands or grown.
        auto search = [&](const UnitigGraph& graph, const string& about) {
            FoundPaths found{.paths = trace_unit(graph, named, guides, align, how)};
            try {
                if (optional<GrownGuides> grown = grown_to_assembly(graph, named, guides, candidates, align)) {
                    UnitPaths moved = trace_unit(graph, named, grown->guides, align, how);
                    const bool better = better_paths(PoolPaths{.units = {moved}, .cost = moved.cost},
                                                     PoolPaths{.units = {found.paths}, .cost = found.paths.cost});
                    report << about << " site " << label
                           << growth_text(grown->moves, guides, better, moved.cost, found.paths.cost) << endl;
                    if (better) {
                        found = FoundPaths{.paths = std::move(moved), .moves = grown->moves};
                    }
                }
            } catch (const std::exception& error) {
                // The paths of the unit as it stands are still good.
                report << about << ": not looked at grown: " << reason_of(error) << endl;
                ++failures;
            }
            return found;
        };
        const string about = "[vg call] assembly unit " + unit.name;
        try {
            const UnitigGraph& assembled = unit.assemblies.front().result.unitigs;
            TailGraphs graphs = unit.trimmed->of(assembled, [&]() {
                return tails_left_off(assembled, align, unit.directory, how, options.hifi, about, report, failures);
            });
            chosen = search(graphs.graph, about);
            report << overlap_lines(paths.unlinked, about);
            open_sets = std::move(graphs.with_open);
            for (const TailJoins& joins : open_sets) {
                with_open.emplace_back();
                const string set = about + " with open joins " + std::to_string(with_open.size());
                const auto start = std::chrono::steady_clock::now();
                try {
                    with_open.back() = search(without_tails(assembled, joins), set);
                    report << set << ": looked for in " << since(start) << endl;
                } catch (const std::exception& error) {
                    report << set << ": " << reason_of(error) << endl;
                    ++failures;
                }
            }
        } catch (const std::exception& error) {
            report << "[vg call] assembly unit " << unit.name << ": " << reason_of(error) << endl;
            paths.declined = "not_aligned";
            ++failures;
        }
    }
    bool unopposed = false;
    if (!with_open.empty()) {
        if (const optional<OpenSet> best = best_with_open(parts, selected, members, windows, chosen, with_open, run_tasks,
                                                         "[vg call] assembly unit " + unit.name + " site " + label,
                                                         report)) {
            unopposed = !paths.declined.empty();
            chosen = std::move(*with_open[best->best]);
            mark_near_sets(chosen.paths, unit.assemblies.front().result.unitigs, open_sets, best->best, best->near,
                           "[vg call] assembly unit " + unit.name + " site " + label, report);
        }
    }
    if (with_pool && paths.open_shared > 0) {
        // Another unit could as well have a stretch of these alleles, so they do not say what
        // is on one strand on both sides of it.
        for (optional<ScaffoldedAllele>& allele : paths.alleles) {
            if (allele) {
                allele->one_piece = false;
            }
        }
    }
    const bool taken = paths.declined.empty();
    if (taken) {
        restate_fills(parts, windows, paths.alleles, moves);
        lengths = keep_run_lengths(parts, selected, crossed, windows, paths.alleles, moves);
    }
    if (taken) {
        ++counts.traced;
        counts.one_path += paths.one_path;
        counts.run_lengths += lengths;
    } else {
        ++counts.untraced[paths.declined];
    }
    std::ostringstream detail;
    detail << std::fixed << std::setprecision(1) << "result="
           << (!taken ? paths.declined : paths.one_path ? "one-path" : "taken")
           << ";worst=" << paths.worst << ";unused="
           << std::setprecision(3) << paths.unused << ";cost=" << paths.cost << ";next=";
    if (std::isfinite(paths.margin)) {
        detail << paths.margin;
    } else {
        detail << '.';
    }
    detail << ";joins=" << paths.joins << ";open-phase=" << paths.open_phase << ";open-order="
           << paths.open_order << ";open-unitigs=" << paths.open_unitigs << ',' << paths.open_bases;
    if (with_pool) {
        detail << ";open-shared=" << paths.open_shared << ',' << paths.open_shared_bases;
    }
    if (!paths.proved) {
        detail << ";unproved;least=" << paths.least << ";gap=" << paths.cost - paths.least;
    }
    detail << ";left-unitigs=" << paths.left_unitigs << ',' << paths.left_bases;
    for (size_t k = 0; k < paths.apart.size(); ++k) {
        detail << (k == 0 ? ";apart=" : ",") << paths.apart[k].first << ':' << paths.apart[k].second;
    }
    if (taken && (paths.left_out[0] > 0 || paths.left_out[1] > 0)) {
        detail << ";left-out=" << paths.left_out[0] << ',' << paths.left_out[1];
    }
    for (size_t k = 0; k < paths.bare_ends.size(); ++k) {
        // The strand, the end of the chromosome, and how far on the nearest telomere is.
        const UnitPaths::BareEnd& end = paths.bare_ends[k];
        detail << (k == 0 ? ";no-telomere=" : ",") << end.strand << (end.side == 0 ? ":start:" : ":end:");
        if (end.to_telomere) {
            detail << *end.to_telomere;
        } else {
            detail << (end.telomeres == 0 ? "none" : "apart");
        }
    }
    report << "[vg call] assembly: contig graph at " << label
           << (unit.divergent ? " (divergent unit)" : unit.repeat ? " (repeat unit)" : "")
           << ' ' << detail.str() << ";runs=" << lengths.same << ',' << lengths.taken << ','
           << lengths.left << endl;
    if (taken) {
        report << open_lines(paths, "[vg call] assembly unit " + unit.name + " site " + label);
    }
    const size_t marks = counts.unused.size();
    mark(parts, *selected.top_level[members.front()], *selected.top_level[members.back()],
         MarkKind::unit_path, detail.str(), counts);
    if (!taken) {
        Scaffolding scaffolded = scaffold(parts, selected, contigs, label, members, windows);
        counts.run_lengths += keep_run_lengths(parts, selected, crossed, windows, scaffolded.result.alleles);
        return scaffolded;
    }
    Scaffolding traced{.label = label, .members = members, .windows = &windows};
    traced.result.alleles = std::move(paths.alleles);
    traced.traced = true;
    for (optional<ScaffoldedAllele>& allele : traced.result.alleles) {
        if (allele) {
            allele->is_path = true;
        }
    }
    for (int side = 0; side < 2; ++side) {
        if (moves[side]) {
            traced.result.moves[side] = ScaffoldBoundMove{.pair = *moves[side]};
            traced.candidates = candidates;
        }
    }
    traced.one_path = paths.one_path;
    traced.unopposed = unopposed;
    traced.unused = paths.unused;
    traced.run_lengths = lengths;
    if (counts.unused.size() > marks) {
        traced.mark = marks;
    }
    return traced;
}

void AssemblyProposer::finish(const Parts& parts, const vector<StagedSite*>& sites, Unit& unit,
                              const Selected& selected, vector<SiteProposals>& proposed,
                              const function<void(SiteProposals&)>& build, AssemblyCounts& counts,
                              ostream& report,
                              const RealignRunner& run_tasks, PoolAlleles* pool) const {
    // The haplotype contigs of an assembly of all the unit's reads, or the primary contigs of
    // each strand's, which serve that strand.
    vector<ScaffoldContig> contigs;
    bool ran = false;
    unit.alleles.clear();
    for (const Assembly& assembly : unit.assemblies) {
        if (!assembly.result.error.empty()) {
            // The unit's sites have no allele from this assembly, as `finish_pool` has reported.
            continue;
        }
        ran = true;
        if (!assembly.strand) {
            for (int haplotype = 0; haplotype < 2; ++haplotype) {
                for (const auto& [name, bases] : assembly.result.haplotypes[haplotype]) {
                    contigs.push_back(ScaffoldContig{
                        .name = "hap" + std::to_string(haplotype + 1) + ":" + name,
                        .bases = bases, .strand = nullopt});
                }
            }
        } else {
            for (const auto& [name, bases] : assembly.result.primary) {
                contigs.push_back(ScaffoldContig{
                    .name = "strand" + std::to_string(*assembly.strand) + ":" + name,
                    .bases = bases, .strand = assembly.strand});
            }
        }
    }
    // Each site's strands' alleles, scaffolded from the unit's contigs, and those across the
    // unit's run, last.
    if (ran) {
        ++counts.units_assembled;
        if (!pool || !std::exchange(pool->counted, true)) {
            counts.contigs += contigs.size();
        }
        counts.unit_lines.push_back(
            sites[unit.members.front()]->id + " " + std::to_string(unit.members.size())
            + " sites: " + std::to_string(contigs.size()) + " haplotype contigs; "
            + (unit.spanned ? "a read spans the unit" : "no read spans the unit")
            + (unit.unseparated ? "; strands not separable, assembled together" : "")
            + (unit.pooled ? "; pooled" : ""));
    }
    // A site or run is counted where its scaffold is used, once, as first scaffolded (the bound
    // moves a growth tries): a unit's sites only where its run is not made one site.
    vector<Scaffolding> done;
    optional<Scaffolding> across;
    auto count_used = [&](size_t candidates_stopped, const ScaffoldCounters& scaffolded) {
        counts.candidates_stopped += candidates_stopped;
        add_counters(counts.scaffolder, scaffolded);
    };
    auto scaffolded = [&](const vector<ScaffoldContig>& from, const string& label,
                          const vector<size_t>& members, const unordered_set<size_t>& crossed,
                          const array<optional<Window>, 2>& windows) {
        Scaffolding made = scaffold(parts, selected, from, label, members, windows);
        made.run_lengths = keep_run_lengths(parts, selected, crossed, windows, made.result.alleles);
        return made;
    };
    auto alleles_of = [&](const string& label, const vector<size_t>& members,
                          const unordered_set<size_t>& crossed,
                          const array<optional<Window>, 2>& windows, bool by_graph) {
        if (!ran) {
            return Scaffolding{.label = label, .members = members, .windows = &windows};
        }
        if (by_graph) {
            return trace(parts, selected, unit, contigs, label, members, crossed, windows, counts,
                         report, run_tasks);
        }
        return scaffolded(contigs, label, members, crossed, windows);
    };
    // Whether the paths' alleles, of which none is proposed, are left for the scaffolder's: where one
    // could not be placed, but not over the copies of a repeat, where the scaffolder's say less.
    auto left_to_scaffolder = [&](const Scaffolding& one, bool refused, const char* why) {
        if (!one.traced || !refused) {
            return false;
        }
        --counts.traced;
        ++counts.untraced[why];
        counts.one_path -= one.one_path;
        counts.run_lengths -= one.run_lengths;
        if (one.mark) {
            string& reason = counts.unused[*one.mark].reason;
            reason = "result=" + string(why) + reason.substr(std::min(reason.find(';'), reason.size()));
        }
        return true;
    };
    const bool graph_first = options.builder == AlleleBuilder::graph;
    auto position = [&](size_t t) {
        return (size_t)(std::ranges::find(unit.top_members, t) - unit.top_members.begin());
    };
    bool run_made = false;
    if (unit.span) {
        // The unit as one site across its run, which is proposed where it keeps an allele and is
        // made; across the run grown to where the scaffolder moved its bounds, where it can be.
        const Span& span = *unit.span;
        const unordered_set<size_t> crossed(span.run.crossed.begin(), span.run.crossed.end());
        vector<const array<optional<Window>, 2>*> windows;
        for (const array<optional<Window>, 2>& both : unit.windows) {
            windows.push_back(&both);
        }
        optional<SpanRefusal> why;
        unique_ptr<Span> grown;
        // As first scaffolded, before a growth not made scaffolds it again.
        ScaffoldCounters counted;
        for (bool by_graph = graph_first; ; by_graph = false) {
            across = alleles_of(span.label, span.run.members, crossed, span.windows, by_graph);
            counted = across->result.counters;
            const bool moved = across->result.moves[0] || across->result.moves[1];
            grown = grow(parts, unit, selected, contigs, *across,
                         unit.windows[position(span.run.members.front())],
                         unit.windows[position(span.run.members.back())], windows, proposed, build,
                         counts, report, run_tasks);
            if (!grown && moved && left_to_scaffolder(*across, true, "not_grown")) {
                continue;
            }
            bool refused = false;
            PathCheck check{.scaffolded = [&]() {
                return scaffolded(contigs, span.label, span.run.members, crossed, span.windows)
                    .result.alleles;
            }, .unopposed = across->unopposed};
            why = grown ? nullopt
                        : file_run(parts, unit, span, across->result, proposed, build, counts,
                                   report, run_tasks, &refused,
                                   across->traced ? &check : nullptr);
            if (!left_to_scaffolder(*across, check.worse, "worse")
                && !left_to_scaffolder(*across, why == SpanRefusal::not_made, "not_made")
                && !left_to_scaffolder(*across, why == SpanRefusal::none_kept && refused
                                                    && !unit.repeat, "refused")) {
                break;
            }
        }
        const Span& made = grown ? *grown : span;
        if (!why) {
            run_made = true;
            count_used(across->candidates_stopped, counted);
            ++counts.merged;
            counts.run_sites += made.run.members.size();
            counts.between += std::ranges::count_if(span.run.members, [&](size_t t) {
                return std::ranges::find(unit.top_members, t) == unit.top_members.end();
            });
            unit.claimed.insert(made.run.members.begin(), made.run.members.end());
        } else {
            ++counts.apart[(size_t)*why];
            if (across->traced) {
                // Its paths have no large indel anywhere across it, so none of its sites has one.
                run_made = true;
                mark(parts, *span.sites.front(), *span.sites.back(), MarkKind::assembly_dropped,
                     "dropped", counts);
            }
            if (options.report) {
                report << "[vg call] assembly unit " << unit.name << " site " << span.label
                       << ": " << (*why == SpanRefusal::none_kept ? "no allele kept" : "not made")
                       << ", so its lines above are not counted and its snarls are "
                       << (across->traced ? "left as called" : "proposed one by one") << endl;
            }
        }
    }
    for (size_t k = 0; k < unit.members.size() && !run_made; ++k) {
        done.push_back(alleles_of(sites[unit.members[k]]->id, {unit.top_members[k]}, {},
                                  unit.windows[k], graph_first));
    }
    // The contigs each site is scaffolded from: all the unit's, unless the flank partition takes
    // some away.
    vector<vector<ScaffoldContig>> site_contigs(unit.members.size(), contigs);
    if (ran && options.partition && unit.members.size() > 1 && !run_made) {
        site_contigs = rescaffold_apart(parts, selected, sites, unit, contigs, done, counts);
    }
    for (size_t k = 0; k < unit.members.size() && !run_made; ++k) {
        const StagedSite& site = *sites[unit.members[k]];
        count_used(done[k].candidates_stopped, done[k].result.counters);
        const bool moved = done[k].result.moves[0] || done[k].result.moves[1];
        if (grow(parts, unit, selected, site_contigs[k], done[k], unit.windows[k], unit.windows[k],
                 {&unit.windows[k]}, proposed, build, counts, report, run_tasks)) {
            continue;
        }
        if (moved && left_to_scaffolder(done[k], true, "not_grown")) {
            done[k] = scaffolded(site_contigs[k], done[k].label, done[k].members, {},
                                 unit.windows[k]);
            --k;
            continue;
        }
        string why_none;
        array<bool, 2> refused{false, false};
        const array<size_t, 8> strands_before = strand_counts(counts);
        const size_t alleles_before = unit.alleles.size();
        PathCheck check{.scaffolded = [&]() {
            return scaffolded(site_contigs[k], done[k].label, done[k].members, {},
                              unit.windows[k]).result.alleles;
        }, .unopposed = done[k].unopposed};
        vector<AlleleProposal> proposals = propose_strands(
            parts, unit.name, site.id, {&site},
            parts.sites->get_site_start(site.net), parts.sites->get_site_end(site.net),
            unit.windows[k], done[k].result.alleles, counts, unit.alleles, report, run_tasks,
            &why_none, &refused, done[k].traced ? &check : nullptr, unit.divergent);
        if (proposals.empty()
            && (left_to_scaffolder(done[k], check.worse, "worse")
                || left_to_scaffolder(done[k], (refused[0] || refused[1]) && !unit.repeat, "refused"))) {
            set_strand_counts(counts, strands_before);
            unit.alleles.resize(alleles_before);
            done[k] = scaffolded(site_contigs[k], done[k].label, done[k].members, {},
                                 unit.windows[k]);
            --k;
            continue;
        }
        if (!proposals.empty()) {
            unit.claimed.insert(unit.top_members[k]);
            proposed.push_back(SiteProposals{.run = SiteRun{{unit.top_members[k]}, {}},
                                             .proposals = std::move(proposals),
                                             .refused = refused});
        } else if (ran) {
            mark(parts, site, site, MarkKind::assembly_dropped, why_none, counts);
        }
    }
    // Each site proposed on its own is made here too, and one that is not made is left out, to
    // go to read consensus. A run made one site is made already.
    for (SiteProposals& one : proposed) {
        if (!one.site) {
            build(one);
            if (!one.site && ran) {
                const StagedSite& site = *selected.top_level[one.run.members.front()];
                mark(parts, site, site, MarkKind::assembly_dropped, "not_made", counts);
            }
        }
    }
    std::erase_if(proposed, [](const SiteProposals& one) { return !one.site; });
    if (ran && !pool) {
        note_left_out(unit.name, contigs, unit.alleles, counts);
    } else if (ran) {
        // A contig is left out where no unit of the pool uses it.
        std::ranges::copy(unit.alleles, std::back_inserter(pool->alleles));
        if (--pool->left == 0) {
            note_left_out(pool->name, contigs, pool->alleles, counts);
        }
    }
    if (unit.directory.empty()) {
        return;
    }
    if (!options.keep_directory.empty()) {
        // Keep the assembler's work, with each site strand's guide, its bases before, at and
        // after the site as the scaffolder sees them, the bound pairs offered, and the allele
        // scaffolded for it, with where each stretch of the allele comes from and the bounds on
        // the guide it replaces. A unit made one site has its run last.
        ofstream fasta(unit.directory + "/site_strands.fa");
        ofstream alleles(unit.directory + "/site_alleles.fa");
        ofstream provenance(unit.directory + "/site_alleles.prov");
        ofstream pairs(unit.directory + "/site_pairs.tsv");
        if (across) {
            done.push_back(std::move(*across));
        }
        for (const Scaffolding& one : done) {
            if (one.windows == nullptr) {
                continue;
            }
            for (const ScaffoldBoundPair& pair : one.pairs) {
                pairs << pair[0] << '\t' << pair[1] << '\t' << one.label << '\n';
            }
            for (int strand = 0; strand < 2; ++strand) {
                const string label = one.label + "_strand" + std::to_string(strand);
                if (const optional<Window>& window = (*one.windows)[strand]) {
                    fasta << '>' << label << "_before\n" << window->guide_before << '\n'
                          << '>' << label << "_called\n" << called_bases(window->steps) << '\n'
                          << '>' << label << "_after\n" << window->guide_after << '\n';
                }
                if (const optional<ScaffoldedAllele>& allele = one.result.alleles[strand]) {
                    alleles << '>' << label << '\n' << allele->bases << '\n';
                    for (const ScaffoldInterval& stretch : allele->provenance) {
                        provenance << label << '\t' << stretch.from << '\t' << stretch.to << '\t'
                                   << (stretch.from_contig ? "contig" : "fill") << '\t'
                                   << stretch.source << '\t' << stretch.source_from + stretch.source_cut << '\t'
                                   << stretch.source_to + stretch.source_cut << '\t' << allele->start << '\t'
                                   << allele->end << '\n';
                    }
                }
            }
        }
        fasta.close();
        alleles.close();
        provenance.close();
        pairs.close();
        const string kept = options.keep_directory + "/" + unit.name;
        std::error_code error;
        std::filesystem::create_directories(options.keep_directory, error);
        std::filesystem::copy(unit.directory, kept,
                              std::filesystem::copy_options::recursive
                                  | std::filesystem::copy_options::overwrite_existing,
                              error);
        if (error) {
            report << "[vg call] assembly: cannot keep " << unit.directory << " as " << kept
                   << ": " << error.message() << endl;
        }
    }
    // The assembler's work is let go once the unit is proposed, or the last that is made of it.
    if (!unit.directory_shared) {
        temp_file::remove(unit.directory);
    }
}

/// Return what the reads of `region` say of a pair of alleles, by their alignments to each.
static PairFit fit_of(const vector<ReadRecord>& region, const array<shared_ptr<const RealignedReads>, 2>& reads,
                      const PathJoins* joins = nullptr) {
    unordered_set<string_view> by_record;
    for (const ReadRecord& read : region) {
        if (read.mapping_quality >= UNEXPLAINED_MAPQ) {
            by_record.insert(read.name);
        }
    }
    return pair_fit({reads[0].get(), reads[1].get()}, [](const string&) { return true; }, joins,
                    [&](const string& name) { return by_record.contains(name); });
}

optional<AssemblyProposer::OpenSet> AssemblyProposer::best_with_open(
        const Parts& parts, const Selected& selected, const vector<size_t>& members,
        const array<optional<Window>, 2>& windows, const FoundPaths& without, const vector<optional<FoundPaths>>& with,
        const RealignRunner& run_tasks, const string& about, ostream& report) const try {
    // Each pair that differs: which of `with` it is of, or nothing for that without them, and its alleles.
    struct Pair {
        optional<size_t> of;
        array<ScaffoldedAllele, 2> alleles;
        array<string, 2> bases;
        double cost = 0;
    };
    report << about << ": of the paths with " << with.size() << " sets of joins that reads leave open, ";
    const string& declined = without.paths.declined;
    if (!declined.empty() && declined != "nopath") {
        report << "none are taken, decided by " << choose_open(declined, nullopt, {}).by << endl;
        return nullopt;
    }
    vector<Pair> pairs;
    for (size_t i = 0; i <= with.size(); ++i) {
        const FoundPaths* found = i == 0 ? &without : with[i - 1] ? &*with[i - 1] : nullptr;
        if (found == nullptr || !found->paths.declined.empty() || !found->paths.alleles[0] || !found->paths.alleles[1]) {
            continue;
        }
        array<optional<ScaffoldedAllele>, 2> restated = found->paths.alleles;
        restate_fills(parts, windows, restated, found->moves);
        pairs.push_back(Pair{.alleles = {std::move(*restated[0]), std::move(*restated[1])},
                             .cost = found->paths.cost});
        if (i > 0) {
            pairs.back().of = i - 1;
        }
    }
    auto name = [](const Pair& pair) {
        return pair.of ? "with open joins " + std::to_string(*pair.of + 1) : string("without them");
    };
    if (pairs.empty() || (pairs.size() == 1 && !pairs[0].of)) {
        report << "none are taken, as there are none" << endl;
        return nullopt;
    }
    // The pairs are put in the same stretch of the strands, as their bounds can have moved apart.
    array<array<size_t, 2>, 2> site;
    for (int strand = 0; strand < 2; ++strand) {
        const Window& window = *windows[strand];
        const string strand_bases = window.guide_before + called_bases(window.steps) + window.guide_after;
        size_t start = strand_bases.size(), end = 0;
        for (const Pair& pair : pairs) {
            start = std::min(start, pair.alleles[strand].start);
            end = std::max(end, pair.alleles[strand].end);
        }
        const size_t from = start - std::min(start, window.before.size());
        const size_t to = std::min(strand_bases.size(), end + window.after.size());
        site[strand] = {start - from, to - end};
        for (Pair& pair : pairs) {
            const ScaffoldedAllele& allele = pair.alleles[strand];
            pair.bases[strand] = strand_bases.substr(from, allele.start - from) + allele.bases
                                 + strand_bases.substr(allele.end, to - allele.end);
        }
    }
    // Of pairs that are the same the first is kept, and so that without the joins.
    vector<Pair> differing;
    for (Pair& pair : pairs) {
        if (std::ranges::none_of(differing, [&](const Pair& other) { return other.bases == pair.bases; })) {
            differing.push_back(std::move(pair));
        }
    }
    if (differing.size() == 1) {
        report << (differing[0].of ? "all are the same, and there are none without them, so they are taken"
                                   : "all are the same as without them")
               << endl;
        return differing[0].of ? optional<OpenSet>(OpenSet{.best = *differing[0].of}) : nullopt;
    }
    vector<const StagedSite*> scored;
    for (const size_t member : members) {
        scored.push_back(selected.top_level[member]);
    }
    const auto aligning = std::chrono::steady_clock::now();
    const vector<ReadRecord> region = region_of(parts, scored, windows);
    // What could not be aligned, whose lines follow the one that compares the pairs.
    std::ostringstream failed;
    auto fit = [&](Pair& pair) -> optional<PairFit> {
        // The reads are held as aligned to one pair at a time, as they take much memory.
        vector<RealignTarget> targets;
        for (int strand = 0; strand < 2; ++strand) {
            const size_t size = pair.bases[strand].size();
            targets.push_back({.bases = std::move(pair.bases[strand]), .site_from = site[strand][0],
                               .site_to = size - site[strand][1]});
        }
        const vector<shared_ptr<RealignedReads>> reads = reads_on(std::move(targets), region, run_tasks, about, failed);
        if (reads.size() != 2) {
            return nullopt;
        }
        PairFit found = fit_of(region, {reads[0], reads[1]});
        for (const ScaffoldedAllele& allele : pair.alleles) {
            found.unspanned += allele.fill_bases;
        }
        report << name(pair) << " have " << found.unexplained << " places that neither allele has, "
               << found.unspanned << " bases that no read runs through or filled in, " << found.placed
               << " reads placed, score " << found.score << " and path cost " << pair.cost << "; ";
        return found;
    };
    // That without the joins is the first, where there is one.
    const size_t first = differing[0].of ? 0 : 1;
    const optional<PairFit> as_it_is = first == 1 ? fit(differing[0]) : nullopt;
    vector<optional<PairFit>> fits;
    for (size_t i = first; i < differing.size(); ++i) {
        fits.push_back(fit(differing[i]));
    }
    report << "aligned in " << since(aligning) << "; ";
    const OpenChoice choice = choose_open(declined, as_it_is, fits);
    for (size_t i = 0; i < choice.against.size(); ++i) {
        report << name(differing[first + i]) << (choice.against[i].other ? " better" : " not better")
               << " than without by " << choice.against[i].by << ", by " << reads_more(*fits[i], *as_it_is)
               << " reads' mean score; ";
    }
    report << "so " << (choice.best ? "those " + name(differing[first + *choice.best]) : string("none"))
           << " are taken, decided by " << choice.by;
    if (!choice.best) {
        report << endl << failed.str();
        return nullopt;
    }
    optional<double> next;
    for (size_t i = 0; i < fits.size(); ++i) {
        if (i != *choice.best && (choice.against.empty() || choice.against[i].other)) {
            const double more = reads_more(*fits[*choice.best], *fits[i]);
            next = next ? std::min(*next, more) : more;
        }
    }
    if (next) {
        report << ", by " << *next << " reads' mean score more than the next";
    }
    report << endl << failed.str();
    OpenSet chosen{.best = *differing[first + *choice.best].of};
    for (const size_t i : choice.near) {
        chosen.near.push_back(*differing[first + i].of);
    }
    return chosen;
} catch (const std::exception& error) {
    // The paths without them are still good.
    report << "none are taken, as they could not be compared: " << reason_of(error) << endl;
    ++failures;
    return nullopt;
}

vector<AlleleProposal> AssemblyProposer::propose_strands(
        const Parts& parts, const string& unit_name, const string& label,
        const vector<const StagedSite*>& scored, const handle_t& start, const handle_t& end,
        const array<optional<Window>, 2>& both,
        const array<optional<ScaffoldedAllele>, 2>& scaffolded, AssemblyCounts& counts,
        vector<ScaffoldedAllele>& offered, ostream& report,
        const RealignRunner& run_tasks, string* why_none, array<bool, 2>* refused,
        PathCheck* check, bool any_change) const {
    const PathPositionHandleGraph& graph = *parts.graph;
    vector<AlleleProposal> proposals;
    if (refused != nullptr) {
        *refused = {false, false};
    }
    StageTimer timed("unit " + unit_name + ": alleles placed", 2.0);
    // Each strand's allele and where it is placed on the strand's called walk.
    array<optional<Placement>, 2> placements;
    string alleles[2];
    // What each strand is called as, and filed with where it has no proposal.
    array<string, 2> as_filed;
    // Whether each strand's allele differs from the bases it is called as.
    array<bool, 2> differs{false, false};
    for (int strand = 0; strand < 2; ++strand) {
        if (!both[strand]) {
            continue;
        }
        const Window& window = *both[strand];
        const string& called = (as_filed[strand] = as_called(parts, window).bases);
        // An allele no contig gives a base is not proposed.
        const optional<ScaffoldedAllele>& built = scaffolded[strand];
        const bool assembled = built && built->contig_bases > 0;
        optional<Placement> placed;
        if (assembled) {
            count_joins(*built, counts);
            offered.push_back(*built);
            placed = place_on_called_walk(graph, window.walk, start, end, built->bases);
        }
        if (options.report) {
            report << "[vg call] assembly unit " << unit_name << " site " << label
                 << " strand " << strand << ": before " << window.before.size() << " called "
                 << called.size() << " after " << window.after.size() << " contigs ";
            if (built && !built->contigs.empty()) {
                for (size_t i = 0; i < built->contigs.size(); ++i) {
                    report << (i == 0 ? "" : ",") << built->contigs[i];
                }
                report << " junctions ";
                for (size_t i = 0; i < built->junctions.size(); ++i) {
                    report << (i == 0 ? "" : ",") << junction_name(built->junctions[i]);
                }
            } else {
                report << "none";
            }
            report << " contig-bases " << (built ? built->contig_bases : 0) << " fill-bases "
                 << (built ? built->fill_bases : 0) << " allele "
                 << (assembled ? std::to_string(built->bases.size()) : string("none")) << ' '
                 << (placed ? "placed" : "refused");
            if (built && built->uncalled_reference + built->uncalled_shortest > 0) {
                report << "; its fills cross sites with no call, " << built->uncalled_reference
                       << " as the reference does and " << built->uncalled_shortest
                       << " that it does not cross by the shortest walk" << (built->uncalled_notes.empty() ? "" : ":")
                       << built->uncalled_notes;
            }
            report << endl;
        }
        if (!placed) {
            ++counts.refused;
            if (refused != nullptr) {
                (*refused)[strand] = true;
            }
        } else {
            ++counts.alleles;
            differs[strand] = built->bases != called;
            alleles[strand] = built->bases;
            placements[strand] = std::move(placed);
        }
    }
    const array<bool, 2> kept = strands_to_propose(placements, differs, any_change);
    if (options.report) {
        for (int strand = 0; strand < 2; ++strand) {
            if (placements[strand]) {
                report << "[vg call] assembly unit " << unit_name << " site " << label
                     << " strand " << strand << ": "
                     << (kept[strand] ? "kept" : "dropped")
                     << (differs[strand] ? "" : " same-as-called") << endl;
            }
        }
    }
    const bool links_flanks = placements[0] && placements[1] && scaffolded[0]->one_piece
                              && scaffolded[1]->one_piece;
    for (int strand = 0; strand < 2; ++strand) {
        if (!placements[strand]) {
            continue;
        }
        if (!kept[strand]) {
            ++counts.dropped;
            continue;
        }
        ++counts.kept;
        // The stretches of the allele no contig gives, which keep the called bases.
        AlleleFill fill{.length = alleles[strand].size()};
        for (const ScaffoldInterval& stretch : scaffolded[strand]->provenance) {
            if (stretch.from_contig || stretch.to <= stretch.from) {
                continue;
            }
            if (!fill.stretches.empty() && fill.stretches.back().second == stretch.from) {
                fill.stretches.back().second = stretch.to;
            } else {
                fill.stretches.emplace_back(stretch.from, stretch.to);
            }
        }
        proposals.push_back(AlleleProposal{.strand = strand,
                                           .allele = std::move(alleles[strand]),
                                           .assembled = true, .fill = std::move(fill),
                                           .links_flanks = links_flanks,
                                           .walk = both[strand]->walk,
                                           .edits = std::move(placements[strand]->edits)});
    }
    if (!proposals.empty() && !options.no_realign) {
        timed.next("unit " + unit_name + ": reads gathered");
        const vector<ReadRecord> region = region_of(parts, scored, both);
        timed.next("unit " + unit_name + ": reads realigned");
        const string about = "[vg call] assembly unit " + unit_name + " site " + label;
        realign(both, region, proposals, counts, run_tasks, about, report);
        if (!proposals.empty()) {
            // A strand with no proposal has its called allele.
            array<shared_ptr<const RealignedReads>, 2> by_paths;
            for (const AlleleProposal& proposal : proposals) {
                by_paths[proposal.strand] = proposal.realigned;
            }
            bool aligned = true;
            // Whether the paths' alleles were compared with the scaffolder's, as they have to be if `unopposed`.
            bool compared = check == nullptr || !check->unopposed;
            string why_ended;
            for (int strand = 0; strand < 2 && aligned; ++strand) {
                if (!by_paths[strand] && both[strand]) {
                    const vector<shared_ptr<RealignedReads>> called = realigned_to(
                        both, region, {{strand, as_filed[strand]}}, run_tasks, about,
                        report);
                    if (!called.empty()) {
                        by_paths[strand] = called.front();
                    }
                }
                aligned = by_paths[strand] != nullptr;
            }
            if (aligned) {
                // Reads align to what is filled in as called, and that does not make it assembled.
                timed.next("unit " + unit_name + ": fit of the pair");
                array<string, 2> alleles;
                array<size_t, 2> before;
                // Whether both alleles are the paths', and not what a strand is called as.
                bool are_paths = true;
                for (int strand = 0; strand < 2; ++strand) {
                    const auto proposal = std::ranges::find(proposals, strand, &AlleleProposal::strand);
                    alleles[strand] = proposal != proposals.end() ? proposal->allele : as_filed[strand];
                    before[strand] = both[strand]->before.size();
                    are_paths = are_paths && scaffolded[strand] && scaffolded[strand]->is_path
                                && scaffolded[strand]->bases == alleles[strand];
                }
                PathJoins joins;
                if (are_paths) {
                    joins.shared = shared_stretches({scaffolded[0]->provenance, scaffolded[1]->provenance});
                    joins.crossings = open_crossings({scaffolded[0]->provenance, scaffolded[1]->provenance});
                    for (vector<PhaseBreak>* places : {&joins.shared, &joins.crossings}) {
                        for (PhaseBreak& stretch : *places) {
                            for (int strand = 0; strand < 2; ++strand) {
                                stretch.stretch[strand].first += before[strand];
                                stretch.stretch[strand].second += before[strand];
                            }
                        }
                    }
                }
                PairFit fit = fit_of(region, by_paths, are_paths ? &joins : nullptr);
                for (const optional<ScaffoldedAllele>& allele : scaffolded) {
                    fit.unspanned += allele ? allele->fill_bases : 0;
                }
                const auto breaks = make_shared<const PairBreaks>(breaks_of(fit.breaks, alleles, before));
                for (AlleleProposal& proposal : proposals) {
                    proposal.links_flanks = breaks->breaks.empty();
                    proposal.breaks = breaks;
                }
                std::ostringstream line;
                line << "[vg call] assembly unit " << unit_name << " site " << label << ": the reads"
                     << " agree on what neither path's allele has at " << fit.unexplained
                     << " places in " << UNEXPLAINED_WINDOW << " bases, " << fit.unspanned
                     << " bases no read runs through or filled in, " << breaks->breaks.size()
                     << " places no read links across, " << fit.placed << " reads placed";
                if (check != nullptr && (fit.flawed() || check->unopposed)) {
                    timed.next("unit " + unit_name + ": the scaffolder's alleles");
                    const array<optional<ScaffoldedAllele>, 2> others = check->scaffolded();
                    vector<pair<int, string>> alleles;
                    for (int strand = 0; strand < 2; ++strand) {
                        alleles.emplace_back(strand, others[strand] && others[strand]->contig_bases > 0
                                                         ? others[strand]->bases
                                                         : as_filed[strand]);
                    }
                    const vector<shared_ptr<RealignedReads>> reads = realigned_to(both, region, alleles,
                                                                                  run_tasks, about, report);
                    if (reads.size() == 2) {
                        PairFit other = fit_of(region, {reads[0], reads[1]});
                        other.assembled = std::ranges::any_of(others, [](const optional<ScaffoldedAllele>& allele) {
                            return allele && allele->contig_bases > 0;
                        });
                        for (int strand = 0; strand < 2; ++strand) {
                            other.unspanned += others[strand] && others[strand]->contig_bases > 0
                                                   ? others[strand]->fill_bases
                                                   : alleles[strand].second.size();
                        }
                        PairChoice choice = check->unopposed ? choose_unopposed(fit, other) : choose_pair(other, fit);
                        check->worse = choice.other != check->unopposed;
                        compared = true;
                        line << "; score " << fit.score << " against the scaffolder's " << other.score
                             << ", which has " << other.unexplained << " places and "
                             << other.unspanned << " bases and " << other.placed << " reads placed, so "
                             << (check->worse ? "left to it" : "taken") << ", by " << choice.by;
                    }
                }
                report << line.str() << endl;
                if (!breaks->breaks.empty()) {
                    why_ended = ended_text(*breaks, are_paths ? optional<size_t>(joins.shared.size()) : nullopt, fit);
                }
            }
            if (!compared) {
                check->worse = true;
                report << about << ": there are paths only with joins that reads leave open, and they could not be"
                       << " compared with the scaffolder's alleles, so they are left to those" << endl;
            }
            if (check != nullptr && check->worse) {
                proposals.clear();
            }
            if (!proposals.empty() && !why_ended.empty()) {
                report << "[vg call] assembly unit " << unit_name << " site " << label << why_ended << endl;
            }
            if (!proposals.empty() && proposals.front().links_flanks) {
                report << "[vg call] assembly unit " << unit_name << " site " << label
                       << ": reads link its flanks along its alleles" << endl;
            }
        }
    }
    if (proposals.empty() && why_none != nullptr) {
        // The words of the proposer's report: no strand placed, none kept, or the reads not
        // aligned to those kept.
        const bool placed = placements[0] || placements[1];
        *why_none = !placed ? "refused" : !kept[0] && !kept[1] ? "dropped"
                    : check != nullptr && check->worse ? "worse" : "realign_failed";
    }
    return proposals;
}

void AssemblyProposer::mark(const Parts& parts, const StagedSite& first, const StagedSite& last,
                            MarkKind kind, const string& reason, AssemblyCounts& counts) const {
    if (first.reference.no_reference) {
        return;
    }
    const optional<ReferenceSpan> span =
        reference_span(*parts.graph, parts.sites->get_site_start(first.net),
                       parts.sites->get_site_end(last.net), first.reference.path_name,
                       first.reference.offset);
    if (span) {
        counts.unused.push_back(RegionMark{.path = span->contig, .start = span->start,
                                           .end = span->end, .kind = kind, .reason = reason});
    }
}

vector<shared_ptr<RealignedReads>> AssemblyProposer::realigned_to(
        const array<optional<Window>, 2>& windows, const vector<ReadRecord>& region,
        const vector<pair<int, string>>& alleles, const RealignRunner& run_tasks,
        const string& about, ostream& report) const {
    vector<RealignTarget> targets;
    for (const auto& [strand, allele] : alleles) {
        const Window& window = *windows[strand];
        targets.push_back({.bases = window.before + allele + window.after,
                           .site_from = window.before.size() - window.start_bound,
                           .site_to = window.before.size() + allele.size() + window.end_bound});
    }
    return reads_on(std::move(targets), region, run_tasks, about, report);
}

vector<shared_ptr<RealignedReads>> AssemblyProposer::reads_on(vector<RealignTarget> on, const vector<ReadRecord>& region,
                                                              const RealignRunner& run_tasks, const string& about,
                                                              ostream& report) const {
    vector<string> targets;
    vector<shared_ptr<RealignedReads>> realigned;
    for (RealignTarget& target : on) {
        auto reads = make_shared<RealignedReads>();
        reads->site_from = target.site_from;
        reads->site_to = target.site_to;
        reads->length = target.bases.size();
        targets.push_back(std::move(target.bases));
        reads->by_fit = options.fit_quality;
        realigned.push_back(std::move(reads));
    }
    // The runs of giraffe are handed to `run_tasks`, which gives each its threads.
    RealignParams params{.vg = own_executable().value_or("vg"),
                         .threads = (size_t)std::max(1, omp_get_max_threads()),
                         .batch_reads = realign_batch,
                         .runs_at_once = run_tasks.at_once,
                         .run_tasks = run_tasks.run,
                         .max_chain_predecessors = options.chain_predecessors,
                         .preset = options.hifi ? "hifi" : "r10",
                         .by_fit = options.fit_quality,
                         .keep_failed = options.keep_failed};
    Realigned aligned = realign_reads(targets, region, params);
    if (!aligned.error.empty()) {
        report << about << ": its reads could not be aligned to its alleles: " << aligned.error << endl;
        ++failures;
        return {};
    }
    for (size_t k = 0; k < realigned.size(); ++k) {
        realigned[k]->by_read = std::move(aligned.by_allele[k]);
    }
    return realigned;
}

void AssemblyProposer::realign(const array<optional<Window>, 2>& windows,
                               const vector<ReadRecord>& region,
                               vector<AlleleProposal>& proposals, AssemblyCounts& counts,
                               const RealignRunner& run_tasks, const string& about,
                               ostream& report) const {
    vector<pair<int, string>> alleles;
    for (const AlleleProposal& proposal : proposals) {
        alleles.emplace_back(proposal.strand, proposal.allele);
    }
    const vector<shared_ptr<RealignedReads>> realigned = realigned_to(windows, region, alleles,
                                                                      run_tasks, about, report);
    if (realigned.size() != proposals.size()) {
        // Without the reads aligned to them, the new alleles cannot be scored as the design
        // asks, so the site keeps none.
        ++counts.realign_failed;
        proposals.clear();
        return;
    }
    for (size_t k = 0; k < realigned.size(); ++k) {
        proposals[k].realigned = realigned[k];
    }
}

}

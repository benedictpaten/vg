#include "assembly_report.hpp"
#include "assembly_proposer_internal.hpp"

#include <algorithm>
#include <cstdlib>
#include <cxxabi.h>
#include <iomanip>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <typeinfo>
#include <unordered_set>
#include <vector>

namespace vg::multipass {

using namespace std;

void add_counters(ScaffoldCounters& into, const ScaffoldCounters& more) {
    into.bridges += more.bridges;
    into.bound_moves += more.bound_moves;
    into.far_moves += more.far_moves;
    into.refused_moves += more.refused_moves;
    into.outvoted_bridges += more.outvoted_bridges;
    into.contained += more.contained;
    into.stray_landings += more.stray_landings;
    into.misplaced_flank_landings += more.misplaced_flank_landings;
    into.other_orientation_flank_landings += more.other_orientation_flank_landings;
    into.fold_backs += more.fold_backs;
    into.skipped_bridges += more.skipped_bridges;
    into.skipped_bridge_bases += more.skipped_bridge_bases;
    into.flankless_contigs += more.flankless_contigs;
    into.flankless_bases += more.flankless_bases;
    into.between_contigs += more.between_contigs;
    into.between_bases += more.between_bases;
    into.end_flank_stops += more.end_flank_stops;
    into.contradicted += more.contradicted;
    into.no_anchor += more.no_anchor;
    into.min_anchors += more.min_anchors;
    into.jump += more.jump;
    into.flank_edge += more.flank_edge;
    into.band += more.band;
}

AssemblyCounts& AssemblyCounts::operator+=(const AssemblyCounts& other) {
    sites += other.sites;
    selected += other.selected;
    units += other.units;
    assemblies += other.assemblies;
    contigs += other.contigs;
    units_assembled += other.units_assembled;
    given_up += other.given_up;
    abut_joins += other.abut_joins;
    fill_joins += other.fill_joins;
    fill_bases += other.fill_bases;
    contigs_left_out += other.contigs_left_out;
    partition_rescaffolds += other.partition_rescaffolds;
    left_out_bases += other.left_out_bases;
    unit_lines.insert(unit_lines.end(), other.unit_lines.begin(), other.unit_lines.end());
    alleles += other.alleles;
    kept += other.kept;
    dropped += other.dropped;
    refused += other.refused;
    realign_failed += other.realign_failed;
    programs_failed += other.programs_failed;
    several += other.several;
    merged += other.merged;
    run_sites += other.run_sites;
    between += other.between;
    traced += other.traced;
    one_path += other.one_path;
    for (const auto& [why, times] : other.untraced) {
        untraced[why] += times;
    }
    run_lengths += other.run_lengths;
    for (size_t i = 0; i < apart.size(); ++i) {
        apart[i] += other.apart[i];
    }
    grown += other.grown;
    grown_sites += other.grown_sites;
    for (size_t i = 0; i < growth_refused.size(); ++i) {
        growth_refused[i] += other.growth_refused[i];
    }
    candidates_stopped += other.candidates_stopped;
    unused.insert(unused.end(), other.unused.begin(), other.unused.end());
    add_counters(scaffolder, other.scaffolder);
    short_reads += other.short_reads;
    unphased_edits += other.unphased_edits;
    return *this;
}

void count_joins(const ScaffoldedAllele& allele, AssemblyCounts& counts) {
    counts.abut_joins += std::ranges::count(allele.junctions, ScaffoldJunction::abut);
    counts.fill_joins += std::ranges::count(allele.junctions, ScaffoldJunction::fill);
    counts.fill_bases += allele.fill_bases;
}

void note_left_out(const string& unit, const vector<ScaffoldContig>& contigs,
                   const vector<ScaffoldedAllele>& alleles, AssemblyCounts& counts) {
    // A contig is used under its name with its orientation, `+` or `-`, after it.
    unordered_set<string> used;
    vector<string> bases;
    for (const ScaffoldedAllele& allele : alleles) {
        for (const string& placed : allele.contigs) {
            used.insert(placed.substr(0, placed.size() - 1));
        }
        bases.push_back(allele.bases);
    }
    for (const ScaffoldContig& contig : contigs) {
        if (used.contains(contig.name)) {
            continue;
        }
        const size_t missing = bases_not_in(contig.bases, bases);
        ++counts.contigs_left_out;
        counts.left_out_bases += missing;
        counts.unit_lines.push_back(unit + " contig " + contig.name + " left out: "
                                    + std::to_string(contig.bases.size()) + " bases, "
                                    + std::to_string(missing) + " bases not in either allele");
    }
}

string join_summary(const AssemblyCounts& counts) {
    return "[vg call] assembly: joins: " + std::to_string(counts.abut_joins) + " abut, "
           + std::to_string(counts.fill_joins) + " fill with " + std::to_string(counts.fill_bases)
           + " fill bases; " + std::to_string(counts.contigs_left_out)
           + " contigs left out, with " + std::to_string(counts.left_out_bases)
           + " bases not in either allele; " + std::to_string(counts.partition_rescaffolds)
           + " sites scaffolded again without contigs given to another site";
}

string reason_of(const std::exception& error) {
    if (dynamic_cast<const std::runtime_error*>(&error) != nullptr) {
        return error.what();
    }
    int failed = 0;
    const unique_ptr<char, void (*)(void*)> name(
        abi::__cxa_demangle(typeid(error).name(), nullptr, nullptr, &failed), std::free);
    return string(failed == 0 && name ? name.get() : typeid(error).name()) + ": " + error.what();
}

string since(const std::chrono::steady_clock::time_point& start) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(1)
         << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << " s";
    return text.str();
}

}

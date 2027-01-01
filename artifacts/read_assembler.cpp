#include "read_assembler.hpp"
#include "output_file.hpp"
#include "repeat_content.hpp"
#include "../src/utility.hpp"
#include "../src/statistics.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace vg::multipass {

using namespace std;

/// Return the contigs of the contig GFA `file`, each its name there and its bases, in the order of
/// the file: none where it cannot be read.
static vector<pair<string, string>> gfa_contigs(const string& file) {
    vector<pair<string, string>> contigs;
    ifstream in(file);
    string line;
    while (getline(in, line)) {
        if (line.size() < 2 || line[0] != 'S' || line[1] != '\t') {
            continue;
        }
        const size_t name_end = line.find('\t', 2);
        if (name_end == string::npos) {
            continue;
        }
        const size_t bases_end = line.find('\t', name_end + 1);
        contigs.emplace_back(line.substr(2, name_end - 2),
                             line.substr(name_end + 1, bases_end == string::npos
                                                           ? string::npos
                                                           : bases_end - name_end - 1));
    }
    return contigs;
}

/// Return the unitig graph in the GFA `file`: its unitigs, the overlaps between them that are given as
/// a match alone, and what its reads (the A lines) and their depth (`rd:i:`) say. Where `read_names`
/// is given, it is set to the names of each unitig's reads.
static UnitigGraph gfa_unitigs(const string& file, vector<vector<string>>* read_names = nullptr) {
    UnitigGraph graph;
    unordered_map<string, size_t> place;
    vector<pair<double, size_t>> depths;
    size_t bases = 0, reads = 0, read_bases = 0;
    // Of each unitig, the two least starts of its reads and the two furthest ends.
    vector<array<size_t, 2>> starts, stops;
    ifstream in(file);
    for (string line; getline(in, line);) {
        std::istringstream fields(line);
        string kind, name;
        fields >> kind >> name;
        if (kind == "S") {
            string sequence, tag;
            double depth = 0.0;
            fields >> sequence;
            while (fields >> tag) {
                if (tag.starts_with("rd:i:")) {
                    depth = std::stod(tag.substr(5));
                }
            }
            depths.emplace_back(depth, sequence.size());
            bases += sequence.size();
            place.emplace(name, graph.unitigs.size());
            graph.unitigs.emplace_back(name, std::move(sequence));
            graph.reads.push_back(0);
            starts.push_back({numeric_limits<size_t>::max(), numeric_limits<size_t>::max()});
            stops.push_back({0, 0});
            if (read_names != nullptr) {
                read_names->emplace_back();
            }
        } else if (kind == "A") {
            string strand, read;
            size_t at = 0, from = 0, to = 0;
            const auto unitig = place.find(name);
            if (fields >> at >> strand >> read >> from >> to && unitig != place.end()) {
                ++graph.reads[unitig->second];
                array<size_t, 2>& start = starts[unitig->second];
                start = at < start[0] ? array{at, start[0]} : array{start[0], std::min(start[1], at)};
                array<size_t, 2>& stop = stops[unitig->second];
                const size_t last = at + to - from;
                stop = last > stop[0] ? array{last, stop[0]} : array{stop[0], std::max(stop[1], last)};
                if (read_names != nullptr) {
                    (*read_names)[unitig->second].push_back(read);
                }
                ++reads;
                read_bases += to - from;
            }
        } else if (kind == "L") {
            string from_strand, to_strand;
            UnitigLink link{.from = name};
            char match = 0;
            if (fields >> from_strand >> link.to >> to_strand >> link.overlap >> match && match == 'M') {
                link.from_reverse = from_strand == "-";
                link.to_reverse = to_strand == "-";
                graph.links.push_back(std::move(link));
            }
        }
    }
    for (size_t u = 0; u < graph.unitigs.size(); ++u) {
        const size_t length = graph.unitigs[u].second.size();
        graph.lone.push_back({std::min(starts[u][1], length), length - std::min(stops[u][1], length)});
    }
    // The depth of half of the bases or more is that of one haplotype's reads.
    std::ranges::sort(depths);
    size_t shallower = 0;
    for (const auto& [depth, length] : depths) {
        shallower += length;
        if (2 * shallower >= bases) {
            graph.read_starts = read_bases == 0 ? 0.0 : depth * (double)reads / (double)read_bases;
            break;
        }
    }
    return graph;
}

optional<string> HifiasmAssembler::missing() const {
    if (find_program(program)) {
        return std::nullopt;
    }
    return string(program) + " on PATH";
}

bool HifiasmAssembler::well_under_way(const string& directory) const {
    // hifiasm writes "==> corrected reads for round 1" to its log as its first round of read
    // correction ends.
    ifstream log(directory + "/hifiasm.log");
    string line;
    while (getline(log, line)) {
        if (line.find("corrected reads for round 1") != string::npos) {
            return true;
        }
    }
    return false;
}

AssemblerDatasheet HifiasmAssembler::datasheet() const {
    // The cost is a least-squares fit of the logarithm of hifiasm's CPU time to the logarithm of
    // the read bases and to the share of the reference stretch that is repeated, over the read sets
    // of a whole-genome call with ONT reads. It ranks the costly read sets apart from the rest, but
    // does not order the costliest among themselves. Those have far more high-copy bases in their
    // stretch than any other, so a threshold on these bases, between the two groups, finds them. In
    // each of the times, most of the runs it applies to end. Fit all of them again if hifiasm's
    // version changes its speed, or if the settings asserted here change.
    static_assert(RepeatContent::kmer_length == 31 && RepeatContent::minimizer_window == 50
                      && RepeatContent::repeated_places == 10
                      && RepeatContent::high_copy_places == 100,
                  "hifiasm's numbers were fitted to repeat content measured with these settings");
    return AssemblerDatasheet{.cost_size_power = 1.24,
                              .cost_repeat_factor = 11.0,
                              .far_more_high_copy_bases = 1e6,
                              .lane_after = std::chrono::minutes(10),
                              .short_run_bases = 50e6,
                              .short_run_wait = std::chrono::minutes(5)};
}

size_t assembly_genome_size(size_t bases, double coverage, int copies) {
    if (!(coverage > 0.0) || copies < 2) {
        return 0;
    }
    const double size = (double)bases / (coverage * copies / 2.0);
    return size >= 1.0 && size < 1e15 ? (size_t)std::llround(size) : 0;
}

ReadAssembler::Contigs HifiasmAssembler::assemble(const string& directory, const string& reads,
                                                  int threads, bool haplotypes, size_t genome_size,
                                                  const std::atomic<bool>* stop) const {
    Contigs contigs;
    vector<string> arguments = {program};
    if (!hifi) {
        arguments.emplace_back("--ont");
    }
    arguments.insert(arguments.end(), {"-t", std::to_string(threads), "-f0"});
    if (genome_size > 0) {
        // hifiasm reads a genome size only with a suffix such as k. Given one, it takes the k-mer
        // coverage peak nearest the reads' bases over the genome size.
        std::ostringstream size;
        size << std::fixed << std::setprecision(3) << (double)genome_size / 1000.0 << "k";
        arguments.emplace_back("--hg-size");
        arguments.push_back(size.str());
    }
    arguments.insert(arguments.end(), {"-o", "asm", reads});
    const ExternalProgramResult ran = run_program(ExternalProgram{
        .arguments = arguments,
        .directory = directory, .stdout_file = "hifiasm.out", .stderr_file = "hifiasm.log",
        .stop = stop});
    if (!ran.ok()) {
        contigs.error = ran.error;
        contigs.stopped = ran.stopped;
        return contigs;
    }
    if (haplotypes) {
        contigs.haplotypes[0] = gfa_contigs(directory + "/asm.bp.hap1.p_ctg.gfa");
        contigs.haplotypes[1] = gfa_contigs(directory + "/asm.bp.hap2.p_ctg.gfa");
        contigs.unitigs = gfa_unitigs(directory + "/asm.bp.p_utg.gfa", &contigs.unitig_reads);
    } else {
        contigs.primary = gfa_contigs(directory + "/asm.bp.p_ctg.gfa");
    }
    return contigs;
}

ReadDepth two_copy_read_depth(StagedSiteTable& staged, const EditSnarlDecompositionOverlay& sites) {
    // The number of sites with each read count.
    map<size_t, size_t> sites_with;
    staged.for_each([&sites_with, &sites](const StagedSite& site) {
        if (site.placement.level == 0 && !sites.is_edit(site.net) && site.ploidy == 2
            && !site.genotype.empty() && site.score != nullptr && site.score->n_reads > 0) {
            ++sites_with[site.score->n_reads];
        }
    });
    const SummaryStatistics statistics = summary_statistics(sites_with);
    return ReadDepth{.median = statistics.median, .sites = statistics.number_of_values};
}

AssemblyCoverage assembly_coverage(const optional<double>& given,
                                   const function<ReadDepth()>& measure, size_t min_sites) {
    if (given.has_value()) {
        return AssemblyCoverage{.coverage = *given, .measured = std::nullopt};
    }
    const ReadDepth depth = measure();
    return AssemblyCoverage{.coverage = depth.sites >= min_sites ? depth.median : 0.0,
                            .measured = depth};
}

}

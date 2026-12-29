#include "unit_path.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

#include "../src/utility.hpp"
#include "external_program.hpp"

namespace vg::multipass {

using namespace std;

namespace {

/// The k-mers that sequences are compared by. A difference changes this many of them.
constexpr size_t PATH_KMER = 31;

/// One in this many of the k-mers, by their hash, is kept to find the sequence not used.
constexpr uint64_t KMER_SAMPLE = 16;

/// The bases over whose number the cost of a flank fit is one difference.
constexpr double LENGTH_COST = 1e4;

/// Call `visit` with the place and the code of each k-mer of `bases`, read forwards, and that of
/// its reverse complement. A base other than A, C, G and T counts as an A.
template<typename Visit>
void for_each_kmer(const string& bases, const Visit& visit) {
    constexpr uint64_t mask = (uint64_t(1) << (2 * PATH_KMER)) - 1;
    uint64_t forward = 0, backward = 0;
    for (size_t i = 0; i < bases.size(); ++i) {
        const uint64_t code = bases[i] == 'C' ? 1 : bases[i] == 'G' ? 2 : bases[i] == 'T' ? 3 : 0;
        forward = (forward << 2 | code) & mask;
        backward = backward >> 2 | (3 - code) << (2 * (PATH_KMER - 1));
        if (i + 1 >= PATH_KMER) {
            visit(i + 1 - PATH_KMER, forward, backward);
        }
    }
}

/// Return the sampled k-mers of `bases`, in either orientation alike: where each starts, and its
/// hash.
vector<pair<size_t, uint64_t>> sampled_kmers(const string& bases) {
    vector<pair<size_t, uint64_t>> sampled;
    for_each_kmer(bases, [&](size_t at, uint64_t forward, uint64_t backward) {
        uint64_t hash = std::min(forward, backward);
        hash = (hash ^ hash >> 31) * 0x9E3779B97F4A7C15;
        hash ^= hash >> 29;
        if (hash % KMER_SAMPLE == 0) {
            sampled.emplace_back(at, hash);
        }
    });
    return sampled;
}

}

PathAligner minimap2_aligner(const string& directory, int threads) {
    return [directory, threads](const vector<NamedBases>& queries,
                                const vector<NamedBases>& targets) {
        auto write = [&](const string& name, const vector<NamedBases>& sequences) {
            ofstream out(directory + "/" + name);
            for (const auto& [label, bases] : sequences) {
                out << '>' << label << '\n' << bases << '\n';
            }
            if (!out.flush()) {
                throw std::runtime_error("cannot write " + directory + "/" + name);
            }
        };
        write("path_queries.fa", queries);
        write("path_targets.fa", targets);
        const ExternalProgramResult ran = run_program(ExternalProgram{
            .arguments = {PATH_ALIGNER_PROGRAM, "-cx", "asm5", "--eqx", "--for-only", "-N", "100",
                          "-p", "0.02", "-t", std::to_string(threads), "path_targets.fa",
                          "path_queries.fa"},
            .directory = directory, .stdout_file = "path_hits.paf",
            .stderr_file = "path_hits.log"});
        if (!ran.ok()) {
            throw std::runtime_error(ran.error);
        }
        vector<PathHit> hits;
        ifstream in(directory + "/path_hits.paf");
        for (string line; getline(in, line);) {
            std::istringstream fields(line);
            PathHit hit;
            string strand, field;
            fields >> hit.query >> hit.query_length >> hit.query_from >> hit.query_to >> strand
                   >> hit.target >> hit.target_length >> hit.target_from >> hit.target_to;
            while (fields >> field) {
                if (!field.starts_with("cg:Z:")) {
                    continue;
                }
                size_t length = 0;
                for (const char c : std::string_view(field).substr(5)) {
                    if (c >= '0' && c <= '9') {
                        length = length * 10 + (size_t)(c - '0');
                        continue;
                    }
                    if (c == 'X') {
                        hit.differences += length;
                    } else if ((c == 'I' || c == 'D') && length >= 5) {
                        ++hit.differences;
                    }
                    length = 0;
                }
            }
            hits.push_back(std::move(hit));
        }
        for (const char* name : {"path_queries.fa", "path_targets.fa", "path_hits.paf"}) {
            std::remove((directory + "/" + name).c_str());
        }
        return hits;
    };
}

namespace {

/// The most times the paths take one unitig, both together: once each, or one of them twice.
constexpr int MOST_USES = 2;

/// Tells apart choices that cost the same.
constexpr double TIE = 1e-3;

/// A unitig is like a flank where it has one difference from it in this many bases or fewer.
constexpr size_t FLANK_LIKE = 500;

/// A cost below which two choices are the same.
constexpr double EVEN = 1e-6;

/// The least a unitig left out or shared costs for the flow to be tried without that.
constexpr double WORTH_A_TRY = 5.0;

/// Return the oriented sequence of `at`, twice a sequence's place and one more where it is reversed,
/// read the other way.
constexpr size_t flip(size_t at) {
    return at ^ 1;
}

/// A step from one oriented unitig to another.
struct Step {
    size_t from = 0;
    size_t to = 0;
    double cost = 0.0;
    /// The bases at the start of the second that the first has too.
    size_t overlap = 0;
    /// Whether the assembler links the two.
    bool linked = false;
    /// The contig that gives the bases between the two, oriented, and the stretch of it; or none
    /// where they overlap.
    optional<size_t> contig;
    size_t contig_from = 0;
    size_t contig_to = 0;
};

/// Where a strand's flank ends on an oriented unitig, and what its fit costs. With a contig, that
/// gives the bases between the flank and the unitig.
struct FlankFit {
    size_t unitig = 0;
    double cost = 0.0;
    size_t at = 0;
    optional<size_t> contig;
    size_t contig_from = 0;
    size_t contig_to = 0;
};

/// A strand's path: the flank fits it starts and stops at, and the steps between.
struct Path {
    const FlankFit* start = nullptr;
    vector<Step> steps;
    const FlankFit* stop = nullptr;

    /// Return the oriented unitigs it takes, in order.
    vector<size_t> unitigs() const {
        vector<size_t> taken{start->unitig};
        for (const Step& step : steps) {
            taken.push_back(step.to);
        }
        return taken;
    }
};

/// The cheapest flow through a graph where what an arc costs is a convex function of its flow.
class ConvexFlow {
public:
    explicit ConvexFlow(size_t nodes) : least(nodes), by(nodes), seen(nodes) {}

    /// Add an arc for up to `most` units, the k-th of which costs `price(k)`, never less than the
    /// one before. Return its number.
    size_t add(size_t from, size_t to, vector<double> prices, int flow = 0) {
        arcs.push_back(Arc{from, to, std::move(prices), flow});
        return arcs.size() - 1;
    }

    /// Move units round cycles of arcs for as long as that saves. No flow with as much from and to
    /// each node is cheaper then.
    void improve() {
        while (move_round_a_cycle()) {
        }
    }

    int flow(size_t arc) const { return arcs[arc].flow; }

private:
    struct Arc {
        size_t from = 0;
        size_t to = 0;
        vector<double> prices;
        int flow = 0;
    };

    /// One more unit along an arc, or one fewer.
    struct Move {
        size_t from, to, arc;
        int change;
        double cost;
    };

    bool move_round_a_cycle();

    vector<Arc> arcs;
    vector<double> least;
    vector<size_t> by;
    vector<size_t> seen;
};

bool ConvexFlow::move_round_a_cycle() {
    vector<Move> moves;
    for (size_t a = 0; a < arcs.size(); ++a) {
        const Arc& arc = arcs[a];
        if (arc.flow < (int)arc.prices.size()) {
            moves.push_back(Move{arc.from, arc.to, a, 1, arc.prices[arc.flow]});
        }
        if (arc.flow > 0) {
            moves.push_back(Move{arc.to, arc.from, a, -1, -arc.prices[arc.flow - 1]});
        }
    }
    // Bellman and Ford's search from everywhere at once. The moves that last lowered each node
    // form a cycle only where it costs less than nothing.
    constexpr size_t none = numeric_limits<size_t>::max();
    std::ranges::fill(least, 0.0);
    std::ranges::fill(by, none);
    for (bool lowered = true; lowered;) {
        lowered = false;
        for (size_t m = 0; m < moves.size(); ++m) {
            const Move& move = moves[m];
            if (least[move.from] + move.cost < least[move.to] - EVEN) {
                least[move.to] = least[move.from] + move.cost;
                by[move.to] = m;
                lowered = true;
            }
        }
        std::ranges::fill(seen, none);
        for (size_t start = 0; start < by.size(); ++start) {
            size_t at = start;
            while (by[at] != none && seen[at] == none) {
                seen[at] = start;
                at = moves[by[at]].from;
            }
            if (by[at] == none || seen[at] != start) {
                continue;
            }
            const size_t first = at;
            do {
                const Move& move = moves[by[at]];
                arcs[move.arc].flow += move.change;
                at = move.from;
            } while (at != first);
            return true;
        }
    }
    return false;
}

/// The work of `trace_unit`. An oriented unitig, or contig, is twice its place, and one more where
/// it is reversed.
class UnitTracer {
public:
    UnitTracer(const UnitigGraph& graph, const vector<NamedBases>& contigs,
               const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
               const UnitPathOptions& options);

    UnitPaths run();

private:
    /// Return `sequences`, each forwards and then reversed, its name with `+` or `-` after it.
    static vector<NamedBases> both_ways(const vector<NamedBases>& sequences);

    /// Find the steps between the unitigs.
    void find_steps();

    /// Find where the strands' flanks are on the unitigs, or on contigs that hold an end of one.
    void find_flanks();

    /// Return what it costs for neither path to take each unitig: the reads it is made of, in
    /// proportion to how much of it is not in the flanks, and the
    /// differences it alone has, its sampled 31-mers in no other and not in the flanks over 31.
    vector<double> own_evidence() const;

    /// The cheapest flow of the two paths.
    struct Flow {
        double cost = 0.0;
        /// How often it takes each step, and each unitig.
        vector<int> steps;
        vector<int> unitigs;
        /// Each strand's fit of its flank before the unit and of that after it.
        array<array<const FlankFit*, 2>, 2> ends{};
        /// The dearest step that it takes more often one way round than the other, so that it is
        /// not two paths, if any.
        optional<size_t> uneven;
    };

    /// What is settled of a step: nothing, that it is not taken, or that it is.
    enum class Settled : char { no, out, in };

    /// Return the cheapest flow with the steps that `settled` has in, without those it has out, and
    /// that takes each unitig `most` times or less, or nothing where there is none.
    optional<Flow> cheapest_flow(const vector<Settled>& settled, const vector<int>& most) const;

    /// Return where the end of `flank` at the unit is on `target`, where `hit` aligns the two up to
    /// near it. `side` is 0 for a flank before the unit and 1 for one after it.
    static size_t bound_on(const string& target, const string& flank, const PathHit& hit, int side);

    /// Find the cheapest two paths, one from each strand's flank before the unit and one to each
    /// strand's after it, and the flow that they are. Return whether there are two.
    bool find_paths(array<Path, 2>& paths, Flow& flow) const;

    /// Return whether there is a flow that takes some unitig less often than `flow`.
    bool other_than(const Flow& flow) const;

    /// Return the two paths that `flow` is. Where it is none, return nothing and set `astray` to the
    /// steps of which it should not take one.
    optional<array<Path, 2>> join_steps(const Flow& flow, vector<size_t>& astray) const;

    /// Change the two paths' tails where they meet, for as long as that is better.
    void change_tails(array<Path, 2>& paths) const;

    /// Return the bases of the unitigs that the path takes more than once.
    size_t repeated(const Path& path) const;

    /// Return `step` read the other way.
    Step reverse_of(const Step& step) const;

    /// Return the allele `path` spells for strand `strand`, or nothing where it stops before it
    /// starts.
    optional<ScaffoldedAllele> spell(const Path& path, int strand, vector<size_t>& gaps) const;

    /// Whether the reference path ends on this side, too near for either strand's flank to place a
    /// path by.
    bool at_end(int side) const {
        return std::ranges::all_of(guides, [&](const ScaffoldGuide& guide) {
            return (side == 0 ? guide.path_starts : guide.path_ends)
                   && (side == 0 ? guide.before : guide.after).size() < options.min_overlap;
        });
    }

    /// Take off the end of each allele at the end of a chromosome (`at_end`) the flank there, and
    /// what is past it, where it holds it. The strand has its flank already.
    void drop_flanks(array<optional<ScaffoldedAllele>, 2>& alleles) const;

    /// Add a gap, as a unitig with no bases that any unitig's end is joined to, either way round, for
    /// the reads that go on past that end, and 1.
    void add_gap();

    /// The gap's number among `unitigs`, one way round, where there is one.
    optional<size_t> gap;

    /// At the end of a chromosome (`at_end`), where a path stops short of the
    /// strand's end, put what is called from there on to it, as fill. It is placed by the allele's
    /// end on the called strand, and is `UnitPathOptions::max_bridge` bases or fewer.
    /// Return how much of what is called of each strand there is neither in its allele nor put on to
    /// it.
    array<size_t, 2> fill_ends(array<optional<ScaffoldedAllele>, 2>& alleles) const;

    vector<NamedBases> unitigs;
    const vector<NamedBases> contigs;
    const array<ScaffoldGuide, 2>& guides;
    const PathAligner& align;
    const UnitPathOptions& options;
    const vector<UnitigLink>& links;
    const vector<size_t>& reads;
    /// The starts of one haplotype's reads a base.
    const double read_starts;
    vector<Step> steps;
    /// The stretches of each unitig, read forwards, that are like a strand's flank.
    vector<vector<pair<size_t, size_t>>> in_flanks;
    /// `own_evidence` of each unitig.
    vector<double> own;
    /// The longest overlap of each oriented unitig's end.
    vector<size_t> longest;
    /// The shortest of its links, or 0 where it has none.
    vector<size_t> shortest;
    /// Where a unitig ends (0), or starts (1), on each contig: the place, the bases of the unitig
    /// beyond it, the differences, and the unitig.
    vector<array<vector<tuple<size_t, size_t, size_t, size_t>>, 2>> on_contigs;
    /// Each strand's fits of its flank before the unit and of that after it.
    array<array<vector<FlankFit>, 2>, 2> fits;
    /// What it costs `strand` to have the unitig of `end` at its flank on `side`.
    double fit_cost(int strand, int side, const FlankFit* end) const {
        const auto own = std::ranges::find(fits[strand][side], end->unitig, &FlankFit::unitig);
        return own == fits[strand][side].end() ? numeric_limits<double>::infinity() : own->cost;
    }
};

UnitTracer::UnitTracer(const UnitigGraph& graph, const vector<NamedBases>& contigs,
                       const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
                       const UnitPathOptions& options)
    : unitigs(both_ways(graph.unitigs)), contigs(both_ways(contigs)), guides(guides), align(align),
      options(options), links(graph.links), reads(graph.reads), read_starts(graph.read_starts),
      longest(unitigs.size(), 0), shortest(unitigs.size(), 0), in_flanks(graph.unitigs.size()) {
}

vector<NamedBases> UnitTracer::both_ways(const vector<NamedBases>& sequences) {
    vector<NamedBases> oriented;
    for (const auto& [name, bases] : sequences) {
        oriented.emplace_back(name + "+", bases);
        oriented.emplace_back(name + "-", reverse_complement(bases));
    }
    return oriented;
}

void UnitTracer::find_steps() {
    unordered_map<string, size_t> named;
    for (size_t x = 0; x < unitigs.size(); ++x) {
        named.emplace(unitigs[x].first, x);
    }
    // The links, each both ways round, the longest of each pair.
    map<pair<size_t, size_t>, Step> between;
    for (const UnitigLink& link : links) {
        const auto from = named.find(link.from + (link.from_reverse ? "-" : "+"));
        const auto to = named.find(link.to + (link.to_reverse ? "-" : "+"));
        if (from == named.end() || to == named.end()
            || link.overlap >= std::min(unitigs[from->second].second.size(),
                                        unitigs[to->second].second.size())) {
            continue;
        }
        for (const auto& [x, y] : {pair(from->second, to->second),
                                   pair(flip(to->second), flip(from->second))}) {
            Step& step = between[{x, y}];
            step.from = x;
            step.to = y;
            step.linked = true;
            step.overlap = std::max(step.overlap, link.overlap);
            longest[x] = std::max(longest[x], step.overlap);
        }
    }
    // The end of a unitig is that of its reverse's start.
    auto passed_over = [&](size_t x, size_t y, double overlap) {
        return read_starts * std::max(0.0, (double)std::max(longest[x], longest[flip(y)]) - overlap);
    };
    for (const auto& [ends, step] : between) {
        size_t& least = shortest[step.from];
        least = least == 0 ? step.overlap : std::min(least, step.overlap);
    }
    for (auto& [ends, step] : between) {
        step.cost = passed_over(step.from, step.to, (double)step.overlap);
    }
    // Where the unitigs' ends are on the contigs, and on each other: the overlap there, and the
    // differences.
    on_contigs.resize(contigs.size());
    map<pair<size_t, size_t>, vector<pair<size_t, size_t>>> ends_on;
    {
        vector<NamedBases> tips;
        for (const auto& [name, bases] : unitigs) {
            tips.emplace_back(name, bases.substr(bases.size() - std::min(options.tip, bases.size())));
        }
        unordered_map<string, size_t> contig_named;
        for (size_t t = 0; t < contigs.size(); ++t) {
            contig_named.emplace(contigs[t].first, t);
        }
        vector<NamedBases> targets = unitigs;
        targets.insert(targets.end(), contigs.begin(), contigs.end());
        for (const PathHit& hit : align(tips, targets)) {
            const size_t beyond = hit.query_length - hit.query_to;
            if (hit.target_to - hit.target_from < options.min_overlap || beyond > options.end_slack) {
                continue;
            }
            // The end of a unitig on a contig is where its reverse starts on the contig's.
            const size_t x = named.at(hit.query);
            if (const auto y = named.find(hit.target); y != named.end()) {
                if (std::min(hit.query_from, hit.target_from) <= options.end_slack && x / 2 != y->second / 2) {
                    ends_on[{x, y->second}].emplace_back(hit.target_to + beyond, hit.differences);
                }
                continue;
            }
            const size_t t = contig_named.at(hit.target);
            on_contigs[t][0].emplace_back(hit.target_to, beyond, hit.differences, x);
            on_contigs[flip(t)][1].emplace_back(hit.target_length - hit.target_to, beyond,
                                                hit.differences, flip(x));
        }
    }
    map<pair<size_t, size_t>, Step> bridges;
    auto bridge = [&](const Step& step) {
        const auto [known, fresh] = bridges.try_emplace({step.from, step.to}, step);
        if (!fresh && step.cost < known->second.cost) {
            known->second = step;
        }
    };
    for (size_t t = 0; t < contigs.size(); ++t) {
        for (auto& side : on_contigs[t]) {
            std::ranges::sort(side);
        }
        for (const auto& [from, trim, end_differences, x] : on_contigs[t][0]) {
            for (const auto& [to, skip, start_differences, y] : on_contigs[t][1]) {
                const double gap = (double)to + (double)trim + (double)skip - (double)from;
                if (x / 2 == y / 2 || gap > (double)options.max_bridge
                    || gap < -(double)options.tip) {
                    continue;
                }
                const size_t end = from + trim;
                const size_t start = to - std::min(to, skip);
                Step step{.from = x, .to = y,
                          .cost = passed_over(x, y, (double)end - (double)start)
                                  + (double)(end_differences + start_differences) + 1.0,
                          .overlap = end > start ? end - start : 0};
                if (step.overlap >= std::min(unitigs[x].second.size(), unitigs[y].second.size())) {
                    continue;
                }
                if (end < start) {
                    step.contig = t;
                    step.contig_from = end;
                    step.contig_to = start;
                }
                bridge(step);
            }
        }
    }
    for (const auto& [ends, overlaps] : ends_on) {
        // Overlaps that the assembler gives no link for, not so long that the two ends' alignments
        // leave some of one out, nor shorter than any that it does give for either end. Where it gives
        // neither end one, nothing says how long one that is not a repeat's would be.
        const auto& [x, y] = ends;
        const auto back = ends_on.find({flip(y), flip(x)});
        if (back == ends_on.end()) {
            continue;
        }
        const size_t least = std::max(shortest[x], shortest[flip(y)]);
        if (least == 0) {
            continue;
        }
        const size_t most = std::min(unitigs[x].second.size(), unitigs[y].second.size()) - 1;
        for (const auto& [overlap, differences] : overlaps) {
            for (const auto& [other, other_differences] : back->second) {
                if (overlap + options.end_slack < least || overlap > most
                    || std::max(overlap, other) - std::min(overlap, other) > options.end_slack) {
                    continue;
                }
                bridge(Step{.from = x, .to = y,
                            .cost = 1.0 + passed_over(x, y, (double)overlap)
                                    + (overlap <= options.tip
                                           ? (double)std::max(differences, other_differences)
                                           // Between the two ends it is taken to be as unlike as there.
                                           : (double)(differences + other_differences)
                                                 * std::max(1.0, (double)overlap / (2.0 * (double)options.tip))),
                            .overlap = overlap});
            }
        }
    }
    // These are for unitigs that the assembler does not link.
    between.merge(bridges);
    for (const auto& [ends, step] : between) {
        // Each is there both ways round. One is enough, and none leads back along its own unitig.
        const pair<size_t, size_t> reverse(flip(step.to), flip(step.from));
        if (ends <= reverse && step.to != flip(step.from)) {
            steps.push_back(step);
        }
    }
}

size_t UnitTracer::bound_on(const string& target, const string& flank, const PathHit& hit, int side) {
    // The bases of the flank past the alignment, from it on, and those of the target.
    string rest = side == 0 ? flank.substr(hit.query_to) : flank.substr(0, hit.query_from);
    const size_t most = 2 * rest.size();
    string beside = side == 0 ? target.substr(hit.target_to, most)
                              : target.substr(hit.target_from - std::min(most, hit.target_from),
                                              std::min(most, hit.target_from));
    if (side == 1) {
        std::ranges::reverse(rest);
        std::ranges::reverse(beside);
    }
    const auto fit = rest.empty() ? nullopt : prefix_edits(rest, beside, (int64_t)rest.size());
    const size_t further = fit ? (size_t)fit->second : 0;
    return side == 0 ? hit.target_to + further : hit.target_from - further;
}

void UnitTracer::find_flanks() {
    // The unitigs and then the contigs, which `FlankFit::unitig` counts on through here.
    vector<NamedBases> targets = unitigs;
    targets.insert(targets.end(), contigs.begin(), contigs.end());
    unordered_map<string, size_t> named;
    for (size_t t = 0; t < targets.size(); ++t) {
        named.emplace(targets[t].first, t);
    }
    // Each strand's flank before the unit and after it: the bases nearest the unit, and all. The
    // cheapest fit on each target.
    array<array<array<map<size_t, FlankFit>, 2>, 2>, 2> found;
    for (int whole = 0; whole < 2; ++whole) {
        const size_t most = whole ? string::npos : options.near_flank;
        vector<NamedBases> flanks;
        for (int strand = 0; strand < 2; ++strand) {
            const string& before = guides[strand].before;
            const string name = "s" + std::to_string(strand);
            flanks.emplace_back(name + "_L", before.substr(before.size() - std::min(most, before.size())));
            flanks.emplace_back(name + "_R", guides[strand].after.substr(0, most));
        }
        for (const PathHit& hit : align(flanks, targets)) {
            const int strand = hit.query[1] - '0';
            const int side = hit.query.back() == 'L' ? 0 : 1;
            // The target has to hold the end of the flank that is at the unit.
            const size_t beyond = side == 0 ? hit.query_length - hit.query_to : hit.query_from;
            const size_t aligned = hit.target_to - hit.target_from;
            const size_t target = named.at(hit.target);
            if (target < unitigs.size() && hit.differences * FLANK_LIKE <= aligned) {
                // A place on a unitig is that on its reverse.
                const size_t from = target % 2 == 0 ? hit.target_from : hit.target_length - hit.target_to;
                in_flanks[target / 2].emplace_back(from, from + aligned);
            }
            if (beyond > options.end_slack || aligned < options.min_overlap) {
                continue;
            }
            const FlankFit fit{
                .unitig = target, .cost = (double)hit.differences + LENGTH_COST / (double)aligned,
                .at = bound_on(targets[target].second, flanks[2 * strand + side].second, hit, side)};
            const auto [known, fresh] = found[whole][strand][side].try_emplace(target, fit);
            if (!fresh && pair(fit.cost, fit.at) < pair(known->second.cost, known->second.at)) {
                known->second = fit;
            }
        }
    }
    for (int strand = 0; strand < 2; ++strand) {
        for (int side = 0; side < 2; ++side) {
            if (at_end(side)) {
                // There is too little to place the strand by. So its path can end with any unitig,
                // for the reads that go on past that.
                for (size_t x = 0; x < unitigs.size(); ++x) {
                    fits[strand][side].push_back(
                        {.unitig = x, .cost = read_starts * (double)longest[side == 0 ? flip(x) : x],
                         .at = side == 0 ? 0 : unitigs[x].second.size()});
                }
                continue;
            }
            map<size_t, FlankFit> on;
            vector<FlankFit> on_contig;
            for (auto [target, fit] : found[0][strand][side]) {
                const auto to_own = found[1][strand][side].find(target);
                const auto to_other = found[1][1 - strand][side].find(target);
                if (to_own != found[1][strand][side].end() && to_other != found[1][1 - strand][side].end()) {
                    fit.cost += std::max(0.0, to_own->second.cost - to_other->second.cost);
                }
                if (target < unitigs.size()) {
                    on.emplace(target, fit);
                } else {
                    on_contig.push_back(fit);
                }
            }
            for (const FlankFit& fit : on_contig) {
                // The contig goes on from the flank to each unitig whose near end it holds.
                const size_t contig = fit.unitig - unitigs.size();
                for (const auto& [at, beyond, differences, x] : on_contigs[contig][1 - side]) {
                    const size_t from = side == 0 ? fit.at : at;
                    const size_t to = side == 0 ? at : fit.at;
                    if (from > to || to - from > options.max_bridge) {
                        continue;
                    }
                    const size_t passed = longest[side == 0 ? flip(x) : x];
                    const FlankFit bridged{
                        .unitig = x,
                        .cost = fit.cost + (double)differences + 1.0
                                + read_starts * (double)(passed + to - from),
                        .at = side == 0 ? beyond : unitigs[x].second.size() - beyond,
                        .contig = contig, .contig_from = from, .contig_to = to};
                    const auto [known, fresh] = on.try_emplace(x, bridged);
                    if (!fresh && bridged.cost < known->second.cost) {
                        known->second = bridged;
                    }
                }
            }
            for (const auto& [target, fit] : on) {
                fits[strand][side].push_back(fit);
            }
        }
    }
}

vector<double> UnitTracer::own_evidence() const {
    vector<uint64_t> outside;
    for (const ScaffoldGuide& guide : guides) {
        for (const string* flank : {&guide.before, &guide.after}) {
            for (const auto& [at, hash] : sampled_kmers(*flank)) {
                outside.push_back(hash);
            }
        }
    }
    std::ranges::sort(outside);
    // Each unitig's 31-mers, one of each.
    vector<pair<uint64_t, size_t>> inside;
    for (size_t x = 0; x < unitigs.size(); x += 2) {
        for (const auto& [at, hash] : sampled_kmers(unitigs[x].second)) {
            inside.emplace_back(hash, x / 2);
        }
    }
    std::ranges::sort(inside);
    inside.erase(std::unique(inside.begin(), inside.end()), inside.end());
    vector<double> evidence;
    for (size_t u = 0; u < unitigs.size() / 2; ++u) {
        // The reads of what is in the flanks say nothing of the unit.
        vector<pair<size_t, size_t>> stretches = in_flanks[u];
        std::ranges::sort(stretches);
        size_t covered = 0, reached = 0;
        for (const auto& [from, to] : stretches) {
            covered += std::max(to, reached) - std::max(from, reached);
            reached = std::max(reached, to);
        }
        evidence.push_back((double)reads[u]
                           * (1.0 - (double)covered / (double)unitigs[2 * u].second.size()));
    }
    for (size_t k = 0; k < inside.size(); ++k) {
        const uint64_t hash = inside[k].first;
        if ((k == 0 || inside[k - 1].first != hash)
            && (k + 1 == inside.size() || inside[k + 1].first != hash)
            && !std::ranges::binary_search(outside, hash)) {
            evidence[inside[k].second] += (double)KMER_SAMPLE / (double)PATH_KMER;
        }
    }
    return evidence;
}

Step UnitTracer::reverse_of(const Step& step) const {
    Step reverse = step;
    reverse.from = flip(step.to);
    reverse.to = flip(step.from);
    if (step.contig) {
        const size_t length = contigs[*step.contig].second.size();
        reverse.contig = flip(*step.contig);
        reverse.contig_from = length - step.contig_to;
        reverse.contig_to = length - step.contig_from;
    }
    return reverse;
}

size_t UnitTracer::repeated(const Path& path) const {
    set<size_t> once;
    size_t bases = 0;
    for (const size_t x : path.unitigs()) {
        bases += once.insert(x / 2).second ? 0 : unitigs[x].second.size();
    }
    return bases;
}

optional<UnitTracer::Flow> UnitTracer::cheapest_flow(const vector<Settled>& settled,
                                                       const vector<int>& most) const {
    // The flow is of the two paths and of the same two read the other way, so that a unitig has as
    // much flow each way round as the paths take it, whichever way they do. Each oriented unitig is
    // an arc from its start, twice its number, to its end. Then come the flanks before the unit and
    // those after it, each strand's as they are and reversed.
    const size_t flanks = 2 * unitigs.size();
    auto flank = [&](int strand, int side, bool reverse) {
        return flanks + 4 * side + 2 * strand + reverse;
    };
    double all = std::accumulate(own.begin(), own.end(), 1.0);
    ConvexFlow flow(flanks + 8);
    for (size_t x = 0; x < unitigs.size(); ++x) {
        vector<double> prices(most[x / 2], 0.0);
        if (!prices.empty()) {
            prices[0] = -own[x / 2];
        }
        flow.add(2 * x, 2 * x + 1, prices);
    }
    for (const Step& step : steps) {
        all += MOST_USES * (step.cost + TIE);
    }
    for (const auto& strand : fits) {
        for (const auto& side : strand) {
            for (const FlankFit& fit : side) {
                all += fit.cost + TIE;
            }
        }
    }
    // An arc each way round. The number of the first tells ties apart. The first unit along a step
    // that is settled to be in pays for any other flow.
    size_t number = 0;
    auto add_both = [&](size_t from, size_t to, size_t to_reverse, size_t from_reverse, double cost,
                        int uses, bool in) {
        vector<double> prices(uses, cost + TIE * (double)(++number * 7919 % 1009) / 1009.0);
        if (in) {
            prices[0] -= all;
        }
        const size_t arc = flow.add(from, to, prices);
        flow.add(to_reverse, from_reverse, prices);
        return arc;
    };
    vector<size_t> step_arcs;
    for (size_t s = 0; s < steps.size(); ++s) {
        const Step& step = steps[s];
        step_arcs.push_back(add_both(2 * step.from + 1, 2 * step.to, 2 * flip(step.to) + 1,
                                     2 * flip(step.from), step.cost,
                                     settled[s] == Settled::out ? 0 : MOST_USES,
                                     settled[s] == Settled::in));
    }
    vector<tuple<size_t, int, int, const FlankFit*>> fit_arcs;
    for (int strand = 0; strand < 2; ++strand) {
        for (int side = 0; side < 2; ++side) {
            for (const FlankFit& fit : fits[strand][side]) {
                const size_t x = fit.unitig;
                fit_arcs.emplace_back(
                    side == 0 ? add_both(flank(strand, 0, false), 2 * x, 2 * flip(x) + 1,
                                         flank(strand, 0, true), fit.cost, 1, false)
                              : add_both(2 * x + 1, flank(strand, 1, false), flank(strand, 1, true),
                                         2 * flip(x), fit.cost, 1, false),
                    strand, side, &fit);
            }
        }
    }
    // Start from paths straight from flank to flank, dearer than any others.
    const double dearer = all * (double)(2 + std::ranges::count(settled, Settled::in));
    for (int strand = 0; strand < 2; ++strand) {
        flow.add(flank(strand, 0, false), flank(strand, 1, false), {dearer}, 1);
        flow.add(flank(strand, 1, true), flank(strand, 0, true), {dearer}, 1);
    }
    flow.improve();
    Flow found;
    for (const auto& [arc, strand, side, fit] : fit_arcs) {
        if (flow.flow(arc) > 0) {
            found.ends[strand][side] = fit;
            found.cost += fit->cost;
        }
    }
    for (const auto& ends : found.ends) {
        if (ends[0] == nullptr || ends[1] == nullptr) {
            return nullopt;
        }
    }
    for (size_t s = 0; s < steps.size(); ++s) {
        found.steps.push_back(flow.flow(step_arcs[s]));
        found.cost += found.steps[s] * steps[s].cost;
        if (found.steps[s] != flow.flow(step_arcs[s] + 1)
            && (!found.uneven || steps[s].cost > steps[*found.uneven].cost)) {
            found.uneven = s;
        }
        if (settled[s] == Settled::in && found.steps[s] == 0) {
            return nullopt;
        }
    }
    for (size_t x = 0; x < unitigs.size(); x += 2) {
        found.unitigs.push_back(flow.flow(x));
        found.cost += found.unitigs.back() == 0 ? own[x / 2] : 0.0;
    }
    return found;
}

bool UnitTracer::find_paths(array<Path, 2>& paths, Flow& flow) const {
    vector<Settled> settled(steps.size(), Settled::no);
    const vector<int> most(own.size(), MOST_USES);
    optional<Flow> found = cheapest_flow(settled, most);
    while (found) {
        // Where the flow is not two paths, settle one step more: that the dearest of those it takes
        // unevenly is in, if it can be, or that one of those astray is out, as costs least.
        vector<pair<size_t, Settled>> ways;
        if (found->uneven) {
            ways = {{*found->uneven, Settled::in}};
        } else {
            vector<size_t> astray;
            if (optional<array<Path, 2>> joined = join_steps(*found, astray)) {
                paths = std::move(*joined);
                flow = std::move(*found);
                return true;
            }
            for (const size_t s : astray) {
                ways.emplace_back(s, Settled::out);
            }
        }
        const optional<size_t> uneven = found->uneven;
        found.reset();
        optional<pair<size_t, Settled>> best;
        for (const auto& [s, how] : ways) {
            const Settled before = settled[s];
            settled[s] = how;
            if (before != how) {
                optional<Flow> next = cheapest_flow(settled, most);
                if (next && (!found || next->cost < found->cost)) {
                    found = std::move(next);
                    best = {s, how};
                }
            }
            settled[s] = before;
        }
        if (best) {
            settled[best->first] = best->second;
        } else if (uneven) {
            settled[*uneven] = Settled::out;
            found = cheapest_flow(settled, most);
        }
    }
    return false;
}

bool UnitTracer::other_than(const Flow& flow) const {
    const vector<Settled> settled(steps.size(), Settled::no);
    vector<int> most(own.size(), MOST_USES);
    for (size_t u = 0; u < own.size(); ++u) {
        if (flow.unitigs[u] > 0) {
            most[u] = flow.unitigs[u] - 1;
            if (cheapest_flow(settled, most)) {
                return true;
            }
            most[u] = MOST_USES;
        }
    }
    return false;
}

optional<array<Path, 2>> UnitTracer::join_steps(const Flow& flow, vector<size_t>& astray) const {
    // A walk along steps, each with the way round it is taken, from one flank to another.
    struct Walk {
        size_t first;
        vector<pair<size_t, bool>> taken;
        int from;
        int to;
    };
    // The flanks, numbered as twice the side and the strand, are at these unitigs' ends.
    array<size_t, 4> flank_at;
    for (int f = 0; f < 4; ++f) {
        const size_t x = flow.ends[f % 2][f / 2]->unitig;
        flank_at[f] = f < 2 ? x : flip(x);
    }
    vector<vector<size_t>> out(unitigs.size());
    vector<int> left = flow.steps;
    for (size_t s = 0; s < steps.size(); ++s) {
        if (left[s] > 0) {
            out[steps[s].from].push_back(s);
            out[flip(steps[s].to)].push_back(s);
        }
    }
    auto go_on = [&](size_t x, vector<pair<size_t, bool>>& taken) {
        while (true) {
            const auto next = std::ranges::find_if(out[x], [&](size_t s) { return left[s] > 0; });
            if (next == out[x].end()) {
                return x;
            }
            --left[*next];
            const bool reverse = steps[*next].from != x;
            taken.emplace_back(*next, reverse);
            x = reverse ? flip(steps[*next].from) : steps[*next].to;
        }
    };
    auto passed = [&](const Walk& walk) {
        vector<size_t> at{walk.first};
        for (const auto& [s, reverse] : walk.taken) {
            at.push_back(reverse ? flip(steps[s].from) : steps[s].to);
        }
        return at;
    };
    vector<Walk> walks;
    array<bool, 4> ended{};
    for (int f = 0; f < 4; ++f) {
        if (ended[f]) {
            continue;
        }
        ended[f] = true;
        Walk walk{.first = flank_at[f], .taken = {}, .from = f, .to = -1};
        const size_t last = go_on(walk.first, walk.taken);
        for (int g = 3; g >= 0 && walk.to < 0; --g) {
            if (!ended[g] && flank_at[g] == flip(last)) {
                walk.to = g;
                ended[g] = true;
            }
        }
        if (walk.to < 0) {
            return nullopt;
        }
        walks.push_back(std::move(walk));
    }
    // What none took is loops from unitigs that one of them passes, or by themselves.
    for (bool found = true; found;) {
        found = false;
        for (Walk& walk : walks) {
            const vector<size_t> at = passed(walk);
            for (size_t i = 0; i < at.size() && !found; ++i) {
                vector<pair<size_t, bool>> loop;
                go_on(at[i], loop);
                found = !loop.empty();
                walk.taken.insert(walk.taken.begin() + i, loop.begin(), loop.end());
            }
        }
    }
    for (size_t s = 0; s < steps.size(); ++s) {
        if (left[s] > 0) {
            astray.push_back(s);
        }
    }
    if (!astray.empty()) {
        return nullopt;
    }
    auto reverse = [&](Walk& walk) {
        walk.first = flip(passed(walk).back());
        std::ranges::reverse(walk.taken);
        for (auto& [s, reversed] : walk.taken) {
            reversed = !reversed;
        }
        std::swap(walk.from, walk.to);
    };
    if (walks[0].to < 2) {
        // Both flanks before the unit are on one walk and those after it on the other. They change
        // tails where they meet.
        const vector<size_t> at = passed(walks[0]);
        bool met = false;
        for (int way = 0; way < 2 && !met; ++way) {
            reverse(walks[1]);
            const vector<size_t> other = passed(walks[1]);
            for (size_t i = 0; i < at.size() && !met; ++i) {
                const auto here = std::ranges::find(other, at[i]);
                if (here == other.end()) {
                    continue;
                }
                const size_t j = here - other.begin();
                const vector<pair<size_t, bool>> tail(walks[0].taken.begin() + i, walks[0].taken.end());
                walks[0].taken.resize(i);
                walks[0].taken.insert(walks[0].taken.end(), walks[1].taken.begin() + j, walks[1].taken.end());
                walks[1].taken.resize(j);
                walks[1].taken.insert(walks[1].taken.end(), tail.begin(), tail.end());
                std::swap(walks[0].to, walks[1].to);
                reverse(walks[1]);
                met = true;
            }
        }
        if (!met) {
            for (size_t s = 0; s < steps.size(); ++s) {
                if (flow.steps[s] > 0) {
                    astray.push_back(s);
                }
            }
            return nullopt;
        }
    }
    array<Path, 2> paths;
    for (const Walk& walk : walks) {
        Path& path = paths[walk.from];
        path.start = flow.ends[walk.from][0];
        path.stop = flow.ends[walk.to - 2][1];
        for (const auto& [s, reversed] : walk.taken) {
            path.steps.push_back(reversed ? reverse_of(steps[s]) : steps[s]);
        }
    }
    return paths;
}

void UnitTracer::change_tails(array<Path, 2>& paths) const {
    // Where both take a unitig nothing says which goes on which way. So they change tails there
    // where that leaves less that one path takes twice, and then where each strand's flank after
    // the unit is the better fit.
    auto changed = [&](size_t i, size_t j) {
        array<Path, 2> other = paths;
        other[0].steps.assign(paths[0].steps.begin(), paths[0].steps.begin() + i);
        other[0].steps.insert(other[0].steps.end(), paths[1].steps.begin() + j, paths[1].steps.end());
        other[1].steps.assign(paths[1].steps.begin(), paths[1].steps.begin() + j);
        other[1].steps.insert(other[1].steps.end(), paths[0].steps.begin() + i, paths[0].steps.end());
        std::swap(other[0].stop, other[1].stop);
        return other;
    };
    auto worth = [&](const array<Path, 2>& two) {
        return pair(repeated(two[0]) + repeated(two[1]),
                    fit_cost(0, 1, two[0].stop) + fit_cost(1, 1, two[1].stop));
    };
    for (bool better = true; better;) {
        better = false;
        const array<vector<size_t>, 2> passed{paths[0].unitigs(), paths[1].unitigs()};
        auto least = worth(paths);
        array<Path, 2> best = paths;
        for (size_t i = passed[0].size(); i-- > 0;) {
            for (size_t j = passed[1].size(); j-- > 0;) {
                if (passed[0][i] == passed[1][j]) {
                    array<Path, 2> other = changed(i, j);
                    if (const auto now = worth(other); now < least) {
                        least = now;
                        best = std::move(other);
                        better = true;
                    }
                }
            }
        }
        paths = std::move(best);
    }
}

optional<ScaffoldedAllele> UnitTracer::spell(const Path& path, int strand, vector<size_t>& gaps) const {
    // The stretches of unitigs and contigs from the start of the first unitig to the end of the
    // last, each from where the one before stops.
    struct Stretch {
        const NamedBases* source;
        size_t from;
        size_t to;
    };
    vector<Stretch> stretches;
    if (path.start->contig) {
        stretches.push_back({&contigs[*path.start->contig], path.start->contig_from, path.start->contig_to});
    }
    stretches.push_back({&unitigs[path.start->unitig], path.start->at,
                         unitigs[path.start->unitig].second.size()});
    // Take `bases` off the end, over as many stretches as that is. The start is not passed.
    auto take_off = [&](size_t bases) {
        while (bases > 0 && !stretches.empty()) {
            Stretch& last = stretches.back();
            const size_t here = std::min(bases, last.to - last.from);
            last.to -= here;
            bases -= here;
            if (bases > 0) {
                stretches.pop_back();
            }
        }
        return bases == 0;
    };
    for (const Step& step : path.steps) {
        const NamedBases& next = unitigs[step.to];
        if (step.contig) {
            stretches.push_back({&contigs[*step.contig], step.contig_from, step.contig_to});
        }
        stretches.push_back({gap && step.to / 2 == *gap / 2 ? &unitigs[*gap] : &next, step.overlap,
                             next.second.size()});
    }
    const NamedBases& last = unitigs[path.stop->unitig];
    if (!take_off(last.second.size() - path.stop->at)) {
        return nullopt;
    }
    if (path.stop->contig) {
        stretches.push_back({&contigs[*path.stop->contig], path.stop->contig_from, path.stop->contig_to});
    }
    ScaffoldedAllele allele;
    allele.start = guides[strand].before.size();
    allele.end = allele.start + guides[strand].called.size();
    allele.junctions.push_back(ScaffoldJunction::flank);
    for (const Stretch& one : stretches) {
        if (gap && one.source == &unitigs[*gap]) {
            gaps.push_back(allele.bases.size());
        }
        if (one.from >= one.to) {
            continue;
        }
        const size_t at = allele.bases.size();
        allele.bases.append(one.source->second, one.from, one.to - one.from);
        allele.provenance.push_back(ScaffoldInterval{
            .from = at, .to = allele.bases.size(), .from_contig = true, .source = one.source->first,
            .source_from = (int64_t)one.from, .source_to = (int64_t)one.to});
        if (!allele.contigs.empty()) {
            allele.junctions.push_back(ScaffoldJunction::dovetail);
        }
        allele.contigs.push_back(one.source->first);
    }
    allele.junctions.push_back(ScaffoldJunction::flank);
    allele.contig_bases = allele.bases.size();
    return allele;
}

/// Return how many of the first bases of `allele` are up to the end of `flank`, or 0 where it does not
/// hold that. The alignment is of any start of the flank with the allele's first bases, or of any
/// first bases of the allele with the flank's. A flank that ends in a repeat, as a telomere, could
/// end at many places in the allele's, which may be the longer. So no more than its length is taken.
static size_t bases_to_end_of(const string& flank, const string& allele) {
    constexpr int WORSE = -3;
    // The best score of an alignment that ends at each place on the allele.
    vector<int> score(allele.size() + 1, 0);
    for (const char base : flank) {
        int diagonal = score[0];
        for (size_t j = 1; j <= allele.size(); ++j) {
            const int matched = diagonal + (allele[j - 1] == base ? 1 : WORSE);
            diagonal = score[j];
            score[j] = std::max({matched, score[j] + WORSE, score[j - 1] + WORSE});
        }
    }
    const auto best = std::ranges::max_element(score);
    if (*best < (int)PATH_KMER) {
        return 0;
    }
    const string last = flank.substr(flank.size() - PATH_KMER);
    const bool repeats = flank.find(last) + PATH_KMER < flank.size();
    const size_t bases = best - score.begin();
    return repeats ? std::min(bases, flank.size()) : bases;
}

void UnitTracer::drop_flanks(array<optional<ScaffoldedAllele>, 2>& alleles) const {
    for (int side = 0; side < 2; ++side) {
        for (int strand = 0; strand < 2 && at_end(side); ++strand) {
            ScaffoldedAllele& allele = *alleles[strand];
            const size_t most = std::min(options.tip, allele.bases.size());
            string flank = side == 0 ? guides[strand].before : guides[strand].after;
            string tip = side == 0 ? allele.bases.substr(0, most) : allele.bases.substr(allele.bases.size() - most);
            if (side == 1) {
                std::ranges::reverse(flank);
                std::ranges::reverse(tip);
            }
            const size_t bases = bases_to_end_of(flank, tip);
            const size_t from = side == 0 ? bases : 0;
            const size_t to = allele.bases.size() - (side == 0 ? 0 : bases);
            allele.bases = allele.bases.substr(from, to - from);
            allele.contig_bases = allele.bases.size();
            for (ScaffoldInterval& stretch : allele.provenance) {
                const size_t starts = std::clamp(stretch.from, from, to);
                const size_t ends = std::clamp(stretch.to, from, to);
                stretch.source_from += (int64_t)(starts - stretch.from);
                stretch.source_to -= (int64_t)(stretch.to - ends);
                stretch.from = starts - from;
                stretch.to = ends - from;
            }
            std::erase_if(allele.provenance, [](const ScaffoldInterval& stretch) {
                return stretch.from == stretch.to;
            });
        }
    }
}

array<size_t, 2> UnitTracer::fill_ends(array<optional<ScaffoldedAllele>, 2>& alleles) const {
    array<size_t, 2> left_out{};
    vector<NamedBases> tips;
    vector<NamedBases> called;
    for (int strand = 0; strand < 2; ++strand) {
        const string name = "s" + std::to_string(strand);
        const string& bases = alleles[strand]->bases;
        const size_t most = std::min(options.tip, bases.size());
        for (int side = 0; side < 2; ++side) {
            if (at_end(side)) {
                tips.emplace_back(name + (side == 0 ? "_L" : "_R"),
                                  side == 0 ? bases.substr(0, most) : bases.substr(bases.size() - most));
            }
        }
        called.emplace_back(name, guides[strand].called);
    }
    if (tips.empty()) {
        return left_out;
    }
    // The longest hit of each allele's end on what is called of its strand.
    array<array<optional<PathHit>, 2>, 2> placed;
    for (const PathHit& hit : align(tips, called)) {
        const int strand = hit.query[1] - '0';
        const int side = hit.query.back() == 'L' ? 0 : 1;
        optional<PathHit>& best = placed[strand][side];
        const size_t short_of = side == 0 ? hit.query_from : hit.query_length - hit.query_to;
        if (hit.target == called[strand].first && short_of <= options.end_slack
            && hit.target_to - hit.target_from >= options.min_overlap
            && (!best || hit.target_to - hit.target_from > best->target_to - best->target_from)) {
            best = hit;
        }
    }
    for (int strand = 0; strand < 2; ++strand) {
        for (int side = 0; side < 2; ++side) {
            if (!at_end(side)) {
                continue;
            }
            if (!placed[strand][side]) {
                const size_t called_bases = guides[strand].called.size();
                left_out[strand] = std::max(called_bases, alleles[strand]->bases.size())
                                   - alleles[strand]->bases.size();
                continue;
            }
            const PathHit& hit = *placed[strand][side];
            // What is called from the strand's end to where the allele's end is on it.
            const size_t short_of = side == 0 ? hit.query_from : hit.query_length - hit.query_to;
            const size_t beyond = side == 0 ? hit.target_from : hit.target_length - hit.target_to;
            if (beyond <= short_of) {
                continue;
            }
            if (beyond - short_of > options.max_bridge) {
                left_out[strand] += beyond - short_of;
                continue;
            }
            const size_t bases = beyond - short_of;
            const size_t from = side == 0 ? 0 : guides[strand].called.size() - bases;
            ScaffoldedAllele& allele = *alleles[strand];
            ScaffoldInterval fill{.from = 0, .to = bases, .from_contig = false, .source = "called",
                                  .source_from = (int64_t)from, .source_to = (int64_t)(from + bases)};
            if (side == 0) {
                for (ScaffoldInterval& stretch : allele.provenance) {
                    stretch.from += bases;
                    stretch.to += bases;
                }
                allele.provenance.insert(allele.provenance.begin(), fill);
                allele.bases.insert(0, guides[strand].called, from, bases);
                allele.junctions.front() = ScaffoldJunction::fill;
            } else {
                fill.from = allele.bases.size();
                fill.to = fill.from + bases;
                allele.provenance.push_back(fill);
                allele.bases.append(guides[strand].called, from, bases);
                allele.junctions.back() = ScaffoldJunction::fill;
            }
            allele.fill_bases += bases;
        }
    }
    return left_out;
}

void UnitTracer::add_gap() {
    gap = unitigs.size();
    for (int way = 0; way < 2; ++way) {
        unitigs.emplace_back("gap", "");
        longest.push_back(0);
        for (size_t x = 0; x < *gap; ++x) {
            steps.push_back(Step{.from = x, .to = *gap + way,
                                 .cost = read_starts * (double)longest[x] + 1.0});
        }
    }
    own.push_back(0.0);
}

UnitPaths UnitTracer::run() {
    UnitPaths best;
    find_steps();
    find_flanks();
    own = own_evidence();
    if (options.gaps) {
        add_gap();
    }
    array<Path, 2> paths;
    Flow flow;
    if (!find_paths(paths, flow)) {
        best.declined = "nopath";
        return best;
    }
    change_tails(paths);
    for (int strand = 0; strand < 2; ++strand) {
        best.alleles[strand] = spell(paths[strand], strand, best.gaps[strand]);
        best.costs[strand] = {{paths[strand].start->cost, paths[strand].stop->cost}, 0.0, paths[strand].steps.size()};
        best.worst = std::max({best.worst, paths[strand].start->cost, paths[strand].stop->cost});
        for (const Step& step : paths[strand].steps) {
            best.worst = std::max(best.worst, step.cost);
            best.costs[strand].steps += step.cost;
        }
    }
    if (!best.alleles[0] || !best.alleles[1]) {
        best.alleles = {};
        best.declined = "nopath";
        return best;
    }
    double all = 0.0;
    for (size_t u = 0; u < own.size(); ++u) {
        all += own[u];
        best.unused += flow.unitigs[u] == 0 ? own[u] : 0.0;
    }
    best.unused /= std::max(all, 1.0);
    best.one_path = paths[0].unitigs() == paths[1].unitigs();
    if (options.gaps) {
        return best;
    }
    // Whether each path has the ends of its own strand's flanks, rather than of the other's.
    bool own_flanks = true;
    for (int side = 0; side < 2; ++side) {
        const array<const FlankFit*, 2> ends{side == 0 ? &*paths[0].start : &*paths[0].stop,
                                             side == 0 ? &*paths[1].start : &*paths[1].stop};
        own_flanks = own_flanks && ends[0]->cost + ends[1]->cost + EVEN
                                       < fit_cost(0, side, ends[1]) + fit_cost(1, side, ends[0]);
    }
    for (int strand = 0; strand < 2; ++strand) {
        const Path& path = paths[strand];
        best.alleles[strand]->one_piece =
            own_flanks && !at_end(0) && !at_end(1) && !path.start->contig && !path.stop->contig
            && std::ranges::all_of(path.steps, &Step::linked)
            && std::ranges::none_of(path.unitigs(), [&](size_t x) { return flow.unitigs[x / 2] > 1; });
    }
    if (best.one_path && !other_than(flow)) {
        best.alleles = {};
        best.declined = "one-path";
        return best;
    }
    for (int strand = 0; strand < 2 && !options.short_arms; ++strand) {
        const ScaffoldGuide& guide = guides[strand];
        if ((at_end(0) || at_end(1))
            && best.alleles[strand]->bases.size() + options.max_bridge < guide.called.size()) {
            best.declined = "short-arm";
        }
    }
    if (!best.declined.empty()) {
        best.alleles = {};
        return best;
    }
    drop_flanks(best.alleles);
    best.left_out = fill_ends(best.alleles);
    return best;
}

}

UnitPaths trace_unit(const UnitigGraph& graph, const vector<NamedBases>& contigs,
                     const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
                     const UnitPathOptions& options) {
    if (graph.unitigs.empty()) {
        return UnitPaths{.declined = "nopath"};
    }
    return UnitTracer(graph, contigs, guides, align, options).run();
}


RunLengthCounts& RunLengthCounts::operator-=(const RunLengthCounts& other) {
    same -= other.same;
    taken -= other.taken;
    left -= other.left;
    return *this;
}

RunLengthCounts& RunLengthCounts::operator+=(const RunLengthCounts& other) {
    same += other.same;
    taken += other.taken;
    left += other.left;
    return *this;
}

string keep_called_run_lengths(const string& allele, const array<string, 2>& called,
                               const array<vector<AlignmentRun>, 2>& alignments, size_t min_run,
                               RunLengthCounts& counts, vector<size_t>* places) {
    constexpr size_t nowhere = string::npos;
    // Each allele base's place on each called strand that matches it, and the allele bases that
    // the strand has another base at.
    array<vector<size_t>, 2> place;
    array<vector<size_t>, 2> unlike;
    for (int strand = 0; strand < 2; ++strand) {
        place[strand].assign(allele.size(), nowhere);
        size_t i = 0;
        size_t j = 0;
        for (const AlignmentRun& run : alignments[strand]) {
            for (size_t k = 0; k < run.length; ++k) {
                if (run.op == AlignmentOp::Match) {
                    place[strand][j + k] = i + k;
                } else if (run.op == AlignmentOp::Mismatch && called[strand][i + k] != 'N') {
                    unlike[strand].push_back(j + k);
                }
            }
            i += run.op == AlignmentOp::Insertion ? 0 : run.length;
            j += run.op == AlignmentOp::Deletion ? 0 : run.length;
        }
    }
    // Where the allele has the base of one called strand and not the other's, and which one's.
    vector<pair<size_t, int>> tells;
    for (int strand = 0; strand < 2; ++strand) {
        for (const size_t at : unlike[1 - strand]) {
            if (place[strand][at] != nowhere) {
                tells.emplace_back(at, strand);
            }
        }
    }
    std::ranges::sort(tells);
    // The bases a called strand has in place of the run between `from` and `to`, or 0 where it has
    // no such run between the bases on either side.
    auto length_on = [&](int strand, size_t from, size_t to) -> size_t {
        if (from == 0 || to == allele.size() || place[strand][from - 1] == nowhere
            || place[strand][to] == nowhere) {
            return 0;
        }
        const size_t first = place[strand][from - 1] + 1;
        const size_t past = place[strand][to];
        for (size_t i = first; i < past; ++i) {
            if (called[strand][i] != allele[from]) {
                return 0;
            }
        }
        return past - first;
    };
    string result;
    result.reserve(allele.size());
    size_t placed = 0;
    for (size_t from = 0, to = 0; from < allele.size(); from = to) {
        while (to < allele.size() && allele[to] == allele[from]) {
            ++to;
        }
        size_t length = 0;
        if (to - from >= min_run) {
            const array<size_t, 2> lengths{length_on(0, from, to), length_on(1, from, to)};
            const auto next = std::ranges::lower_bound(tells, pair(from, 0));
            if (lengths[0] == lengths[1]) {
                length = lengths[0];
            } else if (next != tells.begin() && next != tells.end()
                       && std::prev(next)->second == next->second) {
                length = lengths[next->second];
            }
            ++(length == 0 ? counts.left : length == to - from ? counts.same : counts.taken);
        }
        length = length == 0 ? to - from : length;
        for (; places != nullptr && placed < places->size() && (*places)[placed] < to; ++placed) {
            (*places)[placed] = result.size() + std::min((*places)[placed] - from, length);
        }
        result.append(length, allele[from]);
    }
    for (; places != nullptr && placed < places->size(); ++placed) {
        (*places)[placed] = result.size();
    }
    return result;
}

}

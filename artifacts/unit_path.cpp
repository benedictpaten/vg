#include "unit_path.hpp"
#include "stage_timer.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <deque>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

#include "../src/utility.hpp"
#include "external_program.hpp"
#include "path_search.hpp"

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

size_t PathHit::charged(size_t from, size_t to) const {
    auto within = [&](size_t at) { return at >= from && at < to; };
    size_t all = std::ranges::count_if(differences_at, within);
    for (const auto& [at, bases, _] : gaps) {
        all += within(at) ? bases / FLANK_LIKE : 0;
    }
    return all;
}

size_t PathHit::like(size_t from, size_t to) const {
    size_t shared = to - from;
    for (const Gap& gap : gaps) {
        shared -= gap.on_query && gap.at >= from && gap.at < to ? std::min(gap.bases, to - gap.at) : 0;
    }
    return shared - std::min(shared, FLANK_LIKE * charged(from, to));
}

pair<size_t, size_t> PathHit::alike() const {
    pair<size_t, size_t> best(query_from, query_from);
    int64_t most = -1, now = 0;
    size_t start = query_from, at = query_from, gap = 0;
    // Up to each difference, and then on from it, past the bases that the target lacks there, unless it costs
    // all that is before it.
    for (size_t i = 0; i <= differences_at.size(); ++i) {
        const size_t next = i < differences_at.size() ? differences_at[i] : query_to;
        now += (int64_t)(next - at);
        at = next;
        if (now > most) {
            most = now;
            best = {start, next};
        }
        now -= (int64_t)FLANK_LIKE;
        size_t past = std::min(next + 1, query_to);
        if (gap < gaps.size() && i < differences_at.size() && gaps[gap].at == next) {
            now -= (int64_t)(gaps[gap].bases / FLANK_LIKE * FLANK_LIKE);
            if (gaps[gap].on_query) {
                at = std::min(next + gaps[gap].bases, query_to);
                past = at;
            }
            ++gap;
        }
        if (now < 0) {
            now = 0;
            start = past;
            at = start;
        }
    }
    return best;
}

/// Return an aligner that runs minimap2 with `given` before the names of the files.
static PathAligner minimap2_with(const string& directory, int threads, const vector<string>& given) {
    return [directory, threads, given](const vector<NamedBases>& queries,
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
        vector<string> arguments{PATH_ALIGNER_PROGRAM};
        arguments.insert(arguments.end(), given.begin(), given.end());
        for (const string& last : {string("-t"), std::to_string(threads), string("path_targets.fa"),
                                   string("path_queries.fa")}) {
            arguments.push_back(last);
        }
        const ExternalProgramResult ran = run_program(ExternalProgram{
            .arguments = arguments,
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
                size_t length = 0, at = hit.query_from;
                for (const char c : std::string_view(field).substr(5)) {
                    if (c >= '0' && c <= '9') {
                        length = length * 10 + (size_t)(c - '0');
                        continue;
                    }
                    if (c == 'X') {
                        for (size_t i = 0; i < length; ++i) {
                            hit.differences_at.push_back(at + i);
                        }
                    } else if ((c == 'I' || c == 'D') && length >= 5) {
                        hit.differences_at.push_back(at);
                        hit.gaps.push_back({.at = at, .bases = length, .on_query = c == 'I'});
                    }
                    at += c == 'D' ? 0 : length;
                    length = 0;
                }
            }
            hit.differences = hit.differences_at.size();
            hits.push_back(std::move(hit));
        }
        for (const char* name : {"path_queries.fa", "path_targets.fa", "path_hits.paf"}) {
            std::remove((directory + "/" + name).c_str());
        }
        return hits;
    };
}

PathAligner minimap2_aligner(const string& directory, int threads) {
    return minimap2_with(directory, threads, {"-cx", "asm5", "--eqx", "--for-only", "-N", "100", "-p", "0.02"});
}

PathAligner minimap2_read_aligner(const string& directory, int threads, bool hifi) {
    // Among 30 places a seed that has more than 100 says next to nothing of which, and in a satellite those
    // take nearly all of the time.
    return minimap2_with(directory, threads, {"-cx", hifi ? "map-hifi" : "map-ont", "-U", "10,100", "--eqx", "--for-only",
                                              "-N", "30", "-p", "0.8"});
}

namespace {

/// A pair of paths that costs no more than this above the cheapest is as good: it is one read, or one
/// difference, and a little for rounding.
constexpr double OPEN_MARGIN = 1.001;

/// How long the search for the paths goes on, in nodes times edges of the graphs it matches. A unit of
/// 900 unitigs and 150,000 steps takes a third of it, and all of it is a minute or two.
constexpr double SEARCH_BUDGET = 1e11;

/// How much of a sequence's end is looked at for a telomere, and in windows of how many bases.
constexpr size_t TELOMERE_WITHIN = 6'000;
constexpr size_t TELOMERE_WINDOW = 1'000;

/// A cost below which two choices are the same.
constexpr double EVEN = 1e-6;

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

/// Return how unlike the end of one unitig and the start of another are, of `overlap` bases each, given
/// the alignments of the one to the other: the differences of those that follow each other along both,
/// the longest taken first, and what the bases in none could have, one in each 31-mer.
double unlikeness(vector<PathHit> hits, size_t overlap) {
    std::ranges::sort(hits, std::greater<>(), [](const PathHit& hit) { return hit.query_to - hit.query_from; });
    vector<const PathHit*> taken;
    size_t differences = 0, on_query = 0, on_target = 0;
    for (const PathHit& hit : hits) {
        const bool follows = std::ranges::all_of(taken, [&](const PathHit* other) {
            return (hit.query_to <= other->query_from && hit.target_to <= other->target_from)
                   || (hit.query_from >= other->query_to && hit.target_from >= other->target_to);
        });
        if (follows) {
            taken.push_back(&hit);
            differences += hit.differences;
            on_query += hit.query_to - hit.query_from;
            on_target += hit.target_to - hit.target_from;
        }
    }
    const size_t bare = overlap - std::min({overlap, on_query, on_target});
    return (double)differences + (double)bare / (double)PATH_KMER;
}

/// The unitigs and contigs of an assembly, each forwards and then reversed, and the steps between the
/// unitigs. It is the same for every unit that has paths through them.
struct Assembled {
    vector<NamedBases> unitigs;
    const vector<NamedBases> contigs;
    vector<Step> steps;
    /// The longest overlap of each oriented unitig's end.
    vector<size_t> longest;
    /// The shortest of its links, or 0 where it has none.
    vector<size_t> shortest;
    /// Where a unitig ends (0), or starts (1), on each contig: the place, the bases of the unitig
    /// beyond it, the differences, and the unitig.
    vector<array<vector<tuple<size_t, size_t, size_t, size_t>>, 2>> on_contigs;
    /// The gap's number among `unitigs`, one way round, where there is one.
    optional<size_t> gap;
    /// The overlaps of ends without links, where there are reads to ask.
    vector<UnlinkedOverlap> unlinked;
};

/// The work of `trace_unit`, and for one of its units that of `trace_units`. An oriented unitig, or contig, is twice its place, and one more where
/// it is reversed.
class UnitTracer {
public:
    UnitTracer(const UnitigGraph& graph, const vector<NamedBases>& contigs,
               const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
               const UnitPathOptions& options);

    /// Another unit's, with the steps that `other` has found.
    UnitTracer(const UnitTracer& other, const array<ScaffoldGuide, 2>& guides);

    UnitPaths run();

    /// The work of `trace_units`, for units that share what is assembled.
    static PoolPaths run_all(vector<UnitTracer>& units);

private:
    /// Return `sequences`, each forwards and then reversed, its name with `+` or `-` after it.
    static vector<NamedBases> both_ways(const vector<NamedBases>& sequences);

    /// Find the steps between the unitigs.
    void find_steps();

    /// Find where the strands' flanks are on the unitigs, or on contigs that hold an end of one.
    void find_flanks();

    /// Return for each unitig whether the assembler's overlaps join it to one that holds a flank.
    vector<char> joined_to_flanks() const;

    /// Return what it costs for neither path to take each unitig: the reads it is made of, in
    /// proportion to how much of it is not in the flanks, and the
    /// differences it alone has, its sampled 31-mers in no other and not in the flanks over 31.
    ///
    /// The flanks are those of all `units`.
    static vector<double> own_evidence(const vector<const UnitTracer*>& units);

    /// How often two paths take each step and each unitig, and each strand's fit of its flank before
    /// the unit and of that after it.
    struct Flow {
        vector<int> steps;
        vector<int> unitigs;
        array<array<const FlankFit*, 2>, 2> ends{};
    };

    /// Return where the end of `flank` at the unit is on `target`, where `hit` aligns the two up to
    /// near it. `side` is 0 for a flank before the unit and 1 for one after it.
    static size_t bound_on(const string& target, const string& flank, const PathHit& hit, int side);

    /// Return the steps, the flank fits and the costs as what `cheapest_paths` searches.
    PathProblem as_problem() const;

    /// Return how often the paths of a pair take what.
    Flow as_flow(const PathPair& pair) const;

    /// Set in `found` how sure `paths`, which `answer` says are cheapest, are.
    void say_how_sure(const PathAnswer& answer, const Flow& flow, const array<Path, 2>& paths,
                      UnitPaths& found) const;

    /// Return whether `other` is `paths` but for the strands changing tails at one or more places, and
    /// at how many. It is none where it is another pair, or where the only place is the end of the
    /// chromosome.
    optional<size_t> tails_changed(const array<Path, 2>& paths, const PathPair& other) const;

    /// Return where `paths`, which are `best`, differ from `other`.
    UnitPaths::OpenPair differing(const PathPair& best, const PathPair& other,
                                  const array<Path, 2>& paths) const;

    /// Set in `found` the pairs that `answer` has as good as `paths`, its best.
    void list_open(const PathAnswer& answer, const array<Path, 2>& paths, UnitPaths& found) const;

    /// Return whether there may be two paths that take some unitig less often than `flow`.
    bool other_than(const Flow& flow) const;

    /// Return the alleles of the paths that `answer`'s best takes, where all the units' paths together
    /// take each unitig as often as `taken` says.
    UnitPaths alleles_of(const PathAnswer& answer, const vector<int>& taken) const;

    /// Return what `answer`, which is of `units`, says of the unit at `place` among them.
    static PathAnswer part_of(const PathAnswer& answer, const PathProblem& problem,
                              const vector<const UnitTracer*>& units, size_t place);

    /// Count what of this unit's paths and another's could change places.
    void open_with(const array<Path, 2>& paths, const array<Path, 2>& others, UnitPaths& found) const;

    /// Return the two paths of `flow`, each with its own strand's flanks where they can have them.
    array<Path, 2> paths_of(const Flow& flow) const;

    /// Return the two paths that `flow` is.
    array<Path, 2> join_steps(const Flow& flow) const;

    /// Give each path the strand that both its flanks are of, where one goes from one strand's flank
    /// to the other's and the flanks on one side fit either as well.
    void keep_strands(array<Path, 2>& paths) const;

    /// Return how many times the two paths meet where they could change tails and be as good, and how
    /// many stretches between two places where they meet they could exchange.
    size_t open_meetings(const array<Path, 2>& paths) const;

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

    /// Return the ends of `alleles`, which `paths` spell, that are at the end of a chromosome (`at_end`)
    /// and in no telomere.
    vector<UnitPaths::BareEnd> bare_ends(const array<Path, 2>& paths,
                                         const array<optional<ScaffoldedAllele>, 2>& alleles) const;

    /// Take off the end of each allele at the end of a chromosome (`at_end`) the flank there, and
    /// what is past it, where it holds it. The strand has its flank already.
    void drop_flanks(array<optional<ScaffoldedAllele>, 2>& alleles) const;

    /// Add a gap, as a unitig with no bases that any unitig's end is joined to, either way round, for
    /// the reads that go on past that end, and 1.
    void add_gap();

    /// At the end of a chromosome (`at_end`), where a path stops short of the
    /// strand's end, put what is called from there on to it, as fill. It is placed by the allele's
    /// end on the called strand, and is `UnitPathOptions::max_bridge` bases or fewer.
    /// Return how much of what is called of each strand there is neither in its allele nor put on to
    /// it.
    array<size_t, 2> fill_ends(array<optional<ScaffoldedAllele>, 2>& alleles) const;

    const std::shared_ptr<Assembled> assembled;
    vector<NamedBases>& unitigs;
    const vector<NamedBases>& contigs;
    vector<Step>& steps;
    vector<size_t>& longest;
    vector<size_t>& shortest;
    vector<array<vector<tuple<size_t, size_t, size_t, size_t>>, 2>>& on_contigs;
    optional<size_t>& gap;
    const array<ScaffoldGuide, 2>& guides;
    const PathAligner& align;
    const UnitPathOptions& options;
    const vector<UnitigLink>& links;
    const vector<UnitigGraph::TailJoin>& tail_joins;
    const vector<array<size_t, 2>>& cut;
    const vector<size_t>& reads;
    const vector<double>& share;
    /// The starts of one haplotype's reads a base.
    const double read_starts;
    /// The stretches of each unitig, read forwards, that are like a strand's flank.
    vector<vector<pair<size_t, size_t>>> in_flanks;
    /// `own_evidence` of each unitig.
    vector<double> own;
    /// Each strand's fits of its flank before the unit and of that after it.
    array<array<vector<FlankFit>, 2>, 2> fits;
    /// The fit of `strand`'s flank on `side` that is on the same unitig as `end`, if any.
    const FlankFit* fit_there(int strand, int side, const FlankFit* end) const {
        const auto own = std::ranges::find(fits[strand][side], end->unitig, &FlankFit::unitig);
        return own == fits[strand][side].end() ? nullptr : &*own;
    }

    /// What it costs `strand` to have the unitig of `end` at its flank on `side`.
    double fit_cost(int strand, int side, const FlankFit* end) const {
        const FlankFit* own = fit_there(strand, side, end);
        return own == nullptr ? numeric_limits<double>::infinity() : own->cost;
    }
};

UnitTracer::UnitTracer(const UnitigGraph& graph, const vector<NamedBases>& contigs,
                       const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
                       const UnitPathOptions& options)
    : assembled(std::make_shared<Assembled>(Assembled{
          .unitigs = both_ways(graph.unitigs), .contigs = both_ways(contigs),
          .longest = vector<size_t>(2 * graph.unitigs.size(), 0),
          .shortest = vector<size_t>(2 * graph.unitigs.size(), 0)})),
      unitigs(assembled->unitigs), contigs(assembled->contigs), steps(assembled->steps),
      longest(assembled->longest), shortest(assembled->shortest), on_contigs(assembled->on_contigs),
      gap(assembled->gap), guides(guides), align(align), options(options), links(graph.links),
      tail_joins(graph.tail_joins), cut(graph.cut), reads(graph.reads), share(graph.share), read_starts(graph.read_starts),
      in_flanks(graph.unitigs.size()) {
}

UnitTracer::UnitTracer(const UnitTracer& other, const array<ScaffoldGuide, 2>& guides)
    : assembled(other.assembled), unitigs(assembled->unitigs), contigs(assembled->contigs),
      steps(assembled->steps), longest(assembled->longest), shortest(assembled->shortest),
      on_contigs(assembled->on_contigs), gap(assembled->gap), guides(guides), align(other.align),
      options(other.options), links(other.links), tail_joins(other.tail_joins), cut(other.cut), reads(other.reads), share(other.share),
      read_starts(other.read_starts), in_flanks(other.in_flanks.size()) {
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
    // Overlaps longer than what is aligned of the ends, by the two unitigs and the bases.
    map<tuple<size_t, size_t, size_t>, Step> longer;
    auto bridge = [&](const Step& step) {
        if (step.overlap > options.tip) {
            // One way round is enough.
            if (pair(step.from, step.to) <= pair(flip(step.to), flip(step.from))) {
                longer.try_emplace({step.from, step.to, step.overlap}, step);
            }
            return;
        }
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
    // The overlaps of ends without their tails that reads vouch for, and no others of those ends.
    set<size_t> without_tail;
    for (const UnitigGraph::TailJoin& join : tail_joins) {
        const auto from = named.find(join.link.from + (join.link.from_reverse ? "-" : "+"));
        const auto to = named.find(join.link.to + (join.link.to_reverse ? "-" : "+"));
        if (from == named.end() || to == named.end()) {
            continue;
        }
        const size_t x = from->second, y = to->second;
        without_tail.insert(x);
        if (join.to_tail) {
            without_tail.insert(flip(y));
        }
        if (join.link.overlap >= std::min(unitigs[x].second.size(), unitigs[y].second.size())) {
            continue;
        }
        Step step{.from = x, .to = y,
                  .cost = 1.0 + passed_over(x, y, (double)join.link.overlap) + (double)join.differences,
                  .overlap = join.link.overlap};
        bridge(step);
        step.from = flip(y);
        step.to = flip(x);
        bridge(step);
    }
    // Those of two ends without links are steps only where the reads say so.
    vector<Step> to_ask;
    for (const auto& [ends, overlaps] : ends_on) {
        // Overlaps that the assembler gives no link for, not so long that the two ends' alignments
        // leave some of one out, nor shorter than any that it does give for either end. Where it gives
        // neither end one, nothing says how long one that is not a repeat's would be.
        const auto& [x, y] = ends;
        const auto back = ends_on.find({flip(y), flip(x)});
        if (back == ends_on.end() || without_tail.contains(x) || without_tail.contains(flip(y))) {
            continue;
        }
        const size_t least = std::max(shortest[x], shortest[flip(y)]);
        if (least == 0 && (!options.joining_reads || pair(x, y) > pair(flip(y), flip(x)))) {
            continue;
        }
        const size_t most = std::min(unitigs[x].second.size(), unitigs[y].second.size()) - 1;
        for (const auto& [overlap, differences] : overlaps) {
            for (const auto& [other, other_differences] : back->second) {
                if (overlap + options.end_slack < least || overlap > most
                    || std::max(overlap, other) - std::min(overlap, other) > options.end_slack) {
                    continue;
                }
                const Step step{.from = x, .to = y,
                                .cost = 1.0 + passed_over(x, y, (double)overlap)
                                        + (double)std::max(differences, other_differences),
                                .overlap = overlap};
                if (least > 0) {
                    bridge(step);
                } else {
                    to_ask.push_back(step);
                }
            }
        }
    }
    if (!to_ask.empty()) {
        std::ranges::sort(to_ask, {}, [](const Step& step) {
            return tuple(step.from, step.to, step.overlap, step.cost);
        });
        const auto same = std::ranges::unique(to_ask, {}, [](const Step& step) {
            return tuple(step.from, step.to, step.overlap);
        });
        to_ask.erase(same.begin(), same.end());
        vector<EndOverlap> asked;
        for (const Step& step : to_ask) {
            asked.push_back({step.from, step.to, step.overlap});
        }
        const vector<OverlapReads> said = reads_across(unitigs, asked, options.joining_reads);
        for (size_t i = 0; i < to_ask.size(); ++i) {
            const Step& step = to_ask[i];
            assembled->unlinked.push_back({unitigs[step.from].first, unitigs[step.to].first, step.overlap,
                                           (size_t)(step.cost - 1.0), said[i]});
            if (said[i].vouched()) {
                Step back = step;
                back.from = flip(step.to);
                back.to = flip(step.from);
                bridge(step);
                bridge(back);
            }
        }
    }
    // The longer ones cost the differences along all of them: two haplotypes' unitigs can be alike at
    // both ends and not between.
    // Each start is aligned to the ends that it is to follow and no others: in satellite all are alike.
    map<size_t, vector<const Step*>> into;
    for (const auto& [_, step] : longer) {
        into[step.to].push_back(&step);
    }
    for (const auto& [y, all] : into) {
        vector<NamedBases> tails;
        size_t most = 0;
        for (size_t i = 0; i < all.size(); ++i) {
            const string& bases = unitigs[all[i]->from].second;
            tails.emplace_back(std::to_string(i), bases.substr(bases.size() - all[i]->overlap));
            most = std::max(most, all[i]->overlap);
        }
        vector<vector<PathHit>> hits(all.size());
        for (PathHit& hit : align(tails, {{unitigs[y].first, unitigs[y].second.substr(0, most)}})) {
            const size_t i = std::stoul(hit.query);
            if (hit.target_to <= all[i]->overlap + options.end_slack) {
                hits[i].push_back(std::move(hit));
            }
        }
        for (size_t i = 0; i < all.size(); ++i) {
            Step step = *all[i];
            step.cost = 1.0 + passed_over(step.from, step.to, (double)step.overlap)
                        + unlikeness(std::move(hits[i]), step.overlap);
            const auto [known, fresh] = bridges.try_emplace({step.from, step.to}, step);
            if (!fresh && step.cost < known->second.cost) {
                known->second = step;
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

/// Return what each of `hits`, all of one flank on one target, costs: its differences, and for the flank
/// from it on, away from the unit, that of the hits that go on from it in order, with the bases between two
/// that either has as `PathHit::charged` counts them, or where it is less as many for the bases that both
/// still have. Two in order overlap by `slack` bases at most. A target that ends inside the flank lacks none
/// of it. The unit is after the flank on `side` 0.
static vector<double> flank_costs(const vector<PathHit>& hits, int side, size_t slack) {
    // How far each is, on the flank and on the target, from the unit to where it starts and ends.
    auto span = [&](const PathHit& hit) {
        return side == 0 ? array<size_t, 4>{hit.query_length - hit.query_to, hit.query_length - hit.query_from,
                                            hit.target_length - hit.target_to, hit.target_length - hit.target_from}
                         : array<size_t, 4>{hit.query_from, hit.query_to, hit.target_from, hit.target_to};
    };
    vector<size_t> order(hits.size());
    std::iota(order.begin(), order.end(), 0);
    std::ranges::sort(order, std::greater(), [&](size_t h) { return span(hits[h])[0]; });
    vector<double> costs(hits.size());
    for (size_t i = 0; i < order.size(); ++i) {
        const PathHit& hit = hits[order[i]];
        const auto [_, flank_end, target_start, target_end] = span(hit);
        size_t missing = std::min(hit.query_length - flank_end, hit.target_length - target_end) / FLANK_LIKE;
        double least = (double)missing;
        for (size_t j = 0; j < i; ++j) {
            const auto next = span(hits[order[j]]);
            if (next[0] + slack >= flank_end && next[2] + slack >= target_end && next[1] > flank_end && next[3] > target_end) {
                missing = std::max(next[0] - std::min(next[0], flank_end), next[2] - std::min(next[2], target_end)) / FLANK_LIKE;
                least = std::min(least, (double)missing + costs[order[j]]);
            }
        }
        costs[order[i]] = (double)hit.differences + least;
        for (const auto& [at, bases, _] : hit.gaps) {
            costs[order[i]] += (double)(bases / FLANK_LIKE);
        }
    }
    return costs;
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
        const vector<PathHit> all = align(flanks, targets);
        // What each costs, by those of the same flank and target.
        map<pair<string, string>, vector<size_t>> together;
        for (size_t h = 0; h < all.size(); ++h) {
            together[{all[h].query, all[h].target}].push_back(h);
        }
        vector<double> costs(all.size());
        for (const auto& [names, places] : together) {
            vector<PathHit> hits;
            for (const size_t h : places) {
                hits.push_back(all[h]);
            }
            const vector<double> own = flank_costs(hits, names.first.back() == 'L' ? 0 : 1, options.end_slack);
            for (size_t i = 0; i < places.size(); ++i) {
                costs[places[i]] = own[i];
            }
        }
        for (size_t h = 0; h < all.size(); ++h) {
            const PathHit& hit = all[h];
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
                .unitig = target, .cost = costs[h] + LENGTH_COST / (double)aligned,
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

vector<char> UnitTracer::joined_to_flanks() const {
    vector<size_t> group(unitigs.size() / 2);
    std::iota(group.begin(), group.end(), 0);
    auto find = [&](size_t u) {
        while (group[u] != u) {
            u = group[u] = group[group[u]];
        }
        return u;
    };
    unordered_map<string_view, size_t> place;
    for (size_t u = 0; u < group.size(); ++u) {
        place[string_view(unitigs[2 * u].first).substr(0, unitigs[2 * u].first.size() - 1)] = u;
    }
    for (const UnitigLink& link : links) {
        const auto from = place.find(link.from), to = place.find(link.to);
        if (from != place.end() && to != place.end()) {
            group[find(from->second)] = find(to->second);
        }
    }
    set<size_t> with_flank;
    for (const auto& strand : fits) {
        for (const auto& side : strand) {
            for (const FlankFit& fit : side) {
                if (!fit.contig) {
                    with_flank.insert(find(fit.unitig / 2));
                }
            }
        }
    }
    vector<char> joined;
    for (size_t u = 0; u < group.size(); ++u) {
        joined.push_back(with_flank.contains(find(u)));
    }
    return joined;
}

vector<double> UnitTracer::own_evidence(const vector<const UnitTracer*>& units) {
    const vector<NamedBases>& unitigs = units.front()->unitigs;
    vector<uint64_t> outside;
    for (const UnitTracer* unit : units) {
        for (const ScaffoldGuide& guide : unit->guides) {
            for (const string* flank : {&guide.before, &guide.after}) {
                for (const auto& [at, hash] : sampled_kmers(*flank)) {
                    outside.push_back(hash);
                }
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
        vector<pair<size_t, size_t>> stretches;
        for (const UnitTracer* unit : units) {
            stretches.insert(stretches.end(), unit->in_flanks[u].begin(), unit->in_flanks[u].end());
        }
        std::ranges::sort(stretches);
        size_t covered = 0, reached = 0;
        for (const auto& [from, to] : stretches) {
            covered += std::max(to, reached) - std::max(from, reached);
            reached = std::max(reached, to);
        }
        evidence.push_back((double)units.front()->reads[u]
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
    const vector<double>& share = units.front()->share;
    for (size_t u = 0; u < share.size(); ++u) {
        evidence[u] *= share[u];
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

PathProblem UnitTracer::as_problem() const {
    PathProblem problem{.left_out = own, .most = vector<int>(own.size(), MOST_USES)};
    for (const Step& step : steps) {
        problem.steps.push_back({step.from, step.to, step.cost});
    }
    for (int strand = 0; strand < 2; ++strand) {
        for (int side = 0; side < 2; ++side) {
            for (const FlankFit& fit : fits[strand][side]) {
                problem.fits.push_back({strand, side, fit.unitig, fit.cost});
            }
        }
    }
    return problem;
}

UnitTracer::Flow UnitTracer::as_flow(const PathPair& pair) const {
    Flow flow{.steps = pair.steps};
    vector<const FlankFit*> each_fit;
    for (const auto& strand : fits) {
        for (const auto& side : strand) {
            for (const FlankFit& fit : side) {
                each_fit.push_back(&fit);
            }
        }
    }
    // Half of the ends of unitigs that are taken, as each time takes both.
    vector<int> ends(own.size(), 0);
    for (int strand = 0; strand < 2; ++strand) {
        for (int side = 0; side < 2; ++side) {
            flow.ends[strand][side] = each_fit[pair.fits[strand][side]];
            ++ends[flow.ends[strand][side]->unitig / 2];
        }
    }
    for (size_t s = 0; s < steps.size(); ++s) {
        ends[steps[s].from / 2] += flow.steps[s];
        ends[steps[s].to / 2] += flow.steps[s];
    }
    for (const int count : ends) {
        flow.unitigs.push_back(count / 2);
    }
    return flow;
}

optional<size_t> UnitTracer::tails_changed(const array<Path, 2>& paths, const PathPair& other) const {
    // Each path as the unitigs it takes between two flanks, and a pair as how often one follows
    // another in it, whichever way round.
    using Pair = pair<size_t, size_t>;
    const size_t flanks = unitigs.size();
    auto either_way = [](size_t x, size_t y) { return std::min(Pair(x, y), Pair(flip(y), flip(x))); };
    array<vector<size_t>, 2> passed;
    map<Pair, int> gone;
    for (int strand = 0; strand < 2; ++strand) {
        const vector<FlankFit>& first = fits[0][1];
        const bool stops_at_first = std::ranges::any_of(first, [&](const FlankFit& fit) {
            return &fit == paths[strand].stop;
        });
        passed[strand] = paths[strand].unitigs();
        passed[strand].insert(passed[strand].begin(), flanks + 2 * strand);
        passed[strand].push_back(flanks + (stops_at_first ? 4 : 6));
        for (size_t i = 0; i + 1 < passed[strand].size(); ++i) {
            ++gone[either_way(passed[strand][i], passed[strand][i + 1])];
        }
    }
    for (size_t s = 0; s < steps.size(); ++s) {
        if (other.steps[s] > 0) {
            gone[either_way(steps[s].from, steps[s].to)] -= other.steps[s];
        }
    }
    const Flow flow = as_flow(other);
    for (size_t strand = 0; strand < 2; ++strand) {
        --gone[either_way(flanks + 2 * strand, flow.ends[strand][0]->unitig)];
        --gone[either_way(flow.ends[strand][1]->unitig, flanks + 4 + 2 * strand)];
    }
    // Where each path is left, in order. The two change tails at the first of each, and so on.
    map<Pair, int> left = gone;
    array<vector<size_t>, 2> places;
    for (int strand = 0; strand < 2; ++strand) {
        for (size_t i = 0; i + 1 < passed[strand].size(); ++i) {
            if (int& count = left[either_way(passed[strand][i], passed[strand][i + 1])]; count > 0) {
                --count;
                places[strand].push_back(i);
            }
        }
    }
    if (places[0].size() != places[1].size() || places[0].empty()) {
        return nullopt;
    }
    size_t changes = 0;
    for (size_t k = 0; k < places[0].size(); ++k) {
        const size_t i = places[0][k], j = places[1][k];
        ++left[either_way(passed[0][i], passed[1][j + 1])];
        ++left[either_way(passed[1][j], passed[0][i + 1])];
        changes += !(i == 0 && j == 0 && at_end(0))
                   && !(i + 2 == passed[0].size() && j + 2 == passed[1].size() && at_end(1));
    }
    if (std::ranges::any_of(left, [](const auto& change) { return change.second != 0; })) {
        return nullopt;
    }
    return changes;
}

void UnitTracer::say_how_sure(const PathAnswer& answer, const Flow& flow, const array<Path, 2>& paths,
                              UnitPaths& found) const {
    found.cost = answer.best->cost;
    found.joins = 4 + (size_t)std::ranges::count_if(flow.steps, [](int uses) { return uses > 0; });
    for (const vector<double>* dearer : {&answer.without, &answer.fewer, &answer.more}) {
        found.margin = std::min(found.margin, std::ranges::min(*dearer));
    }
    for (size_t u = 0; u < own.size(); ++u) {
        if (std::min(answer.fewer[u], answer.more[u]) <= OPEN_MARGIN) {
            ++found.open_unitigs;
            found.open_bases += unitigs[2 * u].second.size();
        }
    }
    found.open_phase = open_meetings(paths);
    for (const optional<PathPair>& other : answer.rejoined) {
        if (other) {
            const optional<size_t> changes = tails_changed(paths, *other);
            found.open_phase += changes && *changes > 0;
            found.open_order += !changes;
        }
    }
    list_open(answer, paths, found);
}

UnitPaths::OpenPair UnitTracer::differing(const PathPair& best, const PathPair& other,
                                          const array<Path, 2>& paths) const {
    UnitPaths::OpenPair open{.dearer = other.cost - best.cost};
    // The joins, either way round, and the unitigs at the flanks on each side, that it has fewer of.
    auto either_way = [](size_t x, size_t y) { return std::min(pair(x, y), pair(flip(y), flip(x))); };
    set<pair<size_t, size_t>> gone;
    for (size_t s = 0; s < steps.size(); ++s) {
        if (best.steps[s] > other.steps[s]) {
            gone.insert(either_way(steps[s].from, steps[s].to));
        }
    }
    const Flow here = as_flow(best), there = as_flow(other);
    array<map<size_t, int>, 2> ends;
    for (int strand = 0; strand < 2; ++strand) {
        for (int side = 0; side < 2; ++side) {
            ++ends[side][here.ends[strand][side]->unitig];
            --ends[side][there.ends[strand][side]->unitig];
        }
    }
    for (int strand = 0; strand < 2; ++strand) {
        const vector<size_t> passed = paths[strand].unitigs();
        if (ends[0][passed.front()] > 0) {
            open.joins.push_back({strand, 1, false, unitigs[passed.front()].first});
        }
        for (size_t i = 0; i + 1 < passed.size(); ++i) {
            if (gone.contains(either_way(passed[i], passed[i + 1]))) {
                open.joins.push_back({strand, i + 2, false,
                                      unitigs[passed[i]].first + " " + unitigs[passed[i + 1]].first});
            }
        }
        if (ends[1][passed.back()] > 0) {
            open.joins.push_back({strand, passed.size(), true, unitigs[passed.back()].first});
        }
    }
    return open;
}

void UnitTracer::list_open(const PathAnswer& answer, const array<Path, 2>& paths, UnitPaths& found) const {
    using Kind = UnitPaths::OpenPair::Kind;
    // One pair can be the cheapest without each of several joins.
    set<pair<vector<int>, vector<array<size_t, 2>>>> listed;
    for (const optional<PathPair>& other : answer.rejoined) {
        if (!other || !listed.emplace(other->steps, other->fits).second) {
            continue;
        }
        const optional<size_t> changes = tails_changed(paths, *other);
        if (changes && *changes == 0) {
            // Only what is past the end of a chromosome changes.
            continue;
        }
        UnitPaths::OpenPair open = differing(*answer.best, *other, paths);
        open.kind = changes ? Kind::phase : Kind::order;
        found.open_pairs.push_back(std::move(open));
    }
    for (const auto& [kind, dearer, others] : {tuple(Kind::fewer, &answer.fewer, &answer.with_fewer),
                                               tuple(Kind::more, &answer.more, &answer.with_more)}) {
        for (size_t u = 0; u < own.size(); ++u) {
            if ((*dearer)[u] > OPEN_MARGIN || !(*others)[u]) {
                continue;
            }
            UnitPaths::OpenPair open = differing(*answer.best, *(*others)[u], paths);
            open.kind = kind;
            const string& name = unitigs[2 * u].first;
            open.unitig = name.substr(0, name.size() - 1);
            for (int strand = 0; strand < 2; ++strand) {
                const vector<size_t> passed = paths[strand].unitigs();
                for (size_t i = 0; i < passed.size(); ++i) {
                    if (passed[i] / 2 == u) {
                        open.copies.push_back({strand, i + 1, false, unitigs[passed[i]].first});
                    }
                }
            }
            found.open_pairs.push_back(std::move(open));
        }
    }
}

bool UnitTracer::other_than(const Flow& flow) const {
    PathProblem problem = as_problem();
    for (size_t u = 0; u < own.size(); ++u) {
        if (flow.unitigs[u] > 0) {
            problem.most[u] = flow.unitigs[u] - 1;
            if (may_have_paths(problem)) {
                return true;
            }
            problem.most[u] = MOST_USES;
        }
    }
    return false;
}

array<Path, 2> UnitTracer::join_steps(const Flow& flow) const {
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
        walks.push_back(std::move(walk));
    }
    // What none took is loops from unitigs that one of them passes.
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
    if (std::ranges::any_of(left, [](int uses) { return uses > 0; })
        || std::ranges::any_of(walks, [](const Walk& walk) { return walk.to < 0; })) {
        throw std::logic_error("the steps of a unit's alleles are not two paths");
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
            throw std::logic_error("the steps of a unit's alleles are not two paths");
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

void UnitTracer::keep_strands(array<Path, 2>& paths) const {
    const vector<FlankFit>& first = fits[0][1];
    if (std::ranges::any_of(first, [&](const FlankFit& fit) { return &fit == paths[0].stop; })) {
        return;
    }
    // What it costs more for the strands to change flanks on each side.
    array<double, 2> more;
    for (int side = 0; side < 2; ++side) {
        const FlankFit* a = side == 0 ? paths[0].start : paths[0].stop;
        const FlankFit* b = side == 0 ? paths[1].start : paths[1].stop;
        const int of_a = side == 0 ? 0 : 1;
        more[side] = fit_cost(1 - of_a, side, a) + fit_cost(of_a, side, b) - a->cost - b->cost;
    }
    if (std::min(more[0], more[1]) > EVEN) {
        return;
    }
    if (more[0] < more[1]) {
        std::swap(paths[0], paths[1]);
        for (int strand = 0; strand < 2; ++strand) {
            paths[strand].start = fit_there(strand, 0, paths[strand].start);
        }
    } else {
        for (int strand = 0; strand < 2; ++strand) {
            paths[strand].stop = fit_there(strand, 1, paths[strand].stop);
        }
    }
}

size_t UnitTracer::open_meetings(const array<Path, 2>& paths) const {
    const array<vector<size_t>, 2> passed{paths[0].unitigs(), paths[1].unitigs()};
    size_t open = 0;
    // The last such stretch before this one on both paths. What is between the two can change places
    // whatever the flanks are.
    optional<pair<size_t, size_t>> before;
    for (size_t i = 1; i < passed[0].size(); ++i) {
        for (size_t j = 1; j < passed[1].size(); ++j) {
            // Once for each stretch that both take, where they come to it from different unitigs and
            // leave it for different ones.
            if (passed[0][i] != passed[1][j] || passed[0][i - 1] == passed[1][j - 1]) {
                continue;
            }
            open += before && j > before->second;
            before = {i, j};
            const auto [last, other_last] = std::ranges::mismatch(
                passed[0] | std::views::drop(i), passed[1] | std::views::drop(j));
            if (last == passed[0].end() && other_last == passed[1].end()) {
                continue;
            }
            const double now = fit_cost(0, 1, paths[0].stop) + fit_cost(1, 1, paths[1].stop);
            const double changed = fit_cost(0, 1, paths[1].stop) + fit_cost(1, 1, paths[0].stop);
            open += changed <= now + OPEN_MARGIN;
        }
    }
    return open;
}

optional<ScaffoldedAllele> UnitTracer::spell(const Path& path, int strand, vector<size_t>& gaps) const {
    // The stretches of unitigs and contigs from the start of the first unitig to the end of the
    // last, each from where the one before stops.
    struct Stretch {
        const NamedBases* source;
        size_t from;
        size_t to;
        /// `ScaffoldInterval::place`.
        size_t place = 0;
        /// `ScaffoldInterval::source_cut`.
        size_t cut = 0;
    };
    // What is left off the start of an oriented unitig. A gap has nothing left off.
    auto cut_before = [&](size_t x) { return x / 2 < cut.size() ? cut[x / 2][x % 2] : 0; };
    vector<Stretch> stretches;
    if (path.start->contig) {
        stretches.push_back({&contigs[*path.start->contig], path.start->contig_from, path.start->contig_to});
    }
    size_t place = 1;
    stretches.push_back({&unitigs[path.start->unitig], path.start->at,
                         unitigs[path.start->unitig].second.size(), place, cut_before(path.start->unitig)});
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
                             next.second.size(), ++place, cut_before(step.to)});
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
            .source_from = (int64_t)one.from, .source_to = (int64_t)one.to, .place = one.place,
            .source_cut = (int64_t)one.cut});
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

vector<UnitPaths::BareEnd> UnitTracer::bare_ends(
        const array<Path, 2>& paths, const array<optional<ScaffoldedAllele>, 2>& alleles) const {
    vector<UnitPaths::BareEnd> bare;
    if (options.telomere.empty()) {
        return bare;
    }
    for (int side = 0; side < 2; ++side) {
        for (int strand = 0; strand < 2 && at_end(side); ++strand) {
            const string& bases = alleles[strand]->bases;
            const size_t most = std::min(TELOMERE_WITHIN, bases.size());
            // Read towards the end of the chromosome, on either side.
            const string tip = side == 0 ? reverse_complement(bases.substr(0, most))
                                         : bases.substr(bases.size() - most);
            if (!ends_in_telomere(tip, options.telomere)) {
                bare.push_back({.strand = strand, .side = side});
            }
        }
    }
    if (bare.empty()) {
        return bare;
    }
    vector<char> telomeric;
    for (const auto& [name, bases] : unitigs) {
        telomeric.push_back(ends_in_telomere(bases, options.telomere));
    }
    // Each link is there one way round (`find_steps`).
    vector<vector<pair<size_t, size_t>>> from(unitigs.size());
    for (const Step& step : steps) {
        if (step.linked) {
            from[step.from].emplace_back(step.to, step.overlap);
            from[flip(step.to)].emplace_back(flip(step.from), step.overlap);
        }
    }
    for (UnitPaths::BareEnd& end : bare) {
        end.telomeres = std::ranges::count(telomeric, 1);
        const Path& path = paths[end.strand];
        // The nearest first, by the bases past the allele's end.
        std::priority_queue<pair<size_t, size_t>, vector<pair<size_t, size_t>>, std::greater<>> next;
        next.emplace(0, end.side == 0 ? flip(path.start->unitig) : path.stop->unitig);
        vector<char> seen(unitigs.size(), 0);
        while (!next.empty() && !end.to_telomere) {
            const auto [past, x] = next.top();
            next.pop();
            if (seen[x]) {
                continue;
            }
            seen[x] = 1;
            if (telomeric[x]) {
                end.to_telomere = past;
            }
            for (const auto& [y, overlap] : from[x]) {
                next.emplace(past + unitigs[y].second.size() - overlap, y);
            }
        }
    }
    return bare;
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
    StageTimer timed("paths: steps", 2.0);
    find_steps();
    timed.next("paths: flanks");
    find_flanks();
    timed.next("paths: evidence");
    own = own_evidence({this});
    if (options.gaps) {
        add_gap();
    }
    timed.next("paths: search");
    const PathAnswer answer = cheapest_paths(as_problem(), OPEN_MARGIN, SEARCH_BUDGET);
    timed.next("paths: alleles spelled");
    best.least = answer.least;
    best.proved = answer.proved;
    if (!answer.best) {
        best.declined = answer.proved ? "nopath" : "undecided";
    } else {
        best = alleles_of(answer, as_flow(*answer.best).unitigs);
    }
    best.unlinked = assembled->unlinked;
    return best;
}

array<Path, 2> UnitTracer::paths_of(const Flow& flow) const {
    array<Path, 2> paths = join_steps(flow);
    change_tails(paths);
    keep_strands(paths);
    return paths;
}

UnitPaths UnitTracer::alleles_of(const PathAnswer& answer, const vector<int>& taken) const {
    UnitPaths best;
    best.least = answer.least;
    best.proved = answer.proved;
    const Flow flow = as_flow(*answer.best);
    const array<Path, 2> paths = paths_of(flow);
    say_how_sure(answer, flow, paths, best);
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
    const vector<char> joined = joined_to_flanks();
    for (size_t u = 0; u < own.size(); ++u) {
        if (taken[u] == 0 && gap != 2 * u) {
            const auto& [name, bases] = unitigs[2 * u];
            ++best.left_unitigs;
            best.left_bases += bases.size();
            if (!joined[u]) {
                best.apart.emplace_back(name.substr(0, name.size() - 1), bases.size());
            }
        }
        all += own[u];
        best.unused += taken[u] == 0 ? own[u] : 0.0;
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
            own_flanks && answer.proved && answer.margins_proved && best.open_phase == 0 && best.open_order == 0 && !at_end(0) && !at_end(1) && !path.start->contig && !path.stop->contig
            && std::ranges::all_of(path.steps, &Step::linked)
            && std::ranges::none_of(path.unitigs(), [&](size_t x) { return taken[x / 2] > 1; });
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
    if (best.declined.empty()) {
        best.bare_ends = bare_ends(paths, best.alleles);
        if (!best.bare_ends.empty()) {
            best.declined = "no-telomere";
        }
    }
    if (!best.declined.empty()) {
        best.alleles = {};
        return best;
    }
    for (const Path& path : paths) {
        for (const size_t x : path.unitigs()) {
            const string& name = unitigs[x].first;
            ++best.taken[name.substr(0, name.size() - 1)];
        }
    }
    drop_flanks(best.alleles);
    best.left_out = fill_ends(best.alleles);
    // An end without its tail goes on to what it is joined to, as one that the assembler links does.
    vector<UnitigLink> ways = links;
    for (const UnitigGraph::TailJoin& join : tail_joins) {
        ways.push_back(join.link);
    }
    mark_crossings(best.alleles, ways);
    return best;
}

void UnitTracer::open_with(const array<Path, 2>& paths, const array<Path, 2>& others,
                           UnitPaths& found) const {
    for (const Path& path : paths) {
        const vector<size_t> passed = path.unitigs();
        for (const Path& other : others) {
            vector<size_t> theirs = other.unitigs();
            for (int way = 0; way < 2; ++way) {
                // The places that both pass, and between each two the ways that they go.
                optional<pair<size_t, size_t>> last;
                for (size_t i = 0; i < passed.size(); ++i) {
                    const size_t j = std::ranges::find(theirs, passed[i]) - theirs.begin();
                    if (j == theirs.size()) {
                        continue;
                    }
                    if (last && j > last->second && (i > last->first + 1 || j > last->second + 1)) {
                        ++found.open_shared;
                        for (size_t k = last->first + 1; k < i; ++k) {
                            found.open_shared_bases += unitigs[passed[k]].second.size();
                        }
                    }
                    last = {i, j};
                }
                std::ranges::reverse(theirs);
                for (size_t& x : theirs) {
                    x = flip(x);
                }
            }
        }
    }
}

PathAnswer UnitTracer::part_of(const PathAnswer& answer, const PathProblem& problem,
                               const vector<const UnitTracer*>& units, size_t place) {
    if (units.size() == 1) {
        return answer;
    }
    constexpr double none = std::numeric_limits<double>::infinity();
    const UnitTracer& unit = *units[place];
    const size_t steps = problem.steps.size();
    // The unit's fits among all.
    size_t first = 0;
    auto fits_of = [](const UnitTracer& one) {
        size_t count = 0;
        for (const auto& strand : one.fits) {
            count += strand[0].size() + strand[1].size();
        }
        return count;
    };
    for (size_t before = 0; before < place; ++before) {
        first += fits_of(*units[before]);
    }
    auto share_of = [&](const PathPair& all) {
        PathPair own{.steps = all.of_unit[place],
                     .fits = {all.fits.begin() + 2 * (long)place, all.fits.begin() + 2 * (long)place + 2},
                     .cost = 0.0};
        for (size_t s = 0; s < steps; ++s) {
            own.cost += own.steps[s] * problem.steps[s].cost;
        }
        for (array<size_t, 2>& strand : own.fits) {
            for (size_t& fit : strand) {
                own.cost += problem.fits[fit].cost;
                fit -= first;
            }
        }
        return own;
    };
    PathAnswer part;
    part.best = share_of(*answer.best);
    // The unit's share of another answer, which costs as much more than its best as that answer does.
    auto other_share = [&](const PathPair& all) {
        PathPair own = share_of(all);
        own.cost = part.best->cost + all.cost - answer.best->cost;
        return own;
    };
    part.proved = answer.proved;
    part.margins_proved = answer.margins_proved;
    part.least = part.best->cost - (answer.best->cost - answer.least);
    // Whether the unit's paths are others in another answer.
    auto differs = [&](const PathPair& other) {
        const PathPair own = share_of(other);
        return own.steps != part.best->steps || own.fits != part.best->fits;
    };
    const vector<int> times = unit.as_flow(*part.best).unitigs;
    part.without.assign(steps + fits_of(unit), none);
    part.rejoined.resize(part.without.size());
    for (size_t j = 0; j < part.without.size(); ++j) {
        const size_t of_all = j < steps ? j : j + first;
        if (j < steps && part.best->steps[j] == 0) {
            continue;
        }
        part.without[j] = answer.without[of_all];
        if (const optional<PathPair>& other = answer.rejoined[of_all]; other && differs(*other)) {
            part.rejoined[j] = other_share(*other);
        }
    }
    part.fewer.assign(times.size(), none);
    part.more.assign(times.size(), none);
    part.with_fewer.resize(times.size());
    part.with_more.resize(times.size());
    for (size_t u = 0; u < times.size(); ++u) {
        // Where the search for it did not end it may be any unit's that it is about.
        const optional<PathPair>&fewer = answer.with_fewer[u], &more = answer.with_more[u];
        if (fewer ? differs(*fewer) : times[u] > 0) {
            part.fewer[u] = answer.fewer[u];
            part.with_fewer[u] = fewer ? optional(other_share(*fewer)) : nullopt;
        }
        if (!more || differs(*more)) {
            part.more[u] = answer.more[u];
            part.with_more[u] = more ? optional(other_share(*more)) : nullopt;
        }
    }
    return part;
}

PoolPaths UnitTracer::run_all(vector<UnitTracer>& units) {
    PoolPaths pool;
    pool.units.resize(units.size());
    units.front().find_steps();
    pool.unlinked = units.front().assembled->unlinked;
    vector<const UnitTracer*> tracing;
    for (UnitTracer& unit : units) {
        unit.find_flanks();
        tracing.push_back(&unit);
    }
    // What is in the flanks of a unit without paths is still outside of the others.
    vector<double> own = own_evidence(tracing);
    if (units.front().options.gaps) {
        units.front().add_gap();
        own.push_back(0.0);
    }
    for (UnitTracer& unit : units) {
        unit.own = own;
    }
    PathProblem problem;
    PathAnswer answer;
    // One budget for all that is searched here, however many units there are and however often.
    auto count = [&](const PathAnswer& found) {
        pool.spent += found.spent;
        pool.matchings += found.matchings;
    };
    auto decline = [&](const UnitTracer* unit, const string& why) {
        UnitPaths& paths = pool.units[(size_t)(unit - units.data())];
        paths.proved = why != "undecided";
        paths.declined = why;
    };
    // A unit that has no paths alone would leave none for all together.
    if (units.size() > 1) {
        vector<const UnitTracer*> with_paths;
        for (const UnitTracer* unit : tracing) {
            const PathAnswer alone = any_paths(unit->as_problem(),
                                               (SEARCH_BUDGET - pool.spent) / (double)(units.size() + 1));
            count(alone);
            if (alone.pathless.empty()) {
                with_paths.push_back(unit);
            } else {
                decline(unit, alone.proved ? "nopath" : "undecided");
            }
        }
        tracing = std::move(with_paths);
    }
    while (!tracing.empty()) {
        problem = tracing.front()->as_problem();
        problem.units = (int)tracing.size();
        for (size_t k = 1; k < tracing.size(); ++k) {
            for (PathProblem::Fit fit : tracing[k]->as_problem().fits) {
                fit.strand += 2 * (int)k;
                problem.fits.push_back(fit);
            }
        }
        answer = cheapest_paths(problem, OPEN_MARGIN, SEARCH_BUDGET - pool.spent);
        count(answer);
        pool.groups = answer.groups;
        if (answer.best) {
            break;
        }
        // The units that share unitigs with none of those without paths are still to be traced.
        for (const size_t k : answer.pathless) {
            decline(tracing[k], !answer.proved ? "undecided" : units.size() > 1 ? "crowded" : "nopath");
            tracing[k] = nullptr;
        }
        std::erase(tracing, nullptr);
    }
    if (tracing.empty()) {
        // They are all declined, and where not for one reason it is the least certain that counts.
        for (const string why : {"undecided", "crowded", "nopath"}) {
            if (std::ranges::any_of(pool.units, [&](const UnitPaths& one) { return one.declined == why; })) {
                pool.declined = why;
                break;
            }
        }
        pool.proved = pool.declined != "undecided";
        pool.least = pool.declined == "crowded" ? answer.least : 0.0;
        return pool;
    }
    pool.cost = answer.best->cost;
    pool.least = answer.least;
    pool.proved = answer.proved;
    for (const vector<double>* dearer : {&answer.without, &answer.fewer, &answer.more}) {
        pool.margin = std::min(pool.margin, std::ranges::min(*dearer));
    }
    vector<int> taken(own.size(), 0), by(own.size(), 0);
    vector<PathAnswer> parts;
    vector<array<Path, 2>> paths;
    for (size_t k = 0; k < tracing.size(); ++k) {
        parts.push_back(part_of(answer, problem, tracing, k));
        const Flow flow = tracing[k]->as_flow(*parts.back().best);
        paths.push_back(tracing[k]->paths_of(flow));
        for (size_t u = 0; u < own.size(); ++u) {
            taken[u] += flow.unitigs[u];
            by[u] += flow.unitigs[u] > 0;
        }
    }
    for (size_t u = 0; u < own.size(); ++u) {
        const size_t bases = units.front().unitigs[2 * u].second.size();
        if (by[u] > 1 && units.front().gap != 2 * u) {
            ++pool.shared_unitigs;
            pool.shared_bases += bases;
        }
        if (std::min(answer.fewer[u], answer.more[u]) <= OPEN_MARGIN) {
            ++pool.open_unitigs;
            pool.open_bases += bases;
        }
    }
    for (size_t k = 0; k < tracing.size(); ++k) {
        UnitPaths& found = pool.units[(size_t)(tracing[k] - units.data())];
        found = tracing[k]->alleles_of(parts[k], taken);
        for (size_t other = 0; other < tracing.size(); ++other) {
            if (other != k) {
                tracing[k]->open_with(paths[k], paths[other], found);
            }
        }
    }
    return pool;
}

}

string open_lines(const UnitPaths& paths, const string& about) {
    using OpenPair = UnitPaths::OpenPair;
    std::ostringstream lines;
    // Where a unitig of a strand's path is on its allele, or, of one that gives the allele no bases, the
    // place of the next.
    auto on_allele = [&](const OpenPair::Place& at, bool join) {
        const ScaffoldedAllele& allele = *paths.alleles[at.strand];
        lines << " strand " << at.strand << ' ';
        const auto stretch = std::ranges::find_if(allele.provenance, [&](const ScaffoldInterval& one) {
            return one.place >= at.unitig;
        });
        if (stretch == allele.provenance.end()) {
            lines << allele.bases.size();
        } else if (!join) {
            lines << stretch->from << '-' << stretch->to;
        } else if (at.after) {
            lines << stretch->to;
        } else if (at.unitig == 1) {
            lines << stretch->from;
        } else {
            // The unitig's bases from its overlap with the one before are the allele's.
            const auto overlap = (size_t)std::max<int64_t>(stretch->source_from, 0);
            lines << stretch->from - std::min(stretch->from, overlap) << '-' << stretch->from;
        }
        lines << ' ' << at.names;
    };
    for (const OpenPair& open : paths.open_pairs) {
        if (!paths.alleles[0] || !paths.alleles[1]) {
            break;
        }
        lines << about << ": open ";
        switch (open.kind) {
        case OpenPair::Kind::phase: lines << "phase"; break;
        case OpenPair::Kind::order: lines << "order"; break;
        case OpenPair::Kind::fewer: lines << "unitig, once less " << open.unitig; break;
        case OpenPair::Kind::more: lines << "unitig, once more " << open.unitig; break;
        }
        lines << std::fixed << std::setprecision(3) << ", " << open.dearer << " dearer";
        if (open.kind == OpenPair::Kind::fewer || open.kind == OpenPair::Kind::more) {
            lines << "; taken at";
            for (const OpenPair::Place& at : open.copies) {
                on_allele(at, false);
                lines << ',';
            }
        }
        lines << "; joins";
        for (const OpenPair::Place& at : open.joins) {
            on_allele(at, true);
            lines << ',';
        }
        lines << endl;
    }
    return lines.str();
}

bool ends_in_telomere(const string& bases, const string& motif) {
    if (motif.empty()) {
        return false;
    }
    const size_t from = bases.size() - std::min(TELOMERE_WITHIN, bases.size());
    // Where the copies start that the window ending at the last one holds.
    std::deque<size_t> copies;
    for (size_t at = bases.find(motif, from); at != string::npos; at = bases.find(motif, at + motif.size())) {
        copies.push_back(at);
        while (copies.front() + TELOMERE_WINDOW <= at) {
            copies.pop_front();
        }
        if (2 * copies.size() * motif.size() >= TELOMERE_WINDOW) {
            return true;
        }
    }
    return false;
}

void mark_crossings(array<optional<ScaffoldedAllele>, 2>& alleles, const vector<UnitigLink>& links) {
    if (!alleles[0] || !alleles[1]) {
        return;
    }
    // The names of what each end goes on to, either way round.
    set<pair<string, string>> linked;
    for (const UnitigLink& link : links) {
        linked.emplace(link.from + (link.from_reverse ? "-" : "+"), link.to + (link.to_reverse ? "-" : "+"));
        linked.emplace(link.to + (link.to_reverse ? "+" : "-"), link.from + (link.from_reverse ? "+" : "-"));
    }
    auto unitig = [](const string& name) { return string_view(name).substr(0, name.size() - 1); };
    size_t number = 0;
    vector<ScaffoldInterval>& first = alleles[0]->provenance;
    vector<ScaffoldInterval>& second = alleles[1]->provenance;
    for (size_t i = 1; i < first.size(); ++i) {
        for (size_t j = 1; j < second.size() && first[i].crossing == 0; ++j) {
            if (second[j].crossing == 0 && unitig(first[i - 1].source) != unitig(second[j - 1].source)
                && unitig(first[i].source) != unitig(second[j].source)
                && linked.contains({first[i - 1].source, first[i].source})
                && linked.contains({second[j - 1].source, second[j].source})
                && linked.contains({first[i - 1].source, second[j].source})
                && linked.contains({second[j - 1].source, first[i].source})) {
                first[i].crossing = second[j].crossing = ++number;
            }
        }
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

PoolPaths trace_units(const UnitigGraph& graph, const vector<NamedBases>& contigs,
                      const vector<array<ScaffoldGuide, 2>>& guides, const PathAligner& align,
                      const UnitPathOptions& options) {
    if (graph.unitigs.empty() || guides.empty()) {
        return PoolPaths{.units = vector<UnitPaths>(guides.size(), UnitPaths{.declined = "nopath"}),
                         .declined = "nopath"};
    }
    vector<UnitTracer> units;
    units.reserve(guides.size());
    units.emplace_back(graph, contigs, guides.front(), align, options);
    for (size_t k = 1; k < guides.size(); ++k) {
        units.emplace_back(units.front(), guides[k]);
    }
    return UnitTracer::run_all(units);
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

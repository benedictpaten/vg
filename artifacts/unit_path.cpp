#include "unit_path.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <fstream>
#include <map>
#include <numeric>
#include <queue>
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

/// The bases over whose number the cost of an overlap or a flank fit is one difference.
constexpr double LENGTH_COST = 1e4;

/// An end of a unitig: its place among the unitigs, and whether it is where the unitig stops, read
/// forwards, or where it starts.
using UnitigEnd = pair<size_t, bool>;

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

/// Return about how many differences there are between `a` and `b`: the distinct k-mers of one that
/// the other lacks, over the length of one, whichever way round gives fewer.
double differences_between(const string& a, const string& b) {
    auto kmers = [](const string& bases) {
        vector<uint64_t> codes;
        codes.reserve(bases.size());
        for_each_kmer(bases, [&](size_t, uint64_t forward, uint64_t) { codes.push_back(forward); });
        std::ranges::sort(codes);
        codes.erase(std::unique(codes.begin(), codes.end()), codes.end());
        return codes;
    };
    const vector<uint64_t> in_a = kmers(a);
    const vector<uint64_t> in_b = kmers(b);
    vector<uint64_t> both;
    std::ranges::set_intersection(in_a, in_b, std::back_inserter(both));
    return (double)(std::min(in_a.size(), in_b.size()) - both.size()) / (double)PATH_KMER;
}

}

vector<NamedBases> join_unitigs(const UnitigGraph& graph) {
    const vector<NamedBases>& unitigs = graph.unitigs;
    unordered_map<string, size_t> place;
    for (size_t u = 0; u < unitigs.size(); ++u) {
        place.emplace(unitigs[u].first, u);
    }
    // The longest overlap of each pair of ends, the lower by name first.
    auto named = [&](const UnitigEnd& end) { return pair(unitigs[end.first].first, end.second); };
    map<pair<UnitigEnd, UnitigEnd>, size_t> overlaps;
    for (const UnitigLink& link : graph.links) {
        const auto from = place.find(link.from);
        const auto to = place.find(link.to);
        if (from == place.end() || to == place.end() || from == to) {
            continue;
        }
        pair<UnitigEnd, UnitigEnd> ends{{from->second, !link.from_reverse},
                                        {to->second, link.to_reverse}};
        if (named(ends.second) < named(ends.first)) {
            std::swap(ends.first, ends.second);
        }
        size_t& longest = overlaps[ends];
        longest = std::max(longest, link.overlap);
    }
    vector<tuple<size_t, UnitigEnd, UnitigEnd>> longest_first;
    for (const auto& [ends, overlap] : overlaps) {
        longest_first.emplace_back(overlap, ends.first, ends.second);
    }
    std::ranges::sort(longest_first, [&](const auto& a, const auto& b) {
        if (get<0>(a) != get<0>(b)) {
            return get<0>(a) > get<0>(b);
        }
        return tuple(named(get<1>(a)), named(get<2>(a))) < tuple(named(get<1>(b)), named(get<2>(b)));
    });
    map<UnitigEnd, pair<UnitigEnd, size_t>> joined;
    for (const auto& [overlap, x, y] : longest_first) {
        if (!joined.contains(x) && !joined.contains(y)) {
            joined[x] = {y, overlap};
            joined[y] = {x, overlap};
        }
    }
    auto number = [](const string& name) {
        string number = name.size() > 3 ? name.substr(3) : string();
        number.erase(0, std::min(number.find_first_not_of('0'), number.size()));
        while (!number.empty() && number.back() == 'l') {
            number.pop_back();
        }
        return number;
    };
    vector<size_t> order(unitigs.size());
    std::iota(order.begin(), order.end(), 0);
    std::ranges::stable_sort(order, std::greater<>(),
                             [&](size_t u) { return unitigs[u].second.size(); });
    vector<char> taken(unitigs.size(), 0);
    vector<NamedBases> pieces;
    for (const size_t start : order) {
        if (taken[start]) {
            continue;
        }
        // Go back to the first unitig of the piece, or once round where it is a circle, and then
        // read it out.
        UnitigEnd at{start, false};
        set<size_t> passed{start};
        for (auto on = joined.find(at); on != joined.end(); on = joined.find(at)) {
            const auto [unitig, stop] = on->second.first;
            if (!passed.insert(unitig).second) {
                break;
            }
            at = {unitig, !stop};
        }
        NamedBases piece{"j", ""};
        for (size_t skip = 0;;) {
            const auto [unitig, reverse] = at;
            taken[unitig] = 1;
            const string& bases = unitigs[unitig].second;
            const string read = reverse ? reverse_complement(bases) : bases;
            piece.first += "_" + number(unitigs[unitig].first) + (reverse ? "-" : "+");
            piece.second += read.substr(std::min(skip, read.size()));
            const auto on = joined.find({unitig, !reverse});
            if (on == joined.end() || taken[on->second.first.first]) {
                break;
            }
            tie(at, skip) = on->second;
        }
        pieces.push_back(std::move(piece));
    }
    return pieces;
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

/// A way from the end of one oriented piece to the start of another.
struct Step {
    double cost = 0.0;
    /// The piece it goes to.
    size_t to = 0;
    /// The contig that bridges the two, as oriented in `UnitTracer::contigs`, and the stretch of it
    /// between them; or none where the pieces overlap.
    optional<size_t> contig;
    size_t contig_from = 0;
    size_t contig_to = 0;
    /// The bases left off the end of the first piece and off the start of the second.
    size_t trim = 0;
    size_t skip = 0;
};

/// Where a strand's flank ends on an oriented piece, and what its fit costs.
struct FlankFit {
    size_t piece = 0;
    double cost = 0.0;
    size_t at = 0;
    /// The contig that bridges the flank and the piece, as oriented in `UnitTracer::contigs`, and
    /// the stretch of it between them; or none where the piece holds the flank.
    optional<size_t> contig;
    size_t contig_from = 0;
    size_t contig_to = 0;
};

/// A strand's path from flank to flank.
struct Path {
    double cost = 0.0;
    /// Where it starts on its first piece, the steps from there, and where it stops on its last.
    const FlankFit* start = nullptr;
    vector<const Step*> steps;
    const FlankFit* stop = nullptr;
};

/// The stretch of a piece that a path takes, on the piece read forwards.
struct Taken {
    size_t piece = 0;
    size_t from = 0;
    size_t to = 0;
};

/// Where a piece's end stops, or its start begins, on a target: the place, the bases of the piece
/// beyond it, the differences, and the piece.
using Landing = tuple<size_t, size_t, size_t, size_t>;

/// The work of `trace_unit`. An oriented piece, or contig, is twice its place, and one more where
/// it is reversed.
class UnitTracer {
public:
    UnitTracer(const vector<NamedBases>& pieces, const vector<NamedBases>& contigs,
               const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
               const UnitPathOptions& options);

    UnitPaths run();

private:
    /// Return `sequences`, each forwards and then reversed, its name with `+` or `-` after it.
    static vector<NamedBases> both_ways(const vector<NamedBases>& sequences);

    /// Find the steps between the pieces.
    void find_steps();

    /// Find where the strands' flanks are on the pieces, or on contigs that hold an end of one.
    void find_flanks();

    /// Return which pieces a path that starts on a piece of `from` (`side` 0) goes on to, or a path
    /// that stops on one (`side` 1) comes from.
    vector<char> led_to_from(const vector<FlankFit>& from, int side) const;

    /// Return where the end of `flank` at the unit is on `target`, where `hit` aligns the two up to
    /// near it. `side` is 0 for a flank before the unit and 1 for one after it.
    static size_t bound_on(const string& target, const string& flank, const PathHit& hit, int side);

    /// Return the stretches of contigs that `path` takes, in order.
    vector<string> bridges_of(const Path& path) const;

    /// Return the paths of strand `strand`, the cheapest first.
    vector<Path> paths_of(int strand) const;

    /// Return what `path` takes of each piece, in order.
    vector<Taken> taken_by(const Path& path) const;

    /// Return the allele `path` spells for strand `strand`.
    ScaffoldedAllele spell(const Path& path, int strand) const;

    const vector<NamedBases> pieces;
    const vector<NamedBases> contigs;
    const array<ScaffoldGuide, 2>& guides;
    const PathAligner& align;
    const UnitPathOptions& options;
    unordered_map<string, size_t> piece_named;
    /// The steps from each piece, the cheapest first, one to each other piece.
    vector<vector<Step>> steps;
    /// Where a piece's end stops (0), or its start begins (1), on each contig.
    vector<array<vector<Landing>, 2>> on_contigs;
    /// Each strand's fits of its flank before the unit and of that after it.
    array<array<vector<FlankFit>, 2>, 2> fits;
};

UnitTracer::UnitTracer(const vector<NamedBases>& pieces, const vector<NamedBases>& contigs,
                       const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
                       const UnitPathOptions& options)
    : pieces(both_ways(pieces)), contigs(both_ways(contigs)), guides(guides), align(align),
      options(options), steps(this->pieces.size()) {
    for (size_t p = 0; p < this->pieces.size(); ++p) {
        piece_named.emplace(this->pieces[p].first, p);
    }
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
    // The two ends of each piece, to be aligned to the pieces and the contigs.
    vector<NamedBases> tips;
    for (const auto& [name, bases] : pieces) {
        tips.emplace_back(name + "|E",
                          bases.substr(bases.size() - std::min(options.tip, bases.size())));
        tips.emplace_back(name + "|S", bases.substr(0, options.tip));
    }
    auto landings = [&](const vector<NamedBases>& targets, bool on_pieces) {
        unordered_map<string, size_t> named;
        for (size_t t = 0; t < targets.size(); ++t) {
            named.emplace(targets[t].first, t);
        }
        vector<array<vector<Landing>, 2>> found(targets.size());
        if (targets.empty()) {
            return found;
        }
        for (const PathHit& hit : align(tips, targets)) {
            const size_t target = named.at(hit.target);
            const size_t piece = piece_named.at(hit.query.substr(0, hit.query.size() - 2));
            if (hit.target_to - hit.target_from < options.min_overlap
                || (on_pieces && target / 2 == piece / 2)) {
                continue;
            }
            const size_t before = hit.query_from;
            const size_t after = hit.query_length - hit.query_to;
            const size_t slack = options.end_slack;
            if (hit.query.back() == 'E') {
                if (after < slack && (before < slack || hit.target_from < slack)) {
                    found[target][0].emplace_back(hit.target_to, after, hit.differences, piece);
                }
            } else if (before < slack
                       && (after < slack || hit.target_length - hit.target_to < slack)) {
                found[target][1].emplace_back(hit.target_from, before, hit.differences, piece);
            }
        }
        return found;
    };
    const vector<array<vector<Landing>, 2>> on_pieces = landings(pieces, true);
    for (size_t y = 0; y < pieces.size(); ++y) {
        for (const auto& [to, trim, differences, x] : on_pieces[y][0]) {
            // The start of the one has to be on the other as far from its end.
            const size_t length = pieces[x].second.size();
            const bool agreed = std::ranges::any_of(on_pieces[x][1], [&, to = to](const Landing& start) {
                const int64_t overlap = (int64_t)length - (int64_t)get<0>(start);
                return get<3>(start) == y
                       && std::abs(overlap - (int64_t)to) <= (int64_t)(options.end_slack + to / 100);
            });
            if (!agreed || to >= length || to + options.end_slack >= pieces[y].second.size()) {
                continue;
            }
            const double cost = differences_between(pieces[x].second.substr(length - to),
                                                    pieces[y].second.substr(0, to))
                                + LENGTH_COST / (double)to;
            steps[x].push_back(Step{.cost = cost, .to = y, .trim = trim, .skip = to});
        }
    }
    on_contigs = landings(contigs, false);
    for (size_t t = 0; t < contigs.size(); ++t) {
        for (vector<Landing>& side : on_contigs[t]) {
            std::ranges::sort(side, {}, [&](const Landing& landing) {
                const auto& [at, beyond, differences, piece] = landing;
                return tuple(at, beyond, differences, pieces[piece].first);
            });
        }
        for (const auto& [from, trim, end_differences, x] : on_contigs[t][0]) {
            for (const auto& [to, skip, start_differences, y] : on_contigs[t][1]) {
                if (to >= from && to - from <= options.max_bridge && x / 2 != y / 2) {
                    steps[x].push_back(Step{.cost = (double)(end_differences + start_differences) + 1.0,
                                            .to = y, .contig = t, .contig_from = from,
                                            .contig_to = to, .trim = trim, .skip = skip});
                }
            }
        }
    }
    // Of several ways from one piece to another, the cheapest, and an overlap over a bridge.
    for (vector<Step>& from : steps) {
        std::ranges::stable_sort(from, {}, [&](const Step& step) {
            return tuple(step.cost, pieces[step.to].first, !step.contig);
        });
        set<size_t> reached;
        std::erase_if(from, [&](const Step& step) { return !reached.insert(step.to).second; });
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

vector<char> UnitTracer::led_to_from(const vector<FlankFit>& from, int side) const {
    vector<vector<size_t>> next(pieces.size());
    for (size_t x = 0; x < pieces.size(); ++x) {
        for (const Step& step : steps[x]) {
            side == 0 ? next[x].push_back(step.to) : next[step.to].push_back(x);
        }
    }
    vector<char> reached(pieces.size(), 0);
    vector<size_t> open;
    for (const FlankFit& fit : from) {
        open.push_back(fit.piece);
    }
    while (!open.empty()) {
        const size_t piece = open.back();
        open.pop_back();
        for (const size_t to : next[piece]) {
            if (!reached[to]) {
                reached[to] = 1;
                open.push_back(to);
            }
        }
    }
    return reached;
}

void UnitTracer::find_flanks() {
    // The pieces and then the contigs, which `FlankFit::piece` counts on through here.
    vector<NamedBases> targets = pieces;
    targets.insert(targets.end(), contigs.begin(), contigs.end());
    unordered_map<string, size_t> named;
    for (size_t t = 0; t < targets.size(); ++t) {
        named.emplace(targets[t].first, t);
    }
    // Each strand's flank before the unit and after it: the bases nearest the unit, and all.
    array<array<array<vector<FlankFit>, 2>, 2>, 2> found;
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
            if (beyond > options.end_slack || aligned < options.min_overlap) {
                continue;
            }
            const size_t target = named.at(hit.target);
            found[whole][strand][side].push_back(FlankFit{
                .piece = target, .cost = (double)hit.differences + LENGTH_COST / (double)aligned,
                .at = bound_on(targets[target].second, flanks[2 * strand + side].second, hit, side)});
        }
    }
    auto cheapest_on = [](const vector<FlankFit>& on, size_t target) {
        const FlankFit* cheapest = nullptr;
        for (const FlankFit& fit : on) {
            if (fit.piece == target
                && (!cheapest || pair(fit.cost, fit.at) < pair(cheapest->cost, cheapest->at))) {
                cheapest = &fit;
            }
        }
        return cheapest;
    };
    for (int strand = 0; strand < 2; ++strand) {
        for (int side = 0; side < 2; ++side) {
            // Of several ways onto a piece, the cheapest, and one with no bridge over a bridge.
            auto add = [&](const FlankFit& fit) {
                vector<FlankFit>& on = fits[strand][side];
                const auto known = std::ranges::find(on, fit.piece, &FlankFit::piece);
                if (known == on.end()) {
                    on.push_back(fit);
                } else if (tuple(fit.cost, fit.contig.has_value(), fit.at)
                           < tuple(known->cost, known->contig.has_value(), known->at)) {
                    *known = fit;
                }
            };
            // The flank on contigs, for the pieces that no piece holding it leads to.
            vector<FlankFit> on_contig;
            for (FlankFit fit : found[0][strand][side]) {
                const FlankFit* to_own = cheapest_on(found[1][strand][side], fit.piece);
                const FlankFit* to_other = cheapest_on(found[1][1 - strand][side], fit.piece);
                if (to_own && to_other) {
                    fit.cost += std::max(0.0, to_own->cost - to_other->cost);
                }
                if (fit.piece < pieces.size()) {
                    add(fit);
                } else {
                    on_contig.push_back(fit);
                }
            }
            const vector<char> led_to = led_to_from(fits[strand][side], side);
            for (const FlankFit& fit : on_contig) {
                // The contig goes on from the flank to each piece whose near end it holds.
                const size_t contig = fit.piece - pieces.size();
                for (const auto& [at, beyond, differences, piece] : on_contigs[contig][1 - side]) {
                    const size_t from = side == 0 ? fit.at : at;
                    const size_t to = side == 0 ? at : fit.at;
                    if (!led_to[piece] && from <= to && to - from <= options.max_bridge) {
                        add(FlankFit{.piece = piece, .cost = fit.cost + (double)differences + 1.0,
                                     .at = side == 0 ? beyond : pieces[piece].second.size() - beyond,
                                     .contig = contig, .contig_from = from, .contig_to = to});
                    }
                }
            }
        }
    }
}

vector<Path> UnitTracer::paths_of(int strand) const {
    /// A path so far, and the piece it is at from `from` on, or no piece where it is whole.
    struct Reached {
        Path path;
        optional<size_t> piece;
        size_t from = 0;
        size_t order = 0;
    };
    // The cheapest first, and of equals the one found first.
    auto later = [](const Reached& a, const Reached& b) {
        return pair(a.path.cost, a.order) > pair(b.path.cost, b.order);
    };
    std::priority_queue<Reached, vector<Reached>, decltype(later)> open(later);
    size_t made = 0;
    for (const FlankFit& fit : fits[strand][0]) {
        open.push(Reached{.path = Path{.cost = fit.cost, .start = &fit},
                          .piece = fit.piece, .from = fit.at, .order = made++});
    }
    vector<size_t> passed(pieces.size(), 0);
    vector<Path> paths;
    while (!open.empty() && paths.size() < 10 * options.paths_through_piece) {
        const Reached at = open.top();
        open.pop();
        if (!at.piece) {
            paths.push_back(at.path);
            continue;
        }
        if (++passed[*at.piece] > options.paths_through_piece) {
            continue;
        }
        // Two bridges are never next to each other with a flank's one of them: the piece between
        // them would be all that says the two contigs go together.
        const bool flank_bridged = at.path.steps.empty() && at.path.start->contig;
        const bool bridged = flank_bridged
                             || (!at.path.steps.empty() && at.path.steps.back()->contig);
        const auto stop = std::ranges::find(fits[strand][1], *at.piece, &FlankFit::piece);
        if (stop != fits[strand][1].end() && stop->at >= at.from && !(bridged && stop->contig)) {
            Reached whole{.path = at.path, .order = made++};
            whole.path.cost += stop->cost;
            whole.path.stop = &*stop;
            open.push(std::move(whole));
        }
        for (const Step& step : steps[*at.piece]) {
            // A path takes a piece once, whichever way round.
            if ((flank_bridged && step.contig) || step.to / 2 == at.path.start->piece / 2
                || std::ranges::any_of(at.path.steps, [&](const Step* taken) {
                       return taken->to / 2 == step.to / 2;
                   })) {
                continue;
            }
            Reached next{.path = at.path, .piece = step.to, .from = step.skip, .order = made++};
            next.path.cost += step.cost;
            next.path.steps.push_back(&step);
            open.push(std::move(next));
        }
    }
    return paths;
}

vector<Taken> UnitTracer::taken_by(const Path& path) const {
    vector<Taken> taken;
    size_t piece = path.start->piece;
    size_t from = path.start->at;
    for (size_t s = 0; s <= path.steps.size(); ++s) {
        const size_t length = pieces[piece].second.size();
        const size_t to = std::max(from, s < path.steps.size() ? length - path.steps[s]->trim
                                                               : path.stop->at);
        taken.push_back(piece % 2 == 0 ? Taken{piece / 2, from, to}
                                       : Taken{piece / 2, length - to, length - from});
        if (s < path.steps.size()) {
            piece = path.steps[s]->to;
            from = path.steps[s]->skip;
        }
    }
    return taken;
}

vector<string> UnitTracer::bridges_of(const Path& path) const {
    vector<string> bridges;
    auto add = [&](const auto& way) {
        if (way.contig) {
            bridges.push_back(contigs[*way.contig].second.substr(way.contig_from,
                                                                 way.contig_to - way.contig_from));
        }
    };
    add(*path.start);
    for (const Step* step : path.steps) {
        add(*step);
    }
    add(*path.stop);
    return bridges;
}

ScaffoldedAllele UnitTracer::spell(const Path& path, int strand) const {
    ScaffoldedAllele allele;
    allele.start = guides[strand].before.size();
    allele.end = allele.start + guides[strand].called.size();
    auto add = [&](const NamedBases& source, size_t from, size_t to) {
        const size_t at = allele.bases.size();
        if (from < to) {
            allele.bases.append(source.second, from, to - from);
            allele.provenance.push_back(ScaffoldInterval{
                .from = at, .to = allele.bases.size(), .from_contig = true, .source = source.first,
                .source_from = (int64_t)from, .source_to = (int64_t)to});
        }
        allele.contigs.push_back(source.first);
    };
    allele.junctions.push_back(ScaffoldJunction::flank);
    if (path.start->contig) {
        add(contigs[*path.start->contig], path.start->contig_from, path.start->contig_to);
        allele.junctions.push_back(ScaffoldJunction::dovetail);
    }
    size_t piece = path.start->piece;
    size_t from = path.start->at;
    for (const Step* step : path.steps) {
        add(pieces[piece], from, pieces[piece].second.size() - step->trim);
        if (step->contig) {
            add(contigs[*step->contig], step->contig_from, step->contig_to);
            allele.junctions.push_back(ScaffoldJunction::dovetail);
        }
        allele.junctions.push_back(ScaffoldJunction::dovetail);
        piece = step->to;
        from = step->skip;
    }
    add(pieces[piece], from, path.stop->at);
    if (path.stop->contig) {
        allele.junctions.push_back(ScaffoldJunction::dovetail);
        add(contigs[*path.stop->contig], path.stop->contig_from, path.stop->contig_to);
    }
    allele.junctions.push_back(ScaffoldJunction::flank);
    allele.contig_bases = allele.bases.size();
    return allele;
}

UnitPaths UnitTracer::run() {
    find_steps();
    find_flanks();
    const array<vector<Path>, 2> paths{paths_of(0), paths_of(1)};
    UnitPaths best;
    if (paths[0].empty() || paths[1].empty()) {
        best.declined = "nopath";
        return best;
    }
    // The sampled 31-mers of the pieces, less those in the flanks: what lies past the unit's ends
    // is not for the alleles to account for.
    vector<vector<pair<size_t, uint64_t>>> kmers;
    vector<uint64_t> inside;
    for (size_t p = 0; p < pieces.size(); p += 2) {
        kmers.push_back(sampled_kmers(pieces[p].second));
        for (const auto& [at, hash] : kmers.back()) {
            inside.push_back(hash);
        }
    }
    vector<uint64_t> outside;
    for (const ScaffoldGuide& guide : guides) {
        for (const string* flank : {&guide.before, &guide.after}) {
            for (const auto& [at, hash] : sampled_kmers(*flank)) {
                outside.push_back(hash);
            }
        }
    }
    for (vector<uint64_t>* hashes : {&inside, &outside}) {
        std::ranges::sort(*hashes);
        hashes->erase(std::unique(hashes->begin(), hashes->end()), hashes->end());
    }
    vector<uint64_t> every;
    std::ranges::set_difference(inside, outside, std::back_inserter(every));
    // What each path takes, and which of those 31-mers it has, a bit for each.
    array<vector<vector<Taken>>, 2> taken;
    array<vector<vector<uint64_t>>, 2> has;
    array<vector<size_t>, 2> bridged;
    auto count = [](const vector<uint64_t>& bits) {
        return std::transform_reduce(bits.begin(), bits.end(), size_t(0), std::plus<>(),
                                     [](uint64_t word) { return (size_t)std::popcount(word); });
    };
    for (int strand = 0; strand < 2; ++strand) {
        for (const Path& path : paths[strand]) {
            vector<uint64_t> bits(every.size() / 64 + 1, 0);
            auto set = [&](uint64_t hash) {
                const auto on = std::ranges::lower_bound(every, hash);
                if (on != every.end() && *on == hash) {
                    const size_t k = (size_t)(on - every.begin());
                    bits[k / 64] |= uint64_t(1) << (k % 64);
                }
            };
            taken[strand].push_back(taken_by(path));
            for (const Taken& one : taken[strand].back()) {
                const vector<pair<size_t, uint64_t>>& on = kmers[one.piece];
                for (auto k = std::ranges::lower_bound(on, one.from, {}, &pair<size_t, uint64_t>::first);
                     k != on.end() && k->first + PATH_KMER <= one.to; ++k) {
                    set(k->second);
                }
            }
            bridged[strand].push_back(0);
            for (const string& bridge : bridges_of(path)) {
                bridged[strand].back() += bridge.size();
                for (const auto& [at, hash] : sampled_kmers(bridge)) {
                    set(hash);
                }
            }
            has[strand].push_back(std::move(bits));
        }
    }
    // Every pair of paths by its cost.
    struct Pair {
        double cost = 0.0;
        /// The bases that bridges give the two.
        size_t bridged = 0;
        size_t first = 0;
        size_t second = 0;
        size_t unused = 0;
    };
    vector<Pair> pairs;
    vector<uint64_t> either(every.size() / 64 + 1);
    for (size_t i = 0; i < paths[0].size(); ++i) {
        for (size_t j = 0; j < paths[1].size(); ++j) {
            std::ranges::transform(has[0][i], has[1][j], either.begin(), std::bit_or<>());
            const size_t unused = every.size() - count(either);
            size_t shared = 0;
            for (const Taken& a : taken[0][i]) {
                for (const Taken& b : taken[1][j]) {
                    if (a.piece == b.piece) {
                        const size_t from = std::max(a.from, b.from);
                        const size_t to = std::min(a.to, b.to);
                        shared += from < to ? to - from : 0;
                    }
                }
            }
            pairs.push_back(Pair{.cost = paths[0][i].cost + paths[1][j].cost
                                         + (double)(unused * KMER_SAMPLE) / (double)PATH_KMER
                                         + options.shared_base * (double)shared,
                                 .bridged = bridged[0][i] + bridged[1][j],
                                 .first = i, .second = j, .unused = unused});
        }
    }
    // Of pairs that cost the same, the one that takes most from pieces.
    const Pair least = std::ranges::min(pairs, {}, [](const Pair& one) {
        return tuple(one.cost, one.bridged, one.first, one.second);
    });
    // The pieces of a pair, whichever strand takes which.
    auto pieces_of = [&](const Pair& one) {
        set<set<size_t>> of_strands;
        for (int strand = 0; strand < 2; ++strand) {
            set<size_t> of_strand;
            for (const Taken& part : taken[strand][strand == 0 ? one.first : one.second]) {
                of_strand.insert(part.piece);
            }
            of_strands.insert(std::move(of_strand));
        }
        return of_strands;
    };
    const set<set<size_t>> chosen = pieces_of(least);
    std::ranges::sort(pairs, {}, &Pair::cost);
    for (const Pair& one : pairs) {
        if (pieces_of(one) != chosen) {
            best.margin = one.cost - least.cost;
            break;
        }
    }
    const array<const Path*, 2> path{&paths[0][least.first], &paths[1][least.second]};
    // A flank fit counts here as what the end is worth to either strand, whichever takes it.
    auto fit_cost = [&](int side, size_t piece, optional<size_t> at) {
        double least_cost = numeric_limits<double>::infinity();
        for (int strand = 0; strand < 2; ++strand) {
            for (const FlankFit& fit : fits[strand][side]) {
                if (fit.piece == piece && (!at || fit.at == *at)) {
                    least_cost = std::min(least_cost, fit.cost);
                }
            }
        }
        return least_cost;
    };
    for (const Path* one : path) {
        best.worst = std::max({best.worst, fit_cost(0, one->start->piece, std::nullopt),
                               fit_cost(1, one->stop->piece, one->stop->at)});
        for (const Step* step : one->steps) {
            best.worst = std::max(best.worst, step->cost);
        }
    }
    best.unused = (double)least.unused / (double)std::max<size_t>(every.size(), 1);
    for (int strand = 0; strand < 2; ++strand) {
        best.alleles[strand] = spell(*path[strand], strand);
    }
    best.one_path = path[0]->start->piece == path[1]->start->piece && path[0]->steps == path[1]->steps;
    if (best.one_path && std::isinf(best.margin)) {
        best.declined = "one-path";
    }
    return best;
}

}

UnitPaths trace_unit(const vector<NamedBases>& pieces, const vector<NamedBases>& contigs,
                     const array<ScaffoldGuide, 2>& guides, const PathAligner& align,
                     const UnitPathOptions& options) {
    if (pieces.empty()) {
        return UnitPaths{.declined = "nopath"};
    }
    return UnitTracer(pieces, contigs, guides, align, options).run();
}


RunLengthCounts& RunLengthCounts::operator+=(const RunLengthCounts& other) {
    same += other.same;
    taken += other.taken;
    left += other.left;
    return *this;
}

string keep_called_run_lengths(const string& allele, const array<string, 2>& called,
                               const array<vector<AlignmentRun>, 2>& alignments, size_t min_run,
                               RunLengthCounts& counts) {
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
        result.append(length == 0 ? to - from : length, allele[from]);
    }
    return result;
}

}

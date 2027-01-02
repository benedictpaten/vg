#include "allele_realign.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <mutex>
#include <numeric>
#include <thread>
#include <string_view>
#include <unordered_map>
#include <unordered_set>

#include <vg/io/stream.hpp>

#include "../src/statistics.hpp"
#include "../src/utility.hpp"
#include "external_program.hpp"
#include "stage_timer.hpp"
#include "first_exception.hpp"

namespace vg::multipass {

using namespace std;

void write_read(ostream& out, const string& name, const string& sequence, const string& quality,
                bool fastq) {
    if (!fastq) {
        out << '>' << name << '\n' << sequence << '\n';
        return;
    }
    out << '@' << name << '\n' << sequence << "\n+\n";
    for (const char base : quality) {
        out << (char)(std::min(base, (char)93) + 33);
    }
    out << '\n';
}

/// Write the reads numbered `begin` to `end` in `order` of `reads` to the file `path`, the read
/// numbered `k` under the name `k`: as FASTQ where `qualities`, and as FASTA otherwise. Return
/// whether it was written.
static bool write_reads(const string& path, const vector<ReadRecord>& reads,
                        const vector<size_t>& order, size_t begin, size_t end, bool qualities) {
    std::ofstream out(path);
    for (size_t k = begin; k < end; ++k) {
        const ReadBases& read = *reads[order[k]].bases;
        write_read(out, to_string(k), read.sequence, read.quality, qualities);
    }
    out.close();
    return !out.fail();
}

/// Call `each` with each stretch of a read that its alignment puts on an allele, in the order of the
/// alignment: where the stretch starts on the read and, forwards, on the allele of `length` bases,
/// its bases on each, and the edit.
static void for_each_edit(const Alignment& read, size_t length,
                          const function<void(size_t, size_t, bool, const Edit&)>& each) {
    size_t on_read = 0;
    for (const Mapping& mapping : read.path().mapping()) {
        const Position& position = mapping.position();
        const size_t begins = (size_t)(position.node_id() - 1) * RealignedReads::node_length;
        const size_t ends = std::min(begins + RealignedReads::node_length, length);
        size_t offset = position.offset();
        for (const Edit& edit : mapping.edit()) {
            const size_t from = edit.from_length();
            each(on_read, position.is_reverse() ? ends - offset - from : begins + offset,
                 position.is_reverse(), edit);
            offset += from;
            on_read += edit.to_length();
        }
    }
}

double fit_quality(size_t substitutions, double expected_errors, size_t aligned) {
    // Poisson counts whose mean is exponential are geometric: this is the chance of each further
    // substitution that is a difference of the sequence.
    const double differences = ALLELE_DIVERGENCE * (double)aligned;
    const double next = differences / (1.0 + differences);
    // Go through the numbers of errors that leave some to be differences.
    double fewer = 0.0, rest = 0.0;
    for (size_t errors = 0; errors < substitutions; ++errors) {
        const double probability = expected_errors > 0.0
                                       ? std::exp(poisson_prob_ln((int)errors, expected_errors))
                                       : errors == 0 ? 1.0 : 0.0;
        fewer += probability;
        rest = (rest + probability) * next;
    }
    const double as_many = std::max(0.0, 1.0 - fewer) + rest;
    return std::min(MOST_FIT_QUALITY, 10.0 * std::log10(1.0 + as_many / FOREIGN_READ));
}

int32_t fit_quality(const Alignment& read, size_t length) {
    const string& bases = read.sequence();
    const string& quality = read.quality();
    size_t substitutions = 0, aligned = 0, first = bases.size(), last = 0;
    double expected_errors = 0.0;
    // Where the first and the last aligned base are on the allele, as the read goes along it.
    size_t from = 0, to = 0;
    for_each_edit(read, length, [&](size_t on_read, size_t at, bool reverse, const Edit& edit) {
        if (edit.from_length() == 0 || edit.from_length() != edit.to_length()) {
            return;
        }
        const auto count = (size_t)edit.to_length();
        const size_t start = reverse ? length - at - count : at;
        from = aligned == 0 ? start : from;
        to = start + count;
        first = std::min(first, on_read);
        last = on_read + count;
        aligned += count;
        substitutions += edit.sequence().size();
        for (size_t i = on_read; i < on_read + count && i < quality.size(); ++i) {
            expected_errors += phred_to_prob((uint8_t)quality[i]);
        }
    });
    if (aligned == 0) {
        return 0;
    }
    // What it has past either end of the allele has nothing to align to.
    const size_t beyond = first - std::min(first, from)
                          + (bases.size() - last) - std::min(bases.size() - last, length - to);
    if ((double)aligned < LEAST_PLACED * (double)(bases.size() - beyond)) {
        return 0;
    }
    return quality.size() != bases.size()
               ? (int32_t)MOST_FIT_QUALITY
               : (int32_t)std::lround(fit_quality(substitutions, expected_errors, aligned));
}

/// How many runs of giraffe an allele's reads are split into, for each run that can go at once.
static constexpr size_t REALIGN_OVERSPLIT = 3;

/// Return the allocator settings giraffe runs with: transparent huge pages for its memory, before
/// any settings this process was given, which come later and so win. Giraffe gives back and takes
/// again large blocks of memory for each read, and huge pages make that cost fewer page faults. The
/// allocator does not change what giraffe aligns.
static string giraffe_malloc_conf() {
    const char* own = std::getenv("MALLOC_CONF");
    return own != nullptr && *own != '\0' ? string("thp:always,") + own : string("thp:always");
}

/// Align the reads in the file `reads_file`, each named by its number, to the allele whose graph
/// and indexes are in `directory`, with giraffe on `threads` threads writing to `output` there,
/// and give `keep` each read's alignment with its number, where it has one. Runs on other reads
/// of the same directory can run at once. Return false where giraffe fails, with `error` saying
/// why.
static bool run_giraffe(const RealignParams& params, size_t threads, const string& directory,
                        const string& reads_file, const string& output, size_t reads,
                        const function<void(size_t, Alignment&)>& keep, string& error) {
    vector<string> arguments{params.vg, "giraffe", "-Z", "allele.gbz", "-d", "allele.dist", "-m",
                             "allele.min", "-z", "allele.zipcodes", "-t", to_string(threads),
                             "-f", reads_file, "-o", "gam", "-b", params.preset};
    if (params.max_chain_predecessors > 0) {
        arguments.insert(arguments.end(), {"--max-chain-predecessors",
                                           to_string(params.max_chain_predecessors)});
    }
    ExternalProgram giraffe{.arguments = std::move(arguments),
                            .directory = directory,
                            .stdout_file = output,
                            .stderr_file = output + ".err",
                            .environment = {{"MALLOC_CONF", giraffe_malloc_conf()}}};
    const ExternalProgramResult result = run_program(giraffe);
    if (!result.ok()) {
        error = result.error;
        return false;
    }
    std::ifstream in(directory + "/" + output);
    vg::io::for_each<Alignment>(in, [&](Alignment& alignment) {
        const size_t k = std::stoul(alignment.name());
        if (k < reads && alignment.path().mapping_size() > 0) {
            keep(k, alignment);
        }
    });
    return true;
}

/// Build in `directory` the graph of `allele` and the indexes giraffe needs. Return false where a
/// program fails, with `error` saying why.
static bool build_indexes(const RealignParams& params, const string& directory,
                          const string& allele, string& error) {
    {
        std::ofstream gfa(directory + "/allele.gfa");
        gfa << "H\tVN:Z:1.1\nS\t1\t" << allele << "\nW\tallele\t0\tallele\t0\t" << allele.size()
            << "\t>1\n";
        if (!gfa.good()) {
            error = "could not write the graph of an allele in " + directory;
            return false;
        }
    }
    const string threads = to_string(params.threads);
    const vector<vector<string>> steps{
        {params.vg, "gbwt", "-G", "allele.gfa", "--gbz-format", "-g", "allele.gbz"},
        {params.vg, "index", "-j", "allele.dist", "allele.gbz"},
        {params.vg, "minimizer", "-k", "31", "-w", "50", "-W", "-t", threads, "-d", "allele.dist",
         "-z", "allele.zipcodes", "-o", "allele.min", "allele.gbz"}};
    for (const vector<string>& arguments : steps) {
        const ExternalProgramResult result = run_program(ExternalProgram{
            .arguments = arguments,
            .directory = directory,
            .stdout_file = arguments[1] + ".out",
            .stderr_file = arguments[1] + ".err"});
        if (!result.ok()) {
            error = result.error;
            return false;
        }
    }
    return true;
}

/// A temporary directory, removed when it goes out of scope.
struct TemporaryDirectory {
    const string path = temp_file::create_directory();

    TemporaryDirectory() = default;
    TemporaryDirectory(const TemporaryDirectory&) = delete;
    TemporaryDirectory& operator=(const TemporaryDirectory&) = delete;
    ~TemporaryDirectory() { temp_file::remove(path); }
};

Realigned realign_reads(const vector<string>& alleles, const vector<ReadRecord>& reads,
                        const RealignParams& params) {
    Realigned out;
    // The reads with one record, in the order of their names.
    map<string, size_t> records;
    for (const ReadRecord& read : reads) {
        ++records[read.name];
    }
    vector<size_t> order;
    for (size_t k = 0; k < reads.size(); ++k) {
        if (records.at(reads[k].name) == 1) {
            order.push_back(k);
        }
    }
    std::ranges::sort(order, {}, [&](size_t k) -> const string& { return reads[k].name; });
    // Each allele is aligned to once: an allele equal to one before it has its alignments.
    vector<size_t> first_of(alleles.size());
    // For each allele aligned to: its directory with its graph and indexes, each read's alignment
    // by its number, and what went wrong.
    struct Target {
        size_t allele = 0;
        unique_ptr<TemporaryDirectory> directory = make_unique<TemporaryDirectory>();
        vector<optional<PackedAlignment>> aligned;
        string error;
    };
    vector<Target> targets;
    for (size_t a = 0; a < alleles.size(); ++a) {
        first_of[a] = (size_t)(std::find(alleles.begin(), alleles.begin() + a, alleles[a])
                               - alleles.begin());
        if (first_of[a] == a) {
            Target& target = targets.emplace_back();
            target.allele = a;
            target.aligned.resize(order.size());
        }
    }
    // An alignment is packed as it is read, under the read's name, as the alignments of all of a
    // large site's reads to each allele take many times the reads. Its mapping quality is that of
    // its fit. The record's is about the graph, which may lack what the allele has, and giraffe's is
    // low where the allele holds the read's sequence twice. Neither says whether the read is from
    // another locus.
    auto keep = [&](Target& target, size_t k, Alignment& alignment) {
        if (target.aligned[k]) {
            return;
        }
        const ReadRecord& read = reads[order[k]];
        alignment.set_name(read.name);
        alignment.set_mapping_quality(params.by_fit ? fit_quality(alignment, alleles[target.allele].size())
                                                    : read.mapping_quality);
        target.aligned[k].emplace(std::move(alignment), read.bases);
    };
    StageTimer timed("realignment: indexes", 5.0);
    // Each allele's graph and indexes are built at once, each on threads of its own: an allele of
    // megabases takes tens of seconds, much of it on one thread.
    {
        vector<std::jthread> builders;
        for (Target& target : targets) {
            builders.emplace_back([&params, &alleles, &target]() {
                try {
                    build_indexes(params, target.directory->path, alleles[target.allele], target.error);
                } catch (const std::exception& error) {
                    target.error = string("the allele's indexes: ") + error.what();
                }
            });
        }
        for (std::jthread& builder : builders) {
            builder.join();
        }
    }
    timed.next("realignment: giraffe");
    // The runs of giraffe. Each run loads its allele's indexes again and starts on few reads at a
    // time, so an allele's reads are split only as far as it takes for the alleles' runs to fill
    // the runs that can go at once three times over, and into runs of no fewer than
    // `params.batch_reads` reads. Three times over, so that threads a run gives back as it ends
    // go to runs still waiting, and the last run to start does not run on the few threads that
    // were free when it started while the others' threads stand idle. Each read is aligned on its
    // own, under its own number, so how the reads are split does not change an alignment. Every
    // allele takes the same runs of reads, written once, in the first allele's directory, by the
    // first run to need them.
    size_t runs = 1;
    if (params.batch_reads > 0 && !targets.empty()) {
        const size_t wanted = REALIGN_OVERSPLIT
                              * ((std::max<size_t>(params.runs_at_once, 1) + targets.size() - 1)
                                 / targets.size());
        runs = std::clamp<size_t>(order.size() / params.batch_reads, 1, wanted);
    }
    const bool qualities = std::ranges::all_of(reads, [](const ReadRecord& read) {
        return read.bases->quality.size() == read.bases->sequence.size() && !read.bases->sequence.empty();
    });
    // For each run of reads: its first read, its file, and whether the file was written.
    struct ReadsFile {
        size_t begin = 0;
        size_t end = 0;
        string name;
        std::once_flag once;
        bool written = false;
    };
    vector<ReadsFile> files(runs);
    for (size_t r = 0; r < runs; ++r) {
        files[r].begin = order.size() * r / runs;
        files[r].end = order.size() * (r + 1) / runs;
        files[r].name = "reads_" + to_string(files[r].begin) + (qualities ? ".fq" : ".fa");
    }
    vector<RealignTask> tasks;
    vector<string> errors;
    vector<pair<size_t, size_t>> task_of;
    for (size_t t = 0; t < targets.size(); ++t) {
        if (!targets[t].error.empty()) {
            continue;
        }
        for (size_t r = 0; r < runs; ++r) {
            task_of.emplace_back(t, r);
        }
    }
    errors.resize(task_of.size());
    // giraffe runs in each allele's directory, so it is given the reads by their whole path.
    const string reads_directory =
        targets.empty() ? string()
                        : std::filesystem::absolute(targets.front().directory->path).string();
    for (size_t i = 0; i < task_of.size(); ++i) {
        const auto [t, r] = task_of[i];
        tasks.push_back(RealignTask{files[r].end - files[r].begin, [&, i, t, r](size_t threads) {
            Target& target = targets[t];
            ReadsFile& file = files[r];
            const string path = reads_directory + "/" + file.name;
            std::call_once(file.once, [&]() {
                file.written = write_reads(path, reads, order, file.begin, file.end, qualities);
            });
            if (!file.written) {
                errors[i] = "could not write the reads in " + reads_directory;
                return;
            }
            // A run can be on another unit's thread.
            try {
                run_giraffe(params, threads, target.directory->path, path,
                            "reads_" + to_string(file.begin) + ".gam", order.size(),
                            [&](size_t k, Alignment& alignment) { keep(target, k, alignment); }, errors[i]);
            } catch (const std::exception& error) {
                errors[i] = string("the reads' alignments: ") + error.what();
            }
        }});
    }
    if (params.run_tasks) {
        params.run_tasks(tasks);
    } else {
        for (const RealignTask& task : tasks) {
            task.run(params.threads);
        }
    }
    // The first allele something went wrong with.
    const Target* failed = nullptr;
    for (const Target& target : targets) {
        if (failed == nullptr && !target.error.empty()) {
            out.error = target.error;
            failed = &target;
        }
    }
    for (size_t i = 0; i < errors.size(); ++i) {
        if (failed == nullptr && !errors[i].empty()) {
            out.error = errors[i];
            failed = &targets[task_of[i].first];
        }
    }
    if (failed != nullptr) {
        out.error += keep_failed_run(failed->directory->path, params.keep_failed);
        return out;
    }
    out.by_allele.resize(alleles.size());
    for (Target& target : targets) {
        map<string, PackedAlignment>& aligned_to = out.by_allele[target.allele];
        for (size_t k = 0; k < order.size(); ++k) {
            if (target.aligned[k]) {
                aligned_to.emplace(reads[order[k]].name, std::move(*target.aligned[k]));
            }
        }
    }
    for (size_t a = 0; a < alleles.size(); ++a) {
        if (first_of[a] != a) {
            out.by_allele[a] = out.by_allele[first_of[a]];
        }
    }
    return out;
}

bool PairFit::flawed() const {
    return unexplained > MOST_UNEXPLAINED || unspanned > 0;
}

PairChoice choose_pair(const PairFit& other, const PairFit& pair) {
    if (!pair.flawed()) {
        return {false, "unflawed"};
    }
    if ((double)other.placed < (1.0 - PLACED_MARGIN) * (double)pair.placed) {
        return {false, "placed"};
    }
    const double margin = FIT_MARGIN * (double)std::max(other.score, pair.score);
    if ((double)(other.score - pair.score) > margin) {
        return {true, "score"};
    }
    const bool half_places = pair.unexplained > MOST_UNEXPLAINED && 2 * other.unexplained <= pair.unexplained;
    const bool borne_out = (double)other.unread <= MOST_UNREAD * (double)other.bases;
    if (other.assembled && borne_out && (double)pair.placed < (1.0 - PLACED_MARGIN) * (double)other.placed && half_places) {
        return {true, "fewer-reads"};
    }
    PairChoice choice;
    auto against = [&](const char* what) {
        choice.by += (choice.by.empty() ? "" : "+") + string(what);
    };
    if (other.unexplained > std::max(pair.unexplained, MOST_UNEXPLAINED)) {
        against("places");
    }
    if (other.unspanned > pair.unspanned) {
        against("bases");
    }
    if (!half_places && !(pair.unspanned > 0 && 2 * other.unspanned <= pair.unspanned)) {
        against("not-half");
    }
    if ((double)(pair.score - other.score) > margin) {
        against("score");
    }
    if (choice.by.empty()) {
        choice = {true, "half-fault"};
    }
    return choice;
}

PairChoice fits_better(const PairFit& other, const PairFit& pair) {
    string gains, losses;
    auto say = [](string& all, const char* what) {
        all += (all.empty() ? "" : "+") + string(what);
    };
    auto compare = [&](bool better, bool worse, const char* what) {
        if (better || worse) {
            say(better ? gains : losses, what);
        }
    };
    compare(other.unexplained < pair.unexplained, other.unexplained > pair.unexplained, "places");
    compare(other.placed > pair.placed, other.placed < pair.placed, "placed");
    compare(other.score > pair.score, other.score < pair.score, "score");
    compare(false, other.unspanned > pair.unspanned, "bases");
    if (!losses.empty()) {
        return {false, losses};
    }
    return {!gains.empty(), gains.empty() ? "alike" : gains};
}

PairChoice choose_unopposed(const PairFit& open, const PairFit& scaffolded) {
    PairChoice choice = fits_better(open, scaffolded);
    if (choice.by == "alike" && open.unspanned < scaffolded.unspanned) {
        return {true, "alike, with fewer bases filled in"};
    }
    return choice;
}

double reads_more(const PairFit& fit, const PairFit& other) {
    return fit.placed == 0 || fit.score <= 0 ? 0.0 : (double)(fit.score - other.score) / ((double)fit.score / (double)fit.placed);
}

OpenChoice choose_open(const string& declined, const optional<PairFit>& without, const vector<optional<PairFit>>& with) {
    OpenChoice choice;
    const bool unopposed = declined == "nopath";
    if (!declined.empty() && !unopposed) {
        choice.by = "the paths without them, which are " + declined;
        return choice;
    }
    if ((!unopposed && !without) || std::ranges::any_of(with, [](const auto& fit) { return !fit; })) {
        choice.by = "reads that could not be aligned";
        return choice;
    }
    vector<size_t> better;
    for (size_t i = 0; i < with.size(); ++i) {
        if (!unopposed) {
            choice.against.push_back(fits_better(*with[i], *without));
        }
        if (unopposed || choice.against.back().other) {
            better.push_back(i);
        }
    }
    for (const size_t i : better) {
        if (std::ranges::all_of(better, [&](size_t j) { return j == i || fits_better(*with[i], *with[j]).other; })) {
            choice.best = i;
        }
    }
    auto alike = [](size_t one, size_t other) {
        return std::max(one, other) - std::min(one, other) <= SAME_COUNT;
    };
    for (const size_t i : better) {
        if (choice.best && i != *choice.best && alike(with[i]->placed, with[*choice.best]->placed)
            && alike(with[i]->unexplained, with[*choice.best]->unexplained)) {
            choice.near.push_back(i);
        }
    }
    choice.by = better.empty() || (better.size() == 1 && !unopposed) ? "the reads against no joins"
                : better.size() == 1 ? "there being no paths without them"
                : choice.best ? "the reads between sets" : "a tie between sets";
    return choice;
}

bool better_pair(const PairFit& other, const PairFit& pair) {
    return choose_pair(other, pair).other;
}

/// Return the stretches of an allele of `length` bases that a read links, in order: `own` is its
/// alignment to the allele and `other` that to the other one. A base of the read tells them apart where
/// one alignment matches it and the other does not: that allele has no base there, or another, or lacks
/// the next. A read links a place where more of these are this allele's than the other's among those
/// before it, and among those after it. Add to `alike`, for some of the read's bases that both match,
/// the place on each allele, that of `own` at index `strand`.
static vector<pair<size_t, size_t>> linked_by(const Alignment& own, const Alignment& other,
                                              size_t length, size_t other_length, int strand,
                                              AllelePlaces& alike) {
    // One base in so many is enough to line up stretches of thousands.
    constexpr size_t EACH = 64;
    constexpr size_t nowhere = std::numeric_limits<size_t>::max();
    // Each read base's place on the allele it matches there, and whether the alignment passes over
    // bases of the allele just before it.
    auto matches = [&](const Alignment& read, size_t bases) {
        pair<vector<size_t>, vector<bool>> found(vector<size_t>(own.sequence().size(), nowhere),
                                                 vector<bool>(own.sequence().size(), false));
        for_each_edit(read, bases, [&](size_t on_read, size_t at, bool reverse, const Edit& edit) {
            if (edit.to_length() == 0) {
                if (on_read < found.second.size()) {
                    found.second[on_read] = true;
                }
            } else if (edit.from_length() == edit.to_length() && edit.sequence().empty()) {
                for (size_t i = 0; i < (size_t)edit.to_length() && on_read + i < found.first.size(); ++i) {
                    found.first[on_read + i] = reverse ? at + edit.from_length() - 1 - i : at + i;
                }
            }
        });
        return found;
    };
    const auto [place, passes] = matches(own, length);
    const auto [elsewhere, passes_there] = matches(other, other_length);
    // Those bases in the read's order: where on the allele, or the last place before that where it has
    // no base for it, and whether the base is this allele's.
    vector<pair<size_t, bool>> telling;
    size_t last = nowhere;
    // How many more of those after the place that is looked at are this allele's, and of those before.
    int64_t after = 0, before = 0;
    for (size_t i = 0; i < place.size(); ++i) {
        if (i % EACH == 0 && place[i] != nowhere && elsewhere[i] != nowhere) {
            array<size_t, 2>& both = alike.emplace_back();
            both[strand] = place[i];
            both[1 - strand] = elsewhere[i];
        }
        last = place[i] != nowhere ? place[i] : last;
        const bool here = place[i] != nowhere && (elsewhere[i] == nowhere || (passes_there[i] && !passes[i]));
        const bool there = elsewhere[i] != nowhere && (place[i] == nowhere || (passes[i] && !passes_there[i]));
        if (here || there) {
            telling.emplace_back(last, here);
            after += here ? 1 : -1;
        }
    }
    vector<pair<size_t, size_t>> linked;
    for (size_t k = 0; k + 1 < telling.size(); ++k) {
        const int step = telling[k].second ? 1 : -1;
        before += step;
        after -= step;
        const auto [from, to] = std::minmax(telling[k].first, telling[k + 1].first);
        if (before > 0 && after > 0 && to != nowhere) {
            linked.emplace_back(from, to + 1);
        }
    }
    // A read counts once at a place, wherever its bases are on the allele.
    std::ranges::sort(linked);
    vector<pair<size_t, size_t>> joined;
    for (const auto& [from, to] : linked) {
        if (!joined.empty() && from <= joined.back().second) {
            joined.back().second = std::max(joined.back().second, to);
        } else {
            joined.emplace_back(from, to);
        }
    }
    return joined;
}

PairFit pair_fit(const array<const RealignedReads*, 2>& by_allele,
                 const function<bool(const string&)>& counted, const PathJoins* joins,
                 const function<bool(const string&)>& by_record) {
    PairFit fit;
    array<vector<pair<size_t, size_t>>, 2> unlinked;
    vector<char> crossed(joins != nullptr ? joins->crossings.size() : 0, false);
    AllelePlaces alike;
    unordered_set<string_view> placed_reads;
    for (int strand = 0; strand < 2; ++strand) {
        const RealignedReads& own = *by_allele[strand];
        const RealignedReads& other = *by_allele[1 - strand];
        // The reads across each base, as steps up and down, and those with each other base at it, by
        // the base's place and code.
        vector<int32_t> across(own.length + 1, 0);
        unordered_map<size_t, uint32_t> unlike;
        // The reads that run through each base, in the same way.
        vector<int32_t> through(own.length + 1, 0);
        // Those that link it (`linked_by`).
        vector<int32_t> linking(own.length + 1, 0);
        // What one read says: its score, and the places it says something of, as they are counted
        // below.
        struct Said {
            int64_t score = 0;
            bool placed = false;
            vector<pair<size_t, size_t>> linking;
            AllelePlaces alike;
            vector<size_t> unlike;
            optional<pair<size_t, size_t>> across;
            optional<pair<size_t, size_t>> through;
        };
        auto say = [&](const string& name, const PackedAlignment& packed) {
            Said said;
            if (!packed.aligned()) {
                return said;
            }
            const bool on_site = counted(name);
            const auto there = other.by_read.find(name);
            const int64_t elsewhere = there == other.by_read.end()
                                              || !there->second.aligned()
                                          ? 0 : there->second.score();
            if (elsewhere > packed.score()) {
                return said;
            }
            const Alignment read = packed.unpack();
            const bool placed = on_site && read.mapping_quality() >= UNEXPLAINED_MAPQ;
            said.placed = placed && own.by_fit;
            const bool speaks = placed || (on_site && by_record(name));
            // A read that fits both alike is counted once.
            said.score = !on_site || (elsewhere == read.score() && strand == 1) ? 0 : read.score();
            size_t aligned = 0;
            for (const Mapping& mapping : read.path().mapping()) {
                for (const Edit& edit : mapping.edit()) {
                    aligned += std::min(edit.from_length(), edit.to_length());
                }
            }
            if ((double)aligned < UNEXPLAINED_ALIGNED * (double)read.sequence().size()) {
                return said;
            }
            if (elsewhere < read.score()) {
                said.linking = linked_by(read, elsewhere > 0 ? there->second.unpack() : Alignment(),
                                         own.length, other.length, strand, said.alike);
            }
            size_t first = own.length, last = 0;
            for (const Mapping& mapping : read.path().mapping()) {
                const Position& position = mapping.position();
                const size_t begins = (size_t)(position.node_id() - 1) * RealignedReads::node_length;
                const size_t ends = std::min(begins + RealignedReads::node_length, own.length);
                size_t offset = position.offset();
                for (const Edit& edit : mapping.edit()) {
                    const size_t from = edit.from_length();
                    if (from == 0) {
                        continue;
                    }
                    // The allele's bases [at, at + from), forwards.
                    const size_t at = position.is_reverse() ? ends - offset - from : begins + offset;
                    first = std::min(first, at);
                    last = std::max(last, at + from);
                    if (speaks && edit.to_length() == edit.from_length()) {
                        for (size_t i = 0; i < edit.sequence().size(); ++i) {
                            const char base = position.is_reverse()
                                                  ? reverse_complement(edit.sequence()[i]) : edit.sequence()[i];
                            const size_t code = string("ACGT").find(base);
                            if (code != string::npos) {
                                said.unlike.push_back(4 * (position.is_reverse() ? at + from - 1 - i : at + i) + code);
                            }
                        }
                    }
                    offset += from;
                }
            }
            if (speaks && first < last) {
                said.across = {first, last};
            }
            if (last > first + 2 * THROUGH_MARGIN) {
                said.through = {first + THROUGH_MARGIN, last - THROUGH_MARGIN};
            }
            return said;
        };
        // The reads are looked at on several threads, so many at a time, and counted in their order.
        constexpr size_t AT_ONCE = 1024;
        vector<const pair<const string, PackedAlignment>*> all;
        for (const auto& read : own.by_read) {
            all.push_back(&read);
        }
        auto count = [](vector<int32_t>& steps, const optional<pair<size_t, size_t>>& span) {
            if (span) {
                ++steps[span->first];
                --steps[span->second];
            }
        };
        for (size_t begin = 0; begin < all.size(); begin += AT_ONCE) {
            vector<Said> said(std::min(AT_ONCE, all.size() - begin));
            FirstException failed;
#pragma omp parallel for schedule(dynamic, 4)
            for (size_t k = 0; k < said.size(); ++k) {
                failed.run([&]() { said[k] = say(all[begin + k]->first, all[begin + k]->second); });
            }
            failed.rethrow();
            for (size_t k = 0; k < said.size(); ++k) {
                const Said& one = said[k];
                fit.score += one.score;
                if (one.placed) {
                    placed_reads.insert(all[begin + k]->first);
                }
                for (const auto& stretch : one.linking) {
                    count(linking, stretch);
                }
                count(across, one.across);
                count(through, one.through);
                for (const size_t place : one.unlike) {
                    ++unlike[place];
                }
                alike.insert(alike.end(), one.alike.begin(), one.alike.end());
            }
        }
        std::partial_sum(across.begin(), across.end(), across.begin());
        std::partial_sum(through.begin(), through.end(), through.begin());
        std::partial_sum(linking.begin(), linking.end(), linking.begin());
        for (size_t at = own.site_from; at < own.site_to; ++at) {
            if (linking[at] >= (int32_t)LINKING_READS) {
                continue;
            }
            if (unlinked[strand].empty() || unlinked[strand].back().second < at) {
                unlinked[strand].emplace_back(at, at);
            }
            unlinked[strand].back().second = at + 1;
        }
        for (size_t k = 0; k < crossed.size(); ++k) {
            const auto [from, to] = joins->crossings[k].stretch[strand];
            crossed[k] = crossed[k] || std::ranges::any_of(unlinked[strand], [&](const pair<size_t, size_t>& stretch) {
                return stretch.first <= to && stretch.second >= from;
            });
        }
        if (joins != nullptr) {
            // Only what is at an end that has a flank to go on to.
            std::erase_if(unlinked[strand], [&](const pair<size_t, size_t>& stretch) {
                const bool start = stretch.first == own.site_from && own.site_from > 0;
                const bool end = stretch.second == own.site_to && own.site_to < own.length;
                fit.unlinked_ends[0] = fit.unlinked_ends[0] || start;
                fit.unlinked_ends[1] = fit.unlinked_ends[1] || end;
                return !start && !end;
            });
        }
        fit.bases += own.site_to - own.site_from;
        for (size_t at = std::max(own.site_from, THROUGH_MARGIN);
             at < own.site_to && at + THROUGH_MARGIN < own.length; ++at) {
            fit.unread += through[at] == 0;
        }
        vector<size_t> places;
        for (const auto& [place, reads] : unlike) {
            const size_t at = place / 4;
            if (at >= own.site_from && at < own.site_to && reads >= UNEXPLAINED_READS
                && (double)reads >= UNEXPLAINED_SHARE * (double)across[at]) {
                places.push_back(at);
            }
        }
        std::ranges::sort(places);
        for (size_t first = 0, past = 0; first < places.size(); ++first) {
            while (past < places.size() && places[past] < places[first] + UNEXPLAINED_WINDOW) {
                ++past;
            }
            fit.unexplained = std::max(fit.unexplained, past - first);
        }
    }
    vector<PhaseBreak> known = joins != nullptr ? joins->shared : vector<PhaseBreak>();
    for (size_t k = 0; k < crossed.size(); ++k) {
        if (crossed[k]) {
            known.push_back(joins->crossings[k]);
            ++fit.unlinked_crossings;
        }
    }
    fit.breaks = join_breaks(unlinked, std::move(alike), {by_allele[0]->length, by_allele[1]->length},
                             known);
    fit.placed = placed_reads.size();
    fit.unspanned = fit.unread;
    return fit;
}

}

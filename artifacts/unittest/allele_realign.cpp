/// \file allele_realign.cpp
///
/// Unit tests for aligning a region's reads to new alleles.

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

#include "../../src/unittest/catch.hpp"
#include "../../src/utility.hpp"
#include "../allele_realign.hpp"
#include "../external_program.hpp"

namespace vg {
namespace unittest {

using namespace vg::multipass;

/// Return the matched bases of `alignment` and the bases of the graph it covers, as the
/// tenth and eleventh columns of vg's GAF give them.
static pair<size_t, size_t> matches_and_span(const Alignment& alignment) {
    size_t matches = 0;
    size_t span = 0;
    for (const Mapping& mapping : alignment.path().mapping()) {
        for (const Edit& edit : mapping.edit()) {
            if (edit.from_length() == edit.to_length() && edit.sequence().empty()) {
                matches += edit.from_length();
            }
            span += edit.from_length();
        }
    }
    return {matches, span};
}

TEST_CASE("A failing program is reported", "[allele_realign]") {
    Alignment read;
    read.set_name("read");
    read.set_sequence("ACGTACGTACGT");
    RealignParams params{.vg = "/nonexistent/vg"};
    const string beside = temp_file::create_directory();
    SECTION("Its files are removed") {
        const Realigned realigned = realign_reads({"ACGTACGTACGTACGT"}, {ReadRecord(read)}, params);
        REQUIRE(realigned.error == "/nonexistent/vg: program not found");
        REQUIRE(realigned.by_allele.empty());
    }
    SECTION("Its files are kept in the directory given, which is made") {
        params.keep_failed = beside + "/failed";
        const Realigned realigned = realign_reads({"ACGTACGTACGTACGT"}, {ReadRecord(read)}, params);
        const string said = "\nIts files are kept in ";
        const size_t at = realigned.error.find(said);
        REQUIRE(at != string::npos);
        const string kept = realigned.error.substr(at + said.size());
        REQUIRE(kept.find(params.keep_failed + "/") == 0);
        REQUIRE(std::filesystem::exists(kept + "/allele.gfa"));
    }
    temp_file::remove(beside);
}

TEST_CASE("Realignment that throws leaves no directory behind", "[allele_realign]") {
    Alignment read;
    read.set_name("read");
    read.set_sequence("ACGTACGTACGT");
    // Programs that do nothing, and a scheduler that throws once the directories are made.
    const string beside = temp_file::create_directory();
    const auto directories = [&beside]() {
        const std::filesystem::directory_iterator entries(std::filesystem::path(beside).parent_path());
        return std::distance(begin(entries), end(entries));
    };
    const auto before = directories();
    auto during = before;
    RealignParams params{.vg = find_program("true").value(), .run_tasks = [&](vector<RealignTask>&) {
        during = directories();
        throw std::runtime_error("no threads");
    }};
    REQUIRE_THROWS(realign_reads({"ACGTACGTACGTACGT", "ACGTACGTACGTACGA"}, {ReadRecord(read)}, params));
    REQUIRE(during == before + 2);
    REQUIRE(directories() == before);
    temp_file::remove(beside);
}

TEST_CASE("A read aligned to an allele has the mapping quality of how well it fits", "[allele_realign]") {
    constexpr size_t node = RealignedReads::node_length;
    std::mt19937 generator(3);
    // An allele of 60 kb and a read of 20 kb, aligned from `at` of either strand of the allele on, with
    // `skipped` bases of its own before what is aligned and `rest` after it, and a substitution at every
    // `apart` bases, or none for 0. All its qualities are 20: it has 1 error in 100 bases.
    constexpr size_t length = 60'000;
    auto read_at = [&](size_t at, bool reverse, size_t skipped, size_t rest, size_t apart, size_t bases = 20'000) {
        Alignment read;
        string sequence;
        for (size_t i = 0; i < bases; ++i) {
            sequence += "ACGT"[generator() % 4];
        }
        read.set_sequence(sequence);
        read.set_quality(string(bases, (char)20));
        auto add = [&](Mapping* mapping, size_t from, size_t to, const string& other) {
            Edit* edit = mapping->add_edit();
            edit->set_from_length((int)from);
            edit->set_to_length((int)to);
            edit->set_sequence(other);
        };
        size_t on_read = 0;
        const size_t end = bases - rest;
        for (size_t place = at; on_read < end;) {
            // The node that has the place, along the strand that the read is of, and how much of it is left.
            const size_t forwards = reverse ? length - 1 - place : place;
            const size_t id = forwards / node, begins = id * node, ends = std::min(begins + node, length);
            Mapping* mapping = read.mutable_path()->add_mapping();
            mapping->mutable_position()->set_node_id((nid_t)id + 1);
            mapping->mutable_position()->set_is_reverse(reverse);
            mapping->mutable_position()->set_offset(reverse ? ends - 1 - forwards : forwards - begins);
            if (on_read == 0 && skipped > 0) {
                add(mapping, 0, skipped, sequence.substr(0, skipped));
                on_read = skipped;
            }
            size_t left = std::min(reverse ? forwards - begins + 1 : ends - forwards, end - on_read);
            place += left;
            while (left > 0) {
                const size_t same = apart == 0 ? left : std::min(left, apart - 1 - on_read % apart);
                if (same > 0) {
                    add(mapping, same, same, "");
                } else {
                    add(mapping, 1, 1, sequence.substr(on_read, 1));
                }
                on_read += std::max<size_t>(same, 1);
                left -= std::max<size_t>(same, 1);
            }
        }
        if (rest > 0) {
            Mapping* mapping = read.mutable_path()->mutable_mapping(read.path().mapping_size() - 1);
            add(mapping, 0, rest, sequence.substr(end));
        }
        return read;
    };
    for (const bool reverse : {false, true}) {
        // As its qualities say, or better.
        REQUIRE(fit_quality(read_at(10'000, reverse, 0, 0, 0), length) == 60);
        REQUIRE(fit_quality(read_at(10'000, reverse, 0, 0, 100), length) == 60);
        // 2% apart where 1% are errors: of another copy.
        REQUIRE(fit_quality(read_at(10'000, reverse, 0, 0, 50), length) < 5);
        // It runs off either end of the allele, and is judged by what is on it.
        REQUIRE(fit_quality(read_at(0, reverse, 15'000, 0, 100), length) == 60);
        REQUIRE(fit_quality(read_at(length - 5'000, reverse, 0, 15'000, 100), length) == 60);
        REQUIRE(fit_quality(read_at(0, reverse, 15'000, 0, 20), length) < 5);
        // As much is left over where the allele goes on.
        REQUIRE(fit_quality(read_at(20'000, reverse, 13'500, 0, 100), length) == 0);
        REQUIRE(fit_quality(read_at(20'000, reverse, 0, 13'500, 100), length) == 0);
        REQUIRE(fit_quality(read_at(20'000, reverse, 0, 6'500, 100), length) == 60);
    }
    // Of a read without qualities only how much of it is aligned is known.
    Alignment bare = read_at(10'000, false, 0, 0, 50);
    bare.clear_quality();
    REQUIRE(fit_quality(bare, length) == 60);
    bare.clear_path();
    REQUIRE(fit_quality(bare, length) == 0);
    // More substitutions never make for a higher one, and a long read's few beyond its errors are allowed.
    double last = 61.0;
    for (size_t substitutions = 0; substitutions < 200; ++substitutions) {
        const double quality = fit_quality(substitutions, 50.0, 20'000);
        REQUIRE(quality <= last);
        last = quality;
    }
    REQUIRE(last < 1.0);
    REQUIRE(fit_quality(520, 500.0, 100'000) > 50.0);
}

TEST_CASE("A read with more than one record is not aligned", "[.][allele_realign_vg]") {
    const char* vg = std::getenv("VG_REALIGN_VG");
    if (vg == nullptr) {
        SUCCEED("VG_REALIGN_VG is not set");
        return;
    }
    std::mt19937 generator(7);
    auto random_bases = [&](size_t length) {
        string bases;
        for (size_t i = 0; i < length; ++i) {
            bases += "ACGT"[generator() % 4];
        }
        return bases;
    };
    const string allele = random_bases(20000);
    auto record = [](const string& name, const string& bases, int32_t mapq) {
        Alignment read;
        read.set_name(name);
        read.set_sequence(bases);
        read.set_mapping_quality(mapq);
        return read;
    };
    // A read with two records; one read of one record with a low mapping quality.
    const vector<Alignment> reads{record("both", allele.substr(1000, 3000), 60),
                                  record("both", allele.substr(5000, 3000), 60),
                                  record("low", allele.substr(14000, 3000), 5)};
    const Realigned realigned = realign_reads({allele}, {reads.begin(), reads.end()}, RealignParams{.vg = vg});
    REQUIRE(realigned.error.empty());
    map<string, Alignment> aligned;
    for (const auto& [name, packed] : realigned.by_allele.at(0)) {
        aligned.emplace(name, packed.unpack());
    }
    REQUIRE(aligned.size() == 1);
    REQUIRE(aligned.at("low").name() == "low");
    // It fits, whatever its record says of the graph.
    REQUIRE(aligned.at("low").mapping_quality() == 60);
}

TEST_CASE("A read that fits two copies in an allele has one alignment, of the mapping quality of its fit",
          "[.][allele_realign_vg]") {
    const char* vg = std::getenv("VG_REALIGN_VG");
    if (vg == nullptr) {
        SUCCEED("VG_REALIGN_VG is not set");
        return;
    }
    std::mt19937 generator(13);
    auto random_bases = [&](size_t length) {
        string bases;
        for (size_t i = 0; i < length; ++i) {
            bases += "ACGT"[generator() % 4];
        }
        return bases;
    };
    const string copy = random_bases(8000);
    const string allele = random_bases(5000) + copy + random_bases(5000) + copy + random_bases(5000);
    Alignment read;
    read.set_name("inside");
    read.set_sequence(copy.substr(2000, 4000));
    read.set_quality(string(4000, (char)20));
    read.set_mapping_quality(3);
    const string preset = GENERATE("r10", "hifi");
    const Realigned realigned =
        realign_reads({allele}, {ReadRecord(read)}, RealignParams{.vg = vg, .preset = preset});
    REQUIRE(realigned.error.empty());
    REQUIRE(realigned.by_allele.at(0).size() == 1);
    const Alignment aligned = realigned.by_allele.at(0).begin()->second.unpack();
    REQUIRE(aligned.score() > 0);
    REQUIRE(aligned.mapping_quality() == 60);
    const Realigned as_recorded = realign_reads({allele}, {ReadRecord(read)},
                                                RealignParams{.vg = vg, .preset = preset, .by_fit = false});
    REQUIRE(as_recorded.error.empty());
    REQUIRE(as_recorded.by_allele.front().begin()->second.unpack().mapping_quality() == 3);
}

TEST_CASE("Reads aligned in runs of a few, in any order, are aligned as in one run",
          "[.][allele_realign_vg]") {
    const char* vg = std::getenv("VG_REALIGN_VG");
    if (vg == nullptr) {
        SUCCEED("VG_REALIGN_VG is not set");
        return;
    }
    std::mt19937 generator(11);
    auto random_bases = [&](size_t length) {
        string bases;
        for (size_t i = 0; i < length; ++i) {
            bases += "ACGT"[generator() % 4];
        }
        return bases;
    };
    const string allele = random_bases(20000);
    // The second allele has an insertion, and the third is the first again.
    const string inserted = allele.substr(0, 9000) + random_bases(300) + allele.substr(9000);
    const vector<string> alleles{allele, inserted, allele};
    vector<Alignment> reads;
    for (size_t i = 0; i < 7; ++i) {
        Alignment& read = reads.emplace_back();
        read.set_name("read" + std::to_string(i));
        read.set_sequence(inserted.substr(1500 * i, 4000));
        read.set_mapping_quality(60);
    }
    // With the settings of either kind of read.
    const string preset = GENERATE("r10", "hifi");
    const Realigned whole = realign_reads(alleles, {reads.begin(), reads.end()}, RealignParams{.vg = vg, .preset = preset});
    REQUIRE(whole.error.empty());
    // Runs of at least two reads, as many as eight runs at once ask for, run last first, each on
    // one thread.
    size_t runs = 0;
    RealignParams params{.vg = vg, .batch_reads = 2, .runs_at_once = 8, .preset = preset};
    params.run_tasks = [&](vector<RealignTask>& tasks) {
        runs = tasks.size();
        for (auto task = tasks.rbegin(); task != tasks.rend(); ++task) {
            task->run(1);
        }
    };
    const Realigned batched = realign_reads(alleles, {reads.begin(), reads.end()}, params);
    REQUIRE(batched.error.empty());
    // Two alleles aligned to, each in three runs: no more, so that each has two reads.
    REQUIRE(runs == 6);
    REQUIRE(batched.by_allele.size() == alleles.size());
    for (size_t a = 0; a < alleles.size(); ++a) {
        REQUIRE(batched.by_allele[a].size() == whole.by_allele[a].size());
        // The time giraffe took over a read is all that differs.
        for (const auto& [name, packed] : whole.by_allele[a]) {
            const Alignment alignment = packed.unpack();
            const Alignment other = batched.by_allele[a].at(name).unpack();
            REQUIRE(other.path().SerializeAsString() == alignment.path().SerializeAsString());
            REQUIRE(other.sequence() == alignment.sequence());
            REQUIRE(other.score() == alignment.score());
            REQUIRE(other.mapping_quality() == alignment.mapping_quality());
        }
    }
}

TEST_CASE("Reads are aligned to recorded alleles", "[.][allele_realign_cases]") {
    // A line naming the case, its reads as FASTQ, their mapping qualities (name and value, one a
    // line), and the file of each allele with flanks, as FASTA of one line.
    const char* path = std::getenv("VG_REALIGN_CASE");
    const char* vg = std::getenv("VG_REALIGN_VG");
    if (path == nullptr || vg == nullptr) {
        SUCCEED("VG_REALIGN_CASE or VG_REALIGN_VG is not set");
        return;
    }
    std::ifstream in(path);
    string line;
    REQUIRE(std::getline(in, line));
    std::istringstream fields(line);
    string name;
    string reads_path;
    string mapq_path;
    fields >> name >> reads_path >> mapq_path;
    vector<string> alleles;
    for (string allele_path; fields >> allele_path;) {
        std::ifstream fasta(allele_path);
        string header;
        string bases;
        std::getline(fasta, header);
        std::getline(fasta, bases);
        alleles.push_back(bases);
    }
    std::map<string, int32_t> mapq;
    {
        std::ifstream values(mapq_path);
        string read;
        int32_t value;
        while (values >> read >> value) {
            mapq[read] = value;
        }
    }
    vector<Alignment> reads;
    {
        std::ifstream fastq(reads_path);
        string header;
        string bases;
        string plus;
        string quality;
        while (std::getline(fastq, header) && std::getline(fastq, bases)
               && std::getline(fastq, plus) && std::getline(fastq, quality)) {
            Alignment& read = reads.emplace_back();
            read.set_name(header.substr(1, header.find_first_of(" \t") - 1));
            read.set_sequence(bases);
            for (char& base : quality) {
                base = (char)(base - 33);
            }
            read.set_quality(quality);
            read.set_mapping_quality(mapq.at(read.name()));
        }
    }
    RealignParams params{.vg = vg};
    const Realigned realigned = realign_reads(alleles, {reads.begin(), reads.end()}, params);
    REQUIRE(realigned.error.empty());
    std::cerr << name << "\treads\t" << reads.size() << std::endl;
    for (size_t a = 0; a < alleles.size(); ++a) {
        std::cerr << name << "\tallele\t" << a << "\taligned\t" << realigned.by_allele[a].size()
                  << std::endl;
        for (const auto& [read, packed] : realigned.by_allele[a]) {
            const Alignment alignment = packed.unpack();
            const auto [matches, span] = matches_and_span(alignment);
            std::cout << a << "\t" << read << "\t" << alignment.mapping_quality() << "\t"
                      << matches << "\t" << span << "\t" << alignment.score() << std::endl;
        }
    }
}

TEST_CASE("A packed alignment is unpacked as it was, and shares its read's bases", "[allele_realign]") {
    Alignment alignment;
    alignment.set_name("read");
    alignment.set_sequence("ACGTACGT");
    alignment.set_quality(string("\x05\x06\x07\x08\x09\x0a\x0b\x0c", 8));
    alignment.set_score(7);
    alignment.set_mapping_quality(33);
    Mapping* mapping = alignment.mutable_path()->add_mapping();
    mapping->mutable_position()->set_node_id(3);
    Edit* edit = mapping->add_edit();
    edit->set_from_length(8);
    edit->set_to_length(8);
    const auto bases = make_shared<const ReadBases>(ReadBases{alignment.sequence(), alignment.quality()});
    const PackedAlignment packed(alignment, bases);
    REQUIRE(bases.use_count() == 2);
    REQUIRE(packed.score() == 7);
    REQUIRE(packed.aligned());
    REQUIRE(packed.unpack().SerializeAsString() == alignment.SerializeAsString());
    // Given bases that are not the alignment's, it keeps its own.
    const PackedAlignment apart(alignment, make_shared<const ReadBases>(ReadBases{"ACGT", ""}));
    REQUIRE(apart.unpack().SerializeAsString() == alignment.SerializeAsString());
    alignment.clear_path();
    REQUIRE(!PackedAlignment(alignment).aligned());
}

TEST_CASE("Reads speak against a pair of alleles that lacks one strand's", "[allele_realign]") {
    // Two strands with 20 differences in 40 kb, and 10 reads of 10 kb from each, the even ones
    // aligned backwards.
    std::mt19937 generator(11);
    string first;
    for (size_t i = 0; i < 40'000; ++i) {
        first += "ACGT"[generator() % 4];
    }
    string second = first;
    for (size_t at = 1'000; at < second.size(); at += 2'000) {
        second[at] = second[at] == 'A' ? 'C' : 'A';
    }
    const array<string, 2> strands{first, second};
    auto aligned = [&](const string& allele, const string& read, size_t from, bool backwards) {
        Alignment alignment;
        alignment.set_sequence(backwards ? reverse_complement(read) : read);
        alignment.set_mapping_quality(60);
        int score = 0;
        vector<Mapping> mappings;
        for (size_t at = from; at < from + read.size();) {
            const size_t node = at / RealignedReads::node_length;
            const size_t begins = node * RealignedReads::node_length;
            const size_t ends = std::min(begins + RealignedReads::node_length, allele.size());
            const size_t to = std::min(ends, from + read.size());
            Mapping mapping;
            mapping.mutable_position()->set_node_id((nid_t)node + 1);
            mapping.mutable_position()->set_is_reverse(backwards);
            mapping.mutable_position()->set_offset((int64_t)(backwards ? ends - to : at - begins));
            vector<Edit> edits;
            for (; at < to; ++at) {
                Edit edit;
                edit.set_from_length(1);
                edit.set_to_length(1);
                const char base = read[at - from];
                if (base != allele[at]) {
                    edit.set_sequence(string(1, backwards ? reverse_complement(base) : base));
                }
                score += base == allele[at] ? 1 : -4;
                edits.push_back(edit);
            }
            if (backwards) {
                std::ranges::reverse(edits);
            }
            for (const Edit& edit : edits) {
                *mapping.add_edit() = edit;
            }
            mappings.push_back(mapping);
        }
        if (backwards) {
            std::ranges::reverse(mappings);
        }
        for (const Mapping& mapping : mappings) {
            *alignment.mutable_path()->add_mapping() = mapping;
        }
        alignment.set_score(score);
        return alignment;
    };
    // The mapping quality of a read that differs from an allele, and whether its record is good.
    int32_t unlike = 60;
    bool good_record = false;
    auto fit = [&](const array<string, 2>& alleles, size_t from, size_t to, const string& leave_out) {
        array<RealignedReads, 2> reads;
        for (int a = 0; a < 2; ++a) {
            reads[a].length = alleles[a].size();
            reads[a].site_from = from;
            reads[a].site_to = to;
            for (size_t k = 0; k < 20; ++k) {
                const string name = std::to_string(k % 2) + "." + std::to_string(k);
                const size_t at = (k / 2) * 2'000;
                Alignment read = aligned(alleles[a], strands[k % 2].substr(at, 10'000), at, k % 4 < 2);
                read.set_mapping_quality(read.score() < 10'000 ? unlike : 60);
                reads[a].by_read.emplace(name, read);
            }
        }
        return pair_fit({&reads[0], &reads[1]}, [&](const string& name) {
            return leave_out.empty() || !name.starts_with(leave_out);
        }, nullptr, [&](const string&) { return good_record; });
    };
    auto places = [&](const array<string, 2>& alleles, size_t from, size_t to, const string& leave_out) {
        return fit(alleles, from, to, leave_out).unexplained;
    };
    REQUIRE(places(strands, 0, 40'000, "") == 0);
    REQUIRE(places({second, first}, 0, 40'000, "") == 0);
    // Four reads of a strand or more are across the differences from 7 kb to 21 kb.
    REQUIRE(places({first, first}, 0, 40'000, "") == 8);
    REQUIRE(places({second, second}, 0, 40'000, "") == 8);
    REQUIRE(places({first, first}, 12'000, 16'000, "") == 2);
    // Reads that fit neither allele say what is lacking where their records are good, and nothing of the
    // right pair.
    unlike = 0;
    REQUIRE(places({first, first}, 0, 40'000, "") == 0);
    good_record = true;
    REQUIRE(places({first, first}, 0, 40'000, "") == 8);
    REQUIRE(places({first, first}, 0, 40'000, "1.") == 0);
    REQUIRE(places(strands, 0, 40'000, "") == 0);
    unlike = 60;
    good_record = false;
    // Reads of another copy are not counted, and what they are like is not looked for.
    REQUIRE(places({first, first}, 0, 40'000, "1.") == 0);
    // Each of the 20 reads fits its own strand's allele at every base, and five differences or fewer
    // where that is not there.
    REQUIRE(fit(strands, 0, 40'000, "").score == 20 * 10'000);
    REQUIRE(fit({first, first}, 0, 40'000, "").score == 20 * 10'000 - 10 * 5 * 5);
    // The last read ends at 28 kb.
    REQUIRE(fit(strands, 2'000, 26'000, "").unspanned == 0);
    REQUIRE(fit(strands, 2'000, 27'000, "").unspanned == 2 * 1'000);
    REQUIRE(fit(strands, 2'000, 40'000, "").unspanned == 2 * 12'000);
    REQUIRE(fit(strands, 2'000, 40'000, "").unread == 2 * 12'000);
    REQUIRE(fit(strands, 2'000, 40'000, "").bases == 2 * 38'000);
    // A read of no mapping quality runs through bases, where no other does, as well as one of any.
    for (const bool low : {false, true}) {
        array<RealignedReads, 2> reads;
        for (int a = 0; a < 2; ++a) {
            reads[a].length = strands[a].size();
            reads[a].site_from = 2'000;
            reads[a].site_to = 27'000;
            for (size_t k = 0; k < (low ? 22 : 20); ++k) {
                const size_t at = (k / 2) * 2'000;
                Alignment read = aligned(strands[a], strands[k % 2].substr(at, 10'000), at, k % 4 < 2);
                read.set_mapping_quality(k < 20 ? 60 : 0);
                reads[a].by_read.emplace(std::to_string(k), read);
            }
        }
        const PairFit covered = pair_fit({&reads[0], &reads[1]}, [](const string&) { return true; });
        REQUIRE(covered.unspanned == (low ? 0 : 2 * 1'000));
        REQUIRE(covered.flawed() == !low);
    }
    // A read runs through bases whether its record is mostly on the site or not.
    REQUIRE(fit(strands, 12'000, 13'000, "0.").unspanned == 0);
    // Reads link the site's ends where differences are never further apart than a read is long.
    REQUIRE(fit(strands, 5'000, 23'000, "").breaks.empty());
    REQUIRE(fit(strands, 5'000, 27'000, "").breaks.size() == 1);
    REQUIRE(fit({first, first}, 5'000, 23'000, "").breaks.size() == 1);
    // Where the strands are alike for 12 kb, reads still run through each base there, but none has
    // a difference on either side.
    const string apart = second;
    second = second.substr(0, 8'000) + first.substr(8'000, 12'000) + second.substr(20'000);
    bool by_fit = true;
    auto fit_alike = [&]() {
        array<RealignedReads, 2> reads;
        const array<string, 2> alleles{first, second};
        for (int a = 0; a < 2; ++a) {
            reads[a].length = alleles[a].size();
            reads[a].by_fit = by_fit;
            reads[a].site_from = 5'000;
            reads[a].site_to = 23'000;
            for (size_t k = 0; k < 20; ++k) {
                const size_t at = (k / 2) * 2'000;
                reads[a].by_read.emplace(std::to_string(k), aligned(alleles[a], alleles[k % 2].substr(at, 10'000),
                                                                    at, k % 4 < 2));
            }
        }
        return pair_fit({&reads[0], &reads[1]}, [](const string&) { return true; });
    };
    const PairFit alike = fit_alike();
    // Each read is on both alleles.
    REQUIRE(alike.placed == 20);
    by_fit = false;
    REQUIRE(fit_alike().placed == 0);
    REQUIRE(alike.unspanned == 0);
    REQUIRE(alike.unexplained == 0);
    // The last difference before is at 7 kb and the first after at 21 kb.
    REQUIRE(alike.breaks.size() == 1);
    REQUIRE(alike.breaks.front() == PhaseBreak{{{{7'001, 21'000}, {7'001, 21'000}}}, {14'000, 14'000}});
    // One of the two has a wrong base in that stretch, as one of two unitigs of it may, and each goes
    // on as the other strand after it. Reads of both strands have the right base, so that along one
    // allele they go from difference to difference. Along the other none has the wrong one.
    const array<string, 2> crossed{first.substr(0, 14'000) + second.substr(14'000),
                                   second.substr(0, 14'000) + first.substr(14'000)};
    array<string, 2> wrong = crossed;
    wrong[1][14'000] = wrong[1][14'000] == 'A' ? 'C' : 'A';
    array<RealignedReads, 2> reads;
    for (int a = 0; a < 2; ++a) {
        reads[a].length = wrong[a].size();
        reads[a].site_from = 5'000;
        reads[a].site_to = 23'000;
        for (size_t k = 0; k < 60; ++k) {
            const size_t at = (k / 2) * 1'000;
            reads[a].by_read.emplace(std::to_string(k), aligned(wrong[a], (k % 2 == 0 ? first : second).substr(at, 10'000),
                                                                at, k % 4 < 2));
        }
    }
    const PairFit apart_again = pair_fit({&reads[0], &reads[1]}, [](const string&) { return true; });
    REQUIRE(apart_again.breaks.size() == 1);
    REQUIRE((apart_again.breaks[0].cut[0] > 8'000 && apart_again.breaks[0].cut[0] < 20'000));
}

TEST_CASE("Reads with errors do not link a pair of alleles across a wrong join", "[allele_realign]") {
    // Two strands of 60 kb with a difference every 100 bases, and 60 reads of 15 kb of each, with 2% of
    // their bases wrong. A read across a wrong join has one of the other strand's bases there by its errors
    // about one time in four, so several do.
    constexpr size_t length = 60'000, read_length = 15'000;
    std::mt19937 generator(23);
    auto other_base = [&](char base) {
        char other = base;
        while (other == base) {
            other = "ACGT"[generator() % 4];
        }
        return other;
    };
    array<string, 2> strands;
    for (size_t i = 0; i < length; ++i) {
        strands[0] += "ACGT"[generator() % 4];
    }
    strands[1] = strands[0];
    for (size_t at = 50; at < length; at += 100) {
        strands[1][at] = other_base(strands[1][at]);
    }
    vector<pair<size_t, string>> reads;
    for (size_t k = 0; k < 120; ++k) {
        const size_t from = (k / 2) * (length - read_length) / 59;
        string read = strands[k % 2].substr(from, read_length);
        for (char& base : read) {
            base = generator() % 50 == 0 ? other_base(base) : base;
        }
        reads.emplace_back(from, read);
    }
    // The site is from 5 kb to 55 kb.
    auto fit = [&](const array<string, 2>& alleles, const PathJoins* joins) {
        array<RealignedReads, 2> realigned;
        for (int a = 0; a < 2; ++a) {
            realigned[a].length = length;
            realigned[a].site_from = 5'000;
            realigned[a].site_to = 55'000;
            for (size_t k = 0; k < reads.size(); ++k) {
                const auto& [from, bases] = reads[k];
                Alignment alignment;
                alignment.set_sequence(bases);
                alignment.set_mapping_quality(60);
                int score = 0;
                for (size_t at = from; at < from + bases.size();) {
                    const size_t node = at / RealignedReads::node_length;
                    const size_t to = std::min({(node + 1) * RealignedReads::node_length, length, from + bases.size()});
                    Mapping* mapping = alignment.mutable_path()->add_mapping();
                    mapping->mutable_position()->set_node_id((nid_t)node + 1);
                    mapping->mutable_position()->set_offset((int64_t)(at - node * RealignedReads::node_length));
                    for (; at < to; ++at) {
                        Edit* edit = mapping->add_edit();
                        edit->set_from_length(1);
                        edit->set_to_length(1);
                        const bool matches = bases[at - from] == alleles[a][at];
                        if (!matches) {
                            edit->set_sequence(string(1, bases[at - from]));
                        }
                        score += matches ? 1 : -4;
                    }
                }
                alignment.set_score(score);
                realigned[a].by_read.emplace(std::to_string(k), alignment);
            }
        }
        return pair_fit({&realigned[0], &realigned[1]}, [](const string&) { return true; }, joins);
    };
    auto crossed_at = [&](size_t at) {
        return array<string, 2>{strands[0].substr(0, at) + strands[1].substr(at),
                                strands[1].substr(0, at) + strands[0].substr(at)};
    };
    REQUIRE(fit(strands, nullptr).breaks.empty());
    const PairFit crossed = fit(crossed_at(30'000), nullptr);
    REQUIRE(!crossed.breaks.empty());
    for (const PhaseBreak& at : crossed.breaks) {
        REQUIRE((at.stretch[0].first >= 28'000 && at.stretch[0].second <= 32'000));
    }
    // Of paths, what both take is a break and no other place within, whatever the reads say of it.
    const PathJoins shared{.shared = {PhaseBreak{{{{20'000, 21'000}, {20'000, 21'000}}}, {0, 0}}}};
    PairFit paths = fit(crossed_at(30'000), &shared);
    REQUIRE(paths.breaks == vector<PhaseBreak>{PhaseBreak{{{{20'000, 21'000}, {20'000, 21'000}}}, {20'500, 20'500}}});
    REQUIRE(paths.unlinked_ends == array<bool, 2>{false, false});
    const PathJoins none;
    REQUIRE(fit(strands, &none).breaks.empty());
    // A flank of the other strand is not linked to the site: at its start, and at its end.
    paths = fit(crossed_at(5'000), &none);
    REQUIRE(paths.unlinked_ends == array<bool, 2>{true, false});
    REQUIRE(paths.breaks.size() == 1);
    REQUIRE(paths.breaks[0].stretch[0].second < 7'000);
    paths = fit(crossed_at(55'000), &none);
    REQUIRE(paths.unlinked_ends == array<bool, 2>{false, true});
    REQUIRE(paths.breaks.size() == 1);
    // Two unitigs that each could go on to either of two others: the paths may be put together the wrong
    // way there, and share nothing.
    const PathJoins between{.crossings = {PhaseBreak{{{{29'000, 30'000}, {29'000, 30'000}}}, {0, 0}}}};
    paths = fit(crossed_at(30'000), &between);
    REQUIRE(paths.breaks.size() == 1);
    REQUIRE(paths.breaks[0].stretch == between.crossings[0].stretch);
    REQUIRE(paths.unlinked_crossings == 1);
    REQUIRE(paths.unlinked_ends == array<bool, 2>{false, false});
    // Where reads go across they are linked, and with too few of them they are not, right as they are.
    REQUIRE(fit(strands, &between).breaks.empty());
    std::erase_if(reads, [&](const auto& read) { return read.first < 30'000 && read.first + read_length > 30'000; });
    paths = fit(strands, &between);
    REQUIRE(paths.breaks.size() == 1);
    REQUIRE(paths.breaks[0].stretch == between.crossings[0].stretch);
    REQUIRE(fit(strands, &none).breaks.empty());
}

TEST_CASE("A pair of alleles is replaced only where the reads find it at fault and another less so",
          "[allele_realign]") {
    // The places that neither allele explains, the bases no read runs through, and the score.
    auto pair = [](size_t unexplained, size_t unspanned, int64_t score) {
        return PairFit{.unexplained = unexplained, .unspanned = unspanned, .score = score};
    };
    // One without a fault stays, whatever the other's score.
    REQUIRE(!better_pair(pair(0, 30'357, 1'871'194), pair(0, 0, 1'853'949)));
    REQUIRE(!better_pair(pair(0, 0, 5'000'000), pair(10, 0, 1'000'000)));
    // Half of one fault and no more of the other is better, where the reads fit it about as well.
    REQUIRE(better_pair(pair(80, 0, 995), pair(447, 0, 1'000)));
    // Not where much of the other is filled in as called.
    REQUIRE(!better_pair(pair(80, 684'952, 1'001), pair(447, 0, 1'000)));
    REQUIRE(better_pair(pair(0, 12'556, 1'000), pair(2, 108'013, 1'000)));
    REQUIRE(!better_pair(pair(80, 0, 800), pair(447, 0, 1'000)));
    REQUIRE(!better_pair(pair(300, 0, 1'005), pair(447, 0, 1'000)));
    // Less of one and more of the other is not, nor is a tie, but for a clear difference in fit.
    REQUIRE(!better_pair(pair(14, 10'044, 1'020), pair(146, 0, 1'000)));
    REQUIRE(!better_pair(pair(0, 12'382, 1'001), pair(0, 12'382, 1'000)));
    REQUIRE(better_pair(pair(1'009, 9'112'604, 3'000), pair(2'313, 32'497, 1'000)));
    // Nor is one with few such places for want of the reads that would say so.
    PairFit doubled = pair(80, 0, 995), both = pair(447, 0, 1'000);
    both.placed = 1'000;
    doubled.placed = 970;
    REQUIRE(better_pair(doubled, both));
    doubled.placed = 900;
    REQUIRE(!better_pair(doubled, both));
}

TEST_CASE("A pair fits better only where it is better in something that reads say and worse in nothing",
          "[allele_realign]") {
    auto pair = [](size_t unexplained, size_t placed, int64_t score, size_t unspanned) {
        return PairFit{.unexplained = unexplained, .unspanned = unspanned, .placed = placed, .score = score};
    };
    auto by = [](const PairFit& other, const PairFit& pair) {
        const PairChoice choice = fits_better(other, pair);
        return (choice.other ? "better: " : "not: ") + choice.by;
    };
    const PairFit without = pair(40, 1'000, 50'000, 500);
    REQUIRE(by(pair(1, 1'100, 53'000, 500), without) == "better: places+placed+score");
    REQUIRE(by(pair(40, 1'000, 50'001, 500), without) == "better: score");
    REQUIRE(by(without, without) == "not: alike");
    // A little less of any is enough against it, which `choose_pair` lets pass.
    REQUIRE(by(pair(1, 1'000, 49'999, 500), without) == "not: score");
    REQUIRE(by(pair(1, 999, 53'000, 500), without) == "not: placed");
    REQUIRE(by(pair(41, 1'100, 49'000, 500), without) == "not: places+score");
    // A pair with open joins alone is taken over a scaffolded one that fits as well only if less of it is filled in.
    REQUIRE((choose_unopposed(pair(40, 1'000, 50'000, 499), without).other
             && choose_unopposed(pair(40, 1'000, 50'000, 499), without).by == "alike, with fewer bases filled in"));
    REQUIRE((!choose_unopposed(without, without).other && choose_unopposed(without, without).by == "alike"));
    REQUIRE(!choose_unopposed(pair(40, 1'000, 50'000, 501), without).other);
    REQUIRE(!choose_unopposed(pair(40, 1'000, 49'999, 0), without).other);
    REQUIRE(!choose_unopposed(pair(39, 1'000, 49'999, 0), without).other);
    REQUIRE(choose_unopposed(pair(39, 1'000, 50'000, 500), without).other);
    // Nor is it better for what is left out of it, or with more that is filled in.
    REQUIRE(by(pair(40, 1'000, 50'000, 0), without) == "not: alike");
    REQUIRE(better_pair(pair(40, 1'000, 49'000, 0), without));
    REQUIRE(by(pair(1, 1'100, 53'000, 501), without) == "not: bases");
}

TEST_CASE("Alleles with open joins are taken only where the reads fit them better than without, and than any others",
          "[allele_realign]") {
    auto pair = [](size_t unexplained, size_t placed, int64_t score) {
        return PairFit{.unexplained = unexplained, .placed = placed, .score = score};
    };
    const PairFit without = pair(360, 4'710, 84'591), right = pair(1, 5'440, 89'226), rival = pair(23, 5'437, 89'195),
                  worse = pair(360, 4'700, 85'000);
    using Fits = vector<optional<PairFit>>;
    auto by = [](const string& declined, const optional<PairFit>& without, const Fits& with) {
        const OpenChoice choice = choose_open(declined, without, with);
        return (choice.best ? std::to_string(*choice.best) : string("none")) + ": " + choice.by;
    };
    REQUIRE(by("", without, {right}) == "0: the reads against no joins");
    REQUIRE(by("", without, {worse, without}) == "none: the reads against no joins");
    REQUIRE(by("", without, {rival, worse, right}) == "2: the reads between sets");
    REQUIRE(choose_open("", without, {rival, worse}).against.size() == 2);
    // Of those that the best is better than, the ones that it is so by little but the score are near it.
    REQUIRE(choose_open("", without, {right, rival}).near.empty());
    const PairFit by_score = pair(1, 5'439, 89'225), by_places = pair(3, 5'440, 89'226);
    const OpenChoice choice = choose_open("", without, {by_places, right, by_score, worse});
    REQUIRE((choice.best == 1 && choice.near == vector<size_t>{2}));
    REQUIRE(choose_open("", without, {right, right}).near.empty());
    REQUIRE(reads_more(pair(0, 100, 50'000), pair(0, 100, 49'750)) == 0.5);
    REQUIRE(reads_more(pair(0, 0, 0), pair(0, 100, 49'750)) == 0.0);
    // Two that are as good as each other, and two that are each better in something.
    REQUIRE(by("", without, {right, right}) == "none: a tie between sets");
    REQUIRE(by("", without, {right, pair(0, 5'439, 89'226)}) == "none: a tie between sets");
    // Without an alignment nothing is known of it, and it could be the better one.
    REQUIRE(by("", without, {right, nullopt}) == "none: reads that could not be aligned");
    REQUIRE(by("", nullopt, {right}) == "none: reads that could not be aligned");
    // Where there is no path without them there is nothing to be better than, but for another.
    REQUIRE(by("nopath", nullopt, {worse}) == "0: there being no paths without them");
    REQUIRE(by("nopath", nullopt, {right, rival}) == "0: the reads between sets");
    REQUIRE(by("nopath", nullopt, {right, right}) == "none: a tie between sets");
    for (const string declined : {"undecided", "one-path", "no-telomere", "short-arm"}) {
        REQUIRE(by(declined, nullopt, {right}) == "none: the paths without them, which are " + declined);
    }
}

TEST_CASE("A pair that leaves reads over is not kept for the bases of another that no read runs through",
          "[allele_realign]") {
    auto pair = [](size_t unexplained, size_t unspanned, int64_t score, size_t placed) {
        return PairFit{.unexplained = unexplained, .unspanned = unspanned, .placed = placed, .score = score};
    };
    auto by = [](const PairFit& other, const PairFit& pair) {
        const PairChoice choice = choose_pair(other, pair);
        REQUIRE(choice.other == better_pair(other, pair));
        return (choice.other ? "other: " : "pair: ") + choice.by;
    };
    // One parent's allele is on both strands in part, and much of the other pair is filled in as called.
    const PairFit twice = pair(400, 0, 950, 880);
    REQUIRE(by(pair(150, 100'000, 1'000, 1'000), twice) == "other: fewer-reads");
    // Whatever the reads' score, which is less for one that has bases no read runs through.
    REQUIRE(by(pair(150, 100'000, 800, 1'000), twice) == "other: fewer-reads");
    // Not where nothing of the other is assembled: it is what was called, and no read says it is better.
    PairFit called = pair(150, 100'000, 1'000, 1'000);
    called.assembled = false;
    REQUIRE(by(called, twice) == "pair: bases");
    called.score = 2'000;
    REQUIRE(by(called, twice) == "other: score");
    // Nor where no read runs through most of it: the sizes are of a unit at the end of a chromosome, whose other
    // pair had contigs of elsewhere in it. What is filled in as called is not counted among these.
    PairFit elsewhere = pair(39, 822'090, 7'599'270, 185);
    elsewhere.unread = 760'321;
    elsewhere.bases = 1'334'828;
    const PairFit paths = pair(242, 0, 7'410'375, 175);
    REQUIRE(by(elsewhere, paths) == "pair: bases");
    elsewhere.unread = elsewhere.bases / 2;
    REQUIRE(by(elsewhere, paths) == "other: fewer-reads");
    PairFit filled = pair(1, 302'377, 1'304'624, 68);
    filled.unread = 79'005;
    filled.bases = 336'674;
    REQUIRE(by(filled, pair(16, 0, 1'236'415, 62)) == "other: fewer-reads");
    // Not for a few reads, nor where the other has more than half as many places.
    REQUIRE(by(pair(150, 100'000, 1'000, 920), twice) == "pair: bases");
    REQUIRE(by(pair(300, 100'000, 1'000, 1'000), twice) == "pair: bases+not-half");
    REQUIRE(by(pair(150, 100'000, 800, 920), twice) == "pair: bases+score");
    // Nor where the pair has too few places for them to be a fault, whatever it leaves over.
    REQUIRE(by(pair(0, 100'000, 1'000, 1'000), pair(8, 500, 990, 800)) == "pair: bases+not-half");
    // Where reads do not have the mapping quality of their fit none are counted, and nothing is left over.
    REQUIRE(by(pair(150, 100'000, 1'000, 0), pair(400, 0, 950, 0)) == "pair: bases");
    // What else decides.
    REQUIRE(by(pair(0, 0, 2'000, 100), pair(3, 0, 1'000, 100)) == "pair: unflawed");
    REQUIRE(by(pair(0, 0, 1'000, 900), pair(400, 0, 1'000, 1'000)) == "pair: placed");
    REQUIRE(by(pair(500, 5'000, 2'000, 1'000), pair(400, 0, 1'000, 1'000)) == "other: score");
    REQUIRE(by(pair(150, 0, 1'000, 1'000), pair(400, 0, 1'000, 1'000)) == "other: half-fault");
    REQUIRE(by(pair(500, 5'000, 1'000, 1'000), pair(400, 0, 1'000, 1'000)) == "pair: places+bases+not-half");
}

}
}

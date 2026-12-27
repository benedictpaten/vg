/// \file read_consensus_step.cpp
///
/// Unit tests for the read-consensus step of MultiPassCaller: a snarl, or a run of neighbouring
/// snarls, gains the consensus of the reads of a strand that disagree with what is called on
/// it, and is called with it.

#include <atomic>

#include "../../src/unittest/catch.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../allele_likelihood.hpp"
#include "../../src/integrated_snarl_finder.hpp"
#include "../linkage_collector.hpp"
#include "../linkage_hmm.hpp"
#include "../multipass_caller.hpp"
#include "../plegma_consensus.hpp"
#include "../read_likelihood_caller.hpp"
#include "../in_memory_read_source.hpp"
#include "../../src/traversal_support.hpp"
#include "../../src/sorted_vcf_writer.hpp"
#include "../../src/utility.hpp"
#include "support/decomposition_pair.hpp"

#include <bdsg/hash_graph.hpp>
#include <bdsg/overlays/path_position_overlays.hpp>
#include <gbwt/dynamic_gbwt.h>

#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <random>
#include <regex>
#include <sstream>

#include <sys/stat.h>

namespace vg {
namespace unittest {

using namespace vg::multipass;

namespace {

/// The bases strand 1 of the sample has between nodes 4 and 7, which no walk spells.
const string NOVEL = "TGCATGCAAGTCGATCGGATTACAGCTAGCTAGGATCCATGCAATGCCGTAAGCTTGCAT";

/// A graph of three snarls in a chain, 1-4, 4-7 and 7-10, each a choice of two single bases.
void make_chain(bdsg::HashGraph& graph) {
    std::mt19937 random(11);
    auto bases = [&](size_t length) {
        string seq;
        for (size_t i = 0; i < length; ++i) {
            seq += "ACGT"[random() % 4];
        }
        return seq;
    };
    const vector<string> sequences{bases(40), "A", "T", bases(30), "C", "G", bases(30), "A",
                                   "C", bases(40)};
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
}

/// The walks of the panel's four haplotypes.
const vector<vector<nid_t>> PANEL{{1, 2, 4, 5, 7, 8, 10},
                                  {1, 3, 4, 6, 7, 9, 10},
                                  {1, 2, 4, 5, 7, 8, 10},
                                  {1, 3, 4, 5, 7, 9, 10}};

/// A read of the whole of `walk`, matching every node, named `name`. With `inserted` not empty,
/// the read has those bases after node 4 and visits neither node 5 nor node 6.
Alignment read_of(const HandleGraph& graph, const string& name, const vector<nid_t>& walk,
                  const string& inserted = "") {
    Alignment aln;
    aln.set_name(name);
    string seq;
    for (nid_t n : walk) {
        if (!inserted.empty() && (n == 5 || n == 6)) {
            continue;
        }
        const string node_seq = graph.get_sequence(graph.get_handle(n, false));
        Mapping* m = aln.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(n);
        Edit* e = m->add_edit();
        e->set_from_length((int32_t)node_seq.size());
        e->set_to_length((int32_t)node_seq.size());
        seq += node_seq;
        if (!inserted.empty() && n == 4) {
            Edit* insertion = m->add_edit();
            insertion->set_to_length((int32_t)inserted.size());
            insertion->set_sequence(inserted);
            seq += inserted;
        }
    }
    aln.set_sequence(seq);
    aln.set_mapping_quality(60);
    return aln;
}

/// What a call of the chain gave.
struct Called {
    /// The records of the VCF, and its header.
    vector<string> records;
    string header;
    ReadConsensusCounts counts;
    CommitCounts committed;
    /// What the caller reported.
    string report;
};

/// Where not 0, the most bases between the bounds that the scorer aligns, in place of its own.
size_t scoring_max_bases = 0;
/// Where not 0, the most read-allele alignments the scorer makes at a site, in place of its own.
size_t scoring_max_alignments = 0;

/// Call the chain that `make` builds, whose panel is `panel`, from `reads` with the linkage
/// model, read phasing and the read-consensus step, which has the settings `options`.
/// `set_assembly`, where given, is applied to the assembly settings after `assemble`,
/// `per_strand` and `assembler`, so it can change any of them.
Called call_graph(const function<void(bdsg::HashGraph&)>& make,
                  const vector<vector<nid_t>>& panel, const vector<Alignment>& reads,
                  const ReadConsensusOptions& options, bool flatten = false,
                  bool assemble = false, bool per_strand = false,
                  shared_ptr<const ReadAssembler> assembler = nullptr,
                  const function<void(AssemblyOptions&)>& set_assembly = nullptr,
                  shared_ptr<const HomopolymerModel> hp_model = nullptr) {
    const vector<vector<nid_t>>& PANEL = panel;
    const bool consensus = options.enabled;
    bdsg::HashGraph graph;
    make(graph);
    for (size_t h = 0; h < panel.size(); ++h) {
        path_handle_t handle = graph.create_path_handle(h == 0 ? "ref" : "h" + std::to_string(h));
        for (nid_t n : panel[h]) {
            graph.append_step(handle, graph.get_handle(n));
        }
    }
    bdsg::PositionOverlay positioned(&graph);
    IntegratedSnarlFinder finder(graph);
    DecompositionPair pair(graph, finder);

    // Each haplotype is stored in both orientations, so GBWT sequences 2h and 2h + 1 are
    // haplotype h.
    gbwt::vector_type text;
    vector<size_t> haplotype_of_sequence;
    for (size_t h = 0; h < panel.size(); ++h) {
        for (nid_t id : panel[h]) {
            text.push_back(gbwt::Node::encode(id, false));
        }
        text.push_back(gbwt::ENDMARKER);
        for (auto it = panel[h].rbegin(); it != panel[h].rend(); ++it) {
            text.push_back(gbwt::Node::encode(*it, true));
        }
        text.push_back(gbwt::ENDMARKER);
        haplotype_of_sequence.push_back(h);
        haplotype_of_sequence.push_back(h);
    }
    gbwt::DynamicGBWT dynamic_gbwt;
    dynamic_gbwt.insert(text, true);
    const gbwt::GBWT index(dynamic_gbwt);

    InMemorySiteReadSource source;
    for (const Alignment& aln : reads) {
        source.add(aln);
    }
    QualAdjAlignmentScorer qual_scorer;
    MatrixAlignmentScorer plain_scorer;
    AlleleLikelihoodParams scoring;
    scoring.collect_read_phasing = true;
    scoring.hp_model = hp_model;
    if (scoring_max_bases > 0) {
        scoring.sequence_allele_max_bases = scoring_max_bases;
    }
    if (scoring_max_alignments > 0) {
        scoring.sequence_allele_max_alignments = scoring_max_alignments;
    }
    if (consensus) {
        const double clamp = -std::log(scoring.min_mismap_prob);
        scoring.span_rank = options.reads_needed(clamp);
        scoring.run_span_rank = options.run_reads_needed(clamp);
        scoring.span_loss_cap = -std::log(scoring.min_mismap_prob);
        scoring.span_gap_reach = options.run_max_junction;
    }
    GraphAlignedAlleleLikelihoodCalculator calculator(positioned, source, qual_scorer,
                                                      plain_scorer, scoring);
    ReadLikelihoodSnarlCaller genotyper(calculator);
    PathTraversalFinder traversal_finder(positioned);
    SortedVCFWriter output("sample");
    MultiPassCaller caller(positioned, genotyper, pair.distance_index, output, "sample",
                           traversal_finder, ReferencePathTable({"ref"}, {0}, {2}), false,
                           make_pair((size_t)0, numeric_limits<size_t>::max()));
    LinkageCollector collector(LinkageModel::Params(), panel.size());
    MultiPassCaller::Settings settings;
    settings.linkage = &collector;
    settings.gbwt = &index;
    settings.sequence_to_haplotype = &haplotype_of_sequence;
    settings.emit_phasing = true;
    settings.nested_calling = true;
    settings.flatten_records = flatten;
    settings.read_phasing = true;
    // The chain has too few reads to fit a temper, so it is given.
    settings.regenotype = true;
    settings.regenotype_params.temper = 1.0;
    settings.regenotype_passes = 2;
    settings.read_consensus = options;
    settings.assembly.enabled = assemble;
    settings.assembly.per_strand = per_strand;
    if (assembler != nullptr) {
        settings.assembly.assembler = assembler;
    }
    if (set_assembly) {
        set_assembly(settings.assembly);
    }
    settings.read_source = &source;
    caller.configure(settings);
    caller.add_header_lines();
    genotyper.add_header_lines(output);
    // The caller reports to stderr.
    stringstream reports;
    std::streambuf* errors = cerr.rdbuf(reports.rdbuf());
    caller.call(GraphCaller::RecurseOnFail, []() {});
    cerr.rdbuf(errors);
    stringstream written;
    output.set_contigs({{"ref", positioned.get_path_length(positioned.get_path_handle("ref"))}});
    output.write_variants(written);

    Called called;
    called.counts = caller.read_consensus_counts();
    called.committed = caller.read_consensus_commit_counts();
    called.report = reports.str();
    for (string line; getline(written, line);) {
        if (!line.empty() && line[0] != '#') {
            called.records.push_back(line);
        } else {
            called.header += line + "\n";
        }
    }
    return called;
}

/// Call the chain of `make_chain` from `reads`, with the read-consensus step on where
/// `consensus` is.
Called call_chain(const vector<Alignment>& reads, bool consensus, bool flatten = false) {
    ReadConsensusOptions options;
    options.enabled = consensus;
    return call_graph(make_chain, PANEL, reads, options, flatten);
}

/// The reads of a sample whose strand 0 is haplotype 0 and whose strand 1 is haplotype 1, with
/// `inserted` in place of the base between nodes 4 and 7 on strand 1 if it is not empty.
vector<Alignment> sample_reads(const string& inserted) {
    bdsg::HashGraph graph;
    make_chain(graph);
    vector<Alignment> reads;
    for (size_t i = 0; i < 12; ++i) {
        reads.push_back(read_of(graph, "x" + std::to_string(i), PANEL[0]));
        reads.push_back(read_of(graph, "y" + std::to_string(i), PANEL[1], inserted));
    }
    return reads;
}

/// Return field `column` (from 0) of the tab-separated `record`.
string field(const string& record, size_t column) {
    stringstream fields(record);
    string value;
    for (size_t i = 0; i <= column; ++i) {
        getline(fields, value, '\t');
    }
    return value;
}

/// Return the record of `records` whose ID is `id` or starts with `id` and `_`, or "".
string record_of(const vector<string>& records, const string& id) {
    for (const string& record : records) {
        if (field(record, 2) == id || field(record, 2).rfind(id + "_", 0) == 0) {
            return record;
        }
    }
    return "";
}

}

TEST_CASE("A snarl whose reads on one strand carry 60 bases no walk spells gains them as an allele",
          "[read_consensus_step]") {
    const vector<Alignment> reads = sample_reads(NOVEL);

    SECTION("with the step on, the snarl is called with the consensus and marked") {
        const Called called = call_chain(reads, true);
        REQUIRE(called.committed.sites_changed == 1);
        REQUIRE(called.committed.sites_called == 1);
        REQUIRE(called.counts.candidate_strands == 1);
        REQUIRE(called.committed.runs_treated == 0);
        // Only the snarl with the 60 bases has its reads fetched again.
        REQUIRE(called.counts.tested == 1);
        REQUIRE(called.header.find("##INFO=<ID=CR,") != string::npos);
        const string record = record_of(called.records, ">4>7");
        REQUIRE(!record.empty());
        // The 60 bases replace the one base between the bounds on one strand.
        REQUIRE(field(record, 3) == "C");
        REQUIRE(field(record, 4) == NOVEL);
        const string genotype = field(record, 9).substr(0, 3);
        REQUIRE((genotype == "0|1" || genotype == "1|0"));
        REQUIRE((";" + field(record, 7) + ";").find(";CR;") != string::npos);
        // The strand with the 60 bases is the one that takes T at the first snarl.
        const string first = field(record_of(called.records, ">1>4"), 9).substr(0, 3);
        REQUIRE(first == genotype);
        // The other records are not marked.
        REQUIRE((";" + field(record_of(called.records, ">1>4"), 7) + ";").find(";CR;") == string::npos);
        REQUIRE((";" + field(record_of(called.records, ">7>10"), 7) + ";").find(";CR;") == string::npos);
    }

    SECTION("with the step off, the snarl has no such allele and no record is marked") {
        const Called called = call_chain(reads, false);
        REQUIRE(called.counts.sites == 0);
        REQUIRE(called.header.find("ID=CR") == string::npos);
        for (const string& record : called.records) {
            REQUIRE(record.find(NOVEL) == string::npos);
            REQUIRE((";" + field(record, 7) + ";").find(";CR;") == string::npos);
        }
    }

    SECTION("flat records spell the consensus and are marked") {
        const Called called = call_chain(reads, true, true);
        REQUIRE(called.committed.sites_called == 1);
        // The three snarls of the chain are one run of flat records, each named by the snarl
        // that holds its difference.
        string record;
        for (const string& line : called.records) {
            REQUIRE(field(line, 2).find("_") != string::npos);
            if (field(line, 4) == NOVEL) {
                record = line;
            }
        }
        REQUIRE(!record.empty());
        REQUIRE(field(record, 2).rfind(">4>7_", 0) == 0);
        REQUIRE((";" + field(record, 7) + ";").find(";CR;") != string::npos);
        REQUIRE((";" + field(record, 7) + ";").find(";FL;") != string::npos);
    }
}

TEST_CASE("Reads with more bases between the bounds than the scorer aligns are counted as left "
          "out of a consensus",
          "[read_consensus_step][limits]") {
    const vector<Alignment> reads = sample_reads(NOVEL);
    clear_limit_counts();
    scoring_max_bases = 30;
    const Called called = call_chain(reads, true);
    scoring_max_bases = 0;
    // The twelve reads of the strand with the 60 bases have more than 30 between the bounds.
    const LimitCount left_out = limit_count(Limit::consensus_read_bases);
    REQUIRE(left_out.times == 12);
    REQUIRE(left_out.largest == NOVEL.size());
    REQUIRE(left_out.limit == 30);
    REQUIRE(called.counts.long_reads.times == 12);
    REQUIRE(called.committed.sites_changed == 0);
}

TEST_CASE("The alignment budget of a consensus is checked against the alleles the site will have",
          "[read_consensus_step][limits]") {
    // At the snarl 4-7, strand 0 is called as the reference, so the site the consensus makes has
    // at most three alleles: the reference, what strand 1 is called as, and the consensus. Its
    // 24 spanning reads need at most 72 alignments, within 80, though four alleles would need 96.
    const vector<Alignment> reads = sample_reads(NOVEL);
    clear_limit_counts();
    scoring_max_alignments = 80;
    const Called called = call_chain(reads, true);
    scoring_max_alignments = 0;
    REQUIRE(called.counts.over_cap == 0);
    REQUIRE(limit_count(Limit::consensus_cap).times == 0);
    REQUIRE(called.committed.sites_changed == 1);
    REQUIRE(record_of(called.records, ">4>7").find(NOVEL) != string::npos);
}

TEST_CASE("A site whose reads and alleles need more alignments than the scorer makes is counted "
          "as left alone",
          "[read_consensus_step][limits]") {
    // The 24 spanning reads of the snarl 4-7 need at least 48 alignments against two alleles.
    const vector<Alignment> reads = sample_reads(NOVEL);
    clear_limit_counts();
    scoring_max_alignments = 40;
    const Called called = call_chain(reads, true);
    scoring_max_alignments = 0;
    REQUIRE(called.counts.over_cap > 0);
    // The sites left alone are reported as the step's own report counts them.
    REQUIRE(limit_count(Limit::consensus_cap).times == called.counts.over_cap);
    REQUIRE(called.committed.sites_changed == 0);
}

TEST_CASE("A snarl whose reads agree with what is called gains no allele",
          "[read_consensus_step]") {
    const vector<Alignment> reads = sample_reads("");
    const Called with_step = call_chain(reads, true);
    REQUIRE(with_step.counts.sites == 3);
    REQUIRE(with_step.counts.candidate_strands == 0);
    REQUIRE(with_step.committed.sites_changed == 0);
    REQUIRE(with_step.committed.sites_called == 0);
    // No read has 15 bases between the bounds of a snarl, and no called allele has, so no
    // snarl's reads are fetched again.
    REQUIRE(with_step.counts.tested == 0);
    // The records are those of a call without the step.
    REQUIRE(with_step.records == call_chain(reads, false).records);
}

namespace {

/// One unit of a tandem repeat. Its fourth base is the one that varies.
const string UNIT = "CTGATCAGGCTTAGCCATGA";
/// The bases of a unit after the one that varies, and those of the next unit before it.
const string REST = UNIT.substr(4) + UNIT.substr(0, 3);

/// Return `length` bases drawn with `random`.
string drawn(std::mt19937& random, size_t length) {
    string seq;
    for (size_t i = 0; i < length; ++i) {
        seq += "ACGT"[random() % 4];
    }
    return seq;
}

/// Build a chain of three snarls, 1-4, 4-7 and 7-10, each a choice of A or G, from the ten
/// node sequences that `flank`, `between` and the two bases give.
void make_three(bdsg::HashGraph& graph, const vector<string>& sequences) {
    for (size_t i = 0; i < sequences.size(); ++i) {
        graph.create_handle(sequences[i], (nid_t)i + 1);
    }
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
             {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
             {8, 10}, {9, 10}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
}

/// A graph of three units of a tandem repeat between two flanks. The base that varies in each
/// unit is a snarl, so the two nodes between the snarls are `REST`, 19 bases of the repeat.
void make_repeat(bdsg::HashGraph& graph) {
    std::mt19937 random(5);
    const string left = drawn(random, 40);
    const string right = drawn(random, 40);
    make_three(graph, {left + UNIT.substr(0, 3), "A", "G", REST, "A", "G", REST, "A", "G",
                       UNIT.substr(4) + right});
}

/// A graph of three snarls with bases of no repeat between them.
void make_unique(bdsg::HashGraph& graph) {
    std::mt19937 random(7);
    vector<string> sequences{drawn(random, 40), "A", "G", drawn(random, 19), "A", "G",
                             drawn(random, 19), "A", "G", drawn(random, 40)};
    make_three(graph, sequences);
}

/// The walks of the panel's four haplotypes: the first takes G at each snarl, the second A.
const vector<vector<nid_t>> THREE_PANEL{{1, 3, 4, 6, 7, 9, 10},
                                        {1, 2, 4, 5, 7, 8, 10},
                                        {1, 3, 4, 6, 7, 9, 10},
                                        {1, 2, 4, 5, 7, 9, 10}};

/// A read of the whole of `walk`, named `name`, with the bases `inserted` gives after the last
/// base of a node, a base that is not the node's at each of the offsets `changed` gives, and
/// the bases `inside` gives before the base at an offset of a node.
Alignment read_with(const HandleGraph& graph, const string& name, const vector<nid_t>& walk,
                    const map<nid_t, string>& inserted,
                    const map<nid_t, vector<size_t>>& changed = {},
                    const map<nid_t, pair<size_t, string>>& inside = {}) {
    Alignment aln;
    aln.set_name(name);
    string seq;
    for (nid_t n : walk) {
        const string node_seq = graph.get_sequence(graph.get_handle(n, false));
        Mapping* m = aln.mutable_path()->add_mapping();
        m->mutable_position()->set_node_id(n);
        const vector<size_t> offsets = changed.contains(n) ? changed.at(n) : vector<size_t>();
        size_t from = 0;
        auto match_to = [&](size_t to) {
            if (to > from) {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)(to - from));
                e->set_to_length((int32_t)(to - from));
                seq += node_seq.substr(from, to - from);
            }
            from = to;
        };
        if (inside.contains(n)) {
            match_to(inside.at(n).first);
            Edit* insertion = m->add_edit();
            insertion->set_to_length((int32_t)inside.at(n).second.size());
            insertion->set_sequence(inside.at(n).second);
            seq += inside.at(n).second;
        }
        for (size_t offset : offsets) {
            match_to(offset);
            Edit* e = m->add_edit();
            e->set_from_length(1);
            e->set_to_length(1);
            e->set_sequence(node_seq[offset] == 'A' ? "C" : "A");
            seq += e->sequence();
            from = offset + 1;
        }
        match_to(node_seq.size());
        if (inserted.contains(n)) {
            Edit* insertion = m->add_edit();
            insertion->set_to_length((int32_t)inserted.at(n).size());
            insertion->set_sequence(inserted.at(n));
            seq += inserted.at(n);
        }
    }
    aln.set_sequence(seq);
    aln.set_mapping_quality(60);
    return aln;
}

}

/// Return the sequence strand `strand` of the sample has, as the flat records of `records`
/// spell it: `reference`, with each record's allele for the strand in place of its REF.
string spelled_flat(const string& reference, const vector<string>& records, size_t strand) {
    string spelled;
    size_t copied = 0;
    for (const string& record : records) {
        vector<string> alleles{field(record, 3)};
        stringstream alts(field(record, 4));
        for (string alt; getline(alts, alt, ',');) {
            alleles.push_back(alt);
        }
        const string genotype = field(record, 9).substr(0, 3);
        REQUIRE(genotype[1] == '|');
        const size_t at = std::stoul(field(record, 1)) - 1;
        const string& allele = alleles.at((size_t)(genotype[2 * strand] - '0'));
        if (&allele == &alleles[0]) {
            continue;
        }
        REQUIRE(at >= copied);
        spelled += reference.substr(copied, at - copied) + allele;
        copied = at + alleles[0].size();
    }
    return spelled + reference.substr(copied);
}

TEST_CASE("A run of snarls in a tandem repeat gains an expansion its reads place in different "
          "snarls", "[read_consensus_step]") {
    // Include a fourth, clean flanking het SNV (10-13) so reads are phased from outside the
    // three-snarl repeat run (>1>10) rather than relying on the run judging itself.
    auto make_repeat_phased = [](bdsg::HashGraph& g) {
        make_repeat(g);
        g.create_handle("C", 11);
        g.create_handle("T", 12);
        std::mt19937 random(13);
        g.create_handle(drawn(random, 40), 13);
        g.create_edge(g.get_handle(10), g.get_handle(11));
        g.create_edge(g.get_handle(10), g.get_handle(12));
        g.create_edge(g.get_handle(11), g.get_handle(13));
        g.create_edge(g.get_handle(12), g.get_handle(13));
    };
    const vector<vector<nid_t>> panel_phased{
        {1, 3, 4, 6, 7, 9, 10, 11, 13},
        {1, 2, 4, 5, 7, 8, 10, 12, 13},
        {1, 3, 4, 6, 7, 9, 10, 11, 13},
        {1, 2, 4, 5, 7, 9, 10, 12, 13}};
    bdsg::HashGraph graph;
    make_repeat_phased(graph);
    // Strand 0 takes G at each snarl. Strand 1 takes A, and has three more units of the
    // repeat, which the mapper puts after node 1, node 4 or node 7: the read is the same.
    string expansion;
    for (size_t i = 0; i < 3; ++i) {
        expansion += "A" + REST;
    }
    vector<Alignment> reads;
    for (size_t i = 0; i < 12; ++i) {
        reads.push_back(read_with(graph, "x" + std::to_string(i), panel_phased[0], {}));
        reads.push_back(read_with(graph, "y" + std::to_string(i), panel_phased[1],
                                  {{(nid_t)(1 + 3 * (i % 3)), expansion}}));
    }
    REQUIRE(reads[1].sequence() == reads[3].sequence());
    REQUIRE(reads[1].sequence() == reads[5].sequence());
    ReadConsensusOptions options;
    options.enabled = true;

    SECTION("no snarl gains an allele on its own, and the run does") {
        const Called called = call_graph(make_repeat_phased, panel_phased, reads, options);
        // Each snarl has four reads of the strand with the expansion, and eight without, so
        // the consensus of its reads is what is called.
        REQUIRE(called.counts.candidate_strands == 0);
        // The run of the first two snarls is treated, and the third snarl then gives it the
        // reads whose expansion the mapper put there. The three become one site.
        REQUIRE(called.committed.runs_treated == 1);
        REQUIRE(called.committed.runs_merged == 1);
        REQUIRE(called.committed.sites_changed == 1);
        REQUIRE(called.committed.sites_called == 1);
        // The reference path takes the first haplotype's walk, as the first read does.
        REQUIRE(!record_of(called.records, ">1>10").empty());
        const string first = spelled_flat(reads[0].sequence(), called.records, 0);
        const string second = spelled_flat(reads[0].sequence(), called.records, 1);
        REQUIRE((first == reads[1].sequence() || second == reads[1].sequence()));
        REQUIRE((first == reads[0].sequence() || second == reads[0].sequence()));
    }
    SECTION("a run that needs more alignments than the scorer makes is not treated, and counted") {
        scoring_max_alignments = 24;
        const Called called = call_graph(make_repeat_phased, panel_phased, reads, options);
        scoring_max_alignments = 0;
        REQUIRE(called.committed.runs_treated == 0);
        REQUIRE(called.counts.runs_over_cap == 1);
        REQUIRE(called.counts.over_cap == 0);
    }
}

/// Require that `called` made one site of the first two snarls of the three-snarl chain, and
/// that its records spell the sequences of the reads `plain`, which takes the reference path,
/// and `changed`, one on each strand. With `flatten`, the call was made with flat records.
void require_first_two_merged(const Called& called, const Alignment& plain,
                              const Alignment& changed, bool flatten = false) {
    REQUIRE(called.committed.runs_treated == 1);
    REQUIRE(called.committed.runs_merged == 1);
    // The second snarl is removed, and the one site takes the place of the first.
    REQUIRE(called.committed.sites_changed == 1);
    REQUIRE(called.committed.sites_called == 1);
    REQUIRE(record_of(called.records, ">1>4").empty());
    REQUIRE(record_of(called.records, ">4>7").empty());
    // With flat records, the one site and the third snarl are one run, whose records are named
    // by the site that holds each difference.
    const string merged = record_of(called.records, ">1>7");
    REQUIRE(!merged.empty());
    REQUIRE((";" + field(merged, 7) + ";").find(";CR;") != string::npos);
    REQUIRE(((";" + field(merged, 7) + ";").find(";FL;") != string::npos) == flatten);
    REQUIRE(!record_of(called.records, ">7>10").empty());
    const string first = spelled_flat(plain.sequence(), called.records, 0);
    const string second = spelled_flat(plain.sequence(), called.records, 1);
    REQUIRE((first == changed.sequence() || second == changed.sequence()));
    REQUIRE((first == plain.sequence() || second == plain.sequence()));
}

TEST_CASE("A run whose consensus changes the node between two snarls becomes one site",
          "[read_consensus_step]") {
    bdsg::HashGraph graph;
    make_unique(graph);
    // Strand 1 has ten more bases in each of the first two snarls, and two bases of node 4,
    // which is between them, changed.
    vector<Alignment> reads;
    for (size_t i = 0; i < 12; ++i) {
        reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
        reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1],
                                  {{1, "TTGACCATGC"}, {4, "GGATCTTACA"}}, {{4, {6, 12}}}));
    }
    ReadConsensusOptions options;
    options.enabled = true;
    // The reference path takes the first haplotype's walk.
    for (const bool flatten : {false, true}) {
        const Called called = call_graph(make_unique, THREE_PANEL, reads, options, flatten);
        // Each of the two snarls has reads that no allele explains, and the run of the two is
        // treated before either, so neither is tested on its own.
        REQUIRE(called.counts.tested == 0);
        require_first_two_merged(called, reads[0], reads[1], flatten);
    }
}

TEST_CASE("A run whose reads have bases inside the node between two snarls becomes one site",
          "[read_consensus_step]") {
    const string novel = "TTGACCATGCGGATCTTACATTGACC";
    ReadConsensusOptions options;
    options.enabled = true;

    SECTION("across a node of few bases") {
        bdsg::HashGraph graph;
        make_unique(graph);
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
            reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1], {}, {},
                                      {{4, {9, novel}}}));
        }
        const Called called = call_graph(make_unique, THREE_PANEL, reads, options);
        // No read has a base more between the bounds of any snarl.
        REQUIRE(called.counts.tested == 0);
        require_first_two_merged(called, reads[0], reads[1]);
    }

    SECTION("across a node of 80 bases") {
        // The node between the first two snarls has 80 bases.
        auto make_long = [](bdsg::HashGraph& graph) {
            std::mt19937 random(11);
            vector<string> sequences{drawn(random, 40), "A", "G", drawn(random, 80), "A", "G",
                                     drawn(random, 19), "A", "G", drawn(random, 40)};
            make_three(graph, sequences);
        };
        bdsg::HashGraph graph;
        make_long(graph);
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
            reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1], {}, {},
                                      {{4, {37, novel}}}));
        }
        const Called called = call_graph(make_long, THREE_PANEL, reads, options);
        require_first_two_merged(called, reads[0], reads[1]);
    }
}

TEST_CASE("A snarl is tested where its reads' losses, each at most one read's say, reach the "
          "least gain", "[read_consensus_step]") {
    bdsg::HashGraph graph;
    make_chain(graph);
    // Strand 1 reads a base at node 6 that no allele has. That costs each such read a
    // mismatch, less than the least gain, but more than one read's say.
    auto reads_with = [&](size_t changed) {
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), PANEL[0], {}));
            reads.push_back(read_with(graph, "y" + std::to_string(i), PANEL[1], {},
                                      i < changed ? map<nid_t, vector<size_t>>{{6, {0}}}
                                                  : map<nid_t, vector<size_t>>{}));
        }
        return reads;
    };
    ReadConsensusOptions options;
    options.enabled = true;

    SECTION("twelve such reads reach the least gain, so the snarl is tested") {
        const Called called = call_graph(make_chain, PANEL, reads_with(12), options);
        REQUIRE(called.counts.tested == 1);
        REQUIRE(called.counts.candidate_strands == 1);
    }

    SECTION("two such reads do not reach it, so no snarl is tested") {
        const Called called = call_graph(make_chain, PANEL, reads_with(2), options);
        REQUIRE(called.counts.tested == 0);
    }
}

TEST_CASE("Run seeding uses two-pass run_min_gain then min_gain", "[read_consensus_step]") {
    bdsg::HashGraph graph;
    make_unique(graph);

    SECTION("effective_run_min_gain is floored at min_gain") {
        ReadConsensusOptions options;
        options.min_gain = 12.0;
        options.run_min_gain = 9.0;
        REQUIRE(options.effective_run_min_gain() == 12.0);
    }

    SECTION("primary run at run_min_gain is protected from a weaker flanking snarl") {
        // Include a fourth, clean flanking het SNV (10-13) so the merged three-snarl run (>1>10)
        // is phased from outside the run rather than relying on the run judging itself.
        auto make_unique_phased = [](bdsg::HashGraph& g) {
            make_unique(g);
            g.create_handle("C", 11);
            g.create_handle("T", 12);
            std::mt19937 random(17);
            g.create_handle(drawn(random, 40), 13);
            g.create_edge(g.get_handle(10), g.get_handle(11));
            g.create_edge(g.get_handle(10), g.get_handle(12));
            g.create_edge(g.get_handle(11), g.get_handle(13));
            g.create_edge(g.get_handle(12), g.get_handle(13));
        };
        const vector<vector<nid_t>> panel_phased{
            {1, 3, 4, 6, 7, 9, 10, 11, 13},
            {1, 2, 4, 5, 7, 8, 10, 12, 13},
            {1, 3, 4, 6, 7, 9, 10, 11, 13},
            {1, 2, 4, 5, 7, 9, 10, 12, 13}};
        bdsg::HashGraph phased_graph;
        make_unique_phased(phased_graph);
        // Twelve strand-1 reads have 10-bp insertions in snarls 1 and 2 (~47 nats each). Only two
        // of them also have a 6-bp insertion in snarl 3 (~7.8 nats, between 5.0 and 9.0).
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(phased_graph, "x" + std::to_string(i), panel_phased[0], {}));
            map<nid_t, string> ins{{1, "TTGACCATGC"}, {4, "GGATCTTACA"}};
            if (i < 2) {
                ins[7] = "ACGTAC";
            }
            reads.push_back(read_with(phased_graph, "y" + std::to_string(i), panel_phased[1], ins));
        }

        ReadConsensusOptions protected_opts;
        protected_opts.enabled = true;
        protected_opts.min_gain = 5.0;
        protected_opts.run_min_gain = 9.0;
        const Called protected_call =
            call_graph(make_unique_phased, panel_phased, reads, protected_opts);
        REQUIRE(protected_call.committed.runs_merged == 1);
        REQUIRE(!record_of(protected_call.records, ">1>7").empty());
        REQUIRE(record_of(protected_call.records, ">1>10").empty());
        REQUIRE(protected_call.counts.tested == 1);

        ReadConsensusOptions single_pass;
        single_pass.enabled = true;
        single_pass.min_gain = 5.0;
        single_pass.run_min_gain = 5.0;
        const Called merged_all =
            call_graph(make_unique_phased, panel_phased, reads, single_pass);
        REQUIRE(!record_of(merged_all.records, ">1>10").empty());
        REQUIRE(merged_all.counts.tested == 0);
    }

    SECTION("pass 2 recovers runs among unclaimed snarls at min_gain") {
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
            reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1],
                                      {{1, "TTGACCATGC"}, {4, "GGATCTTACA"}}));
        }
        ReadConsensusOptions options;
        options.enabled = true;
        options.min_gain = 5.0;
        options.run_min_gain = 100.0;
        const Called called = call_graph(make_unique, THREE_PANEL, reads, options);
        REQUIRE(called.counts.tested == 0);
        require_first_two_merged(called, reads[0], reads[1]);
    }

    SECTION("pass 2 uses span_rank gaps when run_span_rank is higher") {
        // Two strand-1 reads carry a boundary gap inside node 4 (between snarls 1 and 2).
        // With min_mismap_prob = 0.02 (clamp ~= 3.91 nats), span_rank = ceil(5/3.91) = 2 sees the
        // gap while run_span_rank = ceil(9/3.91) = 3 does not; Pass 2 still merges snarls 1 and 2.
        const string novel = "TTGACCATGCGGATCTTACATTGACC";
        vector<Alignment> reads;
        for (size_t i = 0; i < 3; ++i) {
            reads.push_back(read_with(graph, "x" + std::to_string(i), THREE_PANEL[0], {}));
        }
        for (size_t i = 0; i < 2; ++i) {
            reads.push_back(read_with(graph, "y" + std::to_string(i), THREE_PANEL[1], {}, {},
                                      {{4, {9, novel}}}));
        }
        ReadConsensusOptions options;
        options.enabled = true;
        options.min_gain = 5.0;
        options.run_min_gain = 9.0;
        options.consensus.min_reads = 2;
        const Called called = call_graph(make_unique, THREE_PANEL, reads, options);
        REQUIRE(called.counts.tested == 0);
        REQUIRE(called.committed.runs_treated == 1);
        REQUIRE(called.committed.runs_merged == 1);
        REQUIRE(called.committed.sites_changed == 1);
        REQUIRE(record_of(called.records, ">1>4").empty());
        REQUIRE(record_of(called.records, ">4>7").empty());
        REQUIRE(!record_of(called.records, ">1>7").empty());
    }
}


namespace {

/// The bases a strand of the sample has after node 2's A, which no walk spells.
string inserted_bases() {
    std::mt19937 random(5);
    string bases;
    for (size_t i = 0; i < 200; ++i) {
        bases += "ACGT"[random() % 4];
    }
    return bases;
}

/// A stand-in hifiasm on PATH, a script that writes `contig` as a haplotype contig and as a
/// primary one. It is taken off PATH when the guard goes, however the test ends.
struct HifiasmOnPath {
    string directory = temp_file::create_directory();
    string path = getenv("PATH") != nullptr ? getenv("PATH") : "";

    explicit HifiasmOnPath(const string& contig) {
        {
            ofstream script(directory + "/hifiasm");
            script << "#!/bin/sh\nprintf 'S\\tctg1\\t%s\\n' '" << contig
                   << "' > asm.bp.hap1.p_ctg.gfa\ncp asm.bp.hap1.p_ctg.gfa asm.bp.p_ctg.gfa\n";
        }
        chmod((directory + "/hifiasm").c_str(), 0755);
        setenv("PATH", (directory + ":" + path).c_str(), 1);
    }
    HifiasmOnPath(const HifiasmOnPath&) = delete;
    HifiasmOnPath& operator=(const HifiasmOnPath&) = delete;
    ~HifiasmOnPath() {
        setenv("PATH", path.c_str(), 1);
        temp_file::remove(directory);
    }
};

/// Two flanks of 1,500 bases around a snarl 1-4 whose middle is node 2's A or node 3's T.
void make_long(bdsg::HashGraph& graph) {
    std::mt19937 random(23);
    string flanks[2];
    for (string& flank : flanks) {
        for (size_t i = 0; i < 1500; ++i) {
            flank += "ACGT"[random() % 4];
        }
    }
    graph.create_handle(flanks[0], 1);
    graph.create_handle("A", 2);
    graph.create_handle("T", 3);
    graph.create_handle(flanks[1], 4);
    for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{{1, 2}, {1, 3}, {2, 4}, {3, 4}}) {
        graph.create_edge(graph.get_handle(from), graph.get_handle(to));
    }
}

/// Reads of `make_long`'s chain that each end in `inserted`, which follows node 2's A: half come
/// from the left flank, `flank0`, and half go on to the right one, `flank1`. None spans the snarl,
/// so read consensus cannot take it.
vector<Alignment> reads_ending_in(const string& flank0, const string& flank1,
                                  const string& inserted) {
    vector<Alignment> reads;
    for (size_t i = 0; i < 6; ++i) {
        for (const bool left : {true, false}) {
            Alignment aln;
            aln.set_name((left ? "l" : "r") + std::to_string(i));
            const size_t bases = 1300 + 20 * i;
            auto add_mapping = [&](nid_t id, size_t offset) {
                Mapping* mapping = aln.mutable_path()->add_mapping();
                mapping->mutable_position()->set_node_id(id);
                mapping->mutable_position()->set_offset((int64_t)offset);
                return mapping;
            };
            auto insert = [&](Mapping* mapping) {
                Edit* edit = mapping->add_edit();
                edit->set_to_length((int32_t)inserted.size());
                edit->set_sequence(inserted);
            };
            auto match = [&](Mapping* mapping, size_t length) {
                Edit* edit = mapping->add_edit();
                edit->set_from_length((int32_t)length);
                edit->set_to_length((int32_t)length);
            };
            if (left) {
                match(add_mapping(1, flank0.size() - bases), bases);
                Mapping* middle = add_mapping(2, 0);
                match(middle, 1);
                insert(middle);
                aln.set_sequence(flank0.substr(flank0.size() - bases) + "A" + inserted);
            } else {
                Mapping* middle = add_mapping(4, 0);
                insert(middle);
                match(middle, bases);
                aln.set_sequence(inserted + flank1.substr(0, bases));
            }
            aln.set_quality(string(aln.sequence().size(), (char)30));
            aln.set_mapping_quality(60);
            reads.push_back(aln);
        }
    }
    return reads;
}

/// An assembler, given in the options in place of hifiasm, that makes one contig: as the one
/// haplotype contig, or as the primary one of a strand's reads. It keeps the genome size its
/// latest run was given.
struct OneContigAssembler : ReadAssembler {
    string contig;
    mutable std::atomic<size_t> runs{0};
    mutable std::atomic<size_t> genome_size{0};
    optional<string> missing() const override {
        return std::nullopt;
    }
    Contigs assemble(const string&, const string&, int, bool haplotypes, size_t size,
                     const std::atomic<bool>*) const override {
        ++runs;
        genome_size = size;
        Contigs made;
        (haplotypes ? made.haplotypes[0] : made.primary).emplace_back("ctg1", contig);
        return made;
    }
};

}

TEST_CASE("A snarl the reads of a strand assemble to an insertion is filed with that allele",
          "[read_consensus_step][assembly_proposer]") {
    // hifiasm is a script on PATH that writes one contig, the flanks with the insertion, as a
    // haplotype contig and as a primary one. The strands' bases are alike, so the scaffolder
    // gives it to one of them.
    bdsg::HashGraph graph;
    make_long(graph);
    const string flank0 = graph.get_sequence(graph.get_handle(1));
    const string flank1 = graph.get_sequence(graph.get_handle(4));
    const string inserted = inserted_bases();
    const HifiasmOnPath hifiasm(flank0 + "A" + inserted + flank1);
    // Every read ends in the insertion, so none spans the snarl and read consensus cannot take
    // it.
    const vector<Alignment> reads = reads_ending_in(flank0, flank1, inserted);
    // The same assembly made by an assembler given in the options, in place of hifiasm.
    auto given = make_shared<OneContigAssembler>();
    given->contig = flank0 + "A" + inserted + flank1;
    ReadConsensusOptions options;
    for (const bool use_given : {false, true})
    for (const bool per_strand : {false, true}) {
        const Called called = call_graph(make_long, {{1, 2, 4}, {1, 3, 4}, {1, 2, 4}, {1, 3, 4}},
                                         reads, options, false, true, per_strand,
                                         use_given ? given : nullptr);
        CAPTURE(use_given, per_strand, called.report);
        REQUIRE(called.committed.assembled_filed == 1);
        const string record = record_of(called.records, ">1>4");
        REQUIRE(!record.empty());
        // The ALT is the insertion, written at its leftmost place.
        REQUIRE(field(record, 4).size() == field(record, 3).size() + inserted.size());
        REQUIRE((";" + field(record, 7) + ";").find(";AS;") != string::npos);
        // The site is in no phase set, so its strands' reads cannot be told apart, and per-strand
        // assembly falls back to assembling them together.
        REQUIRE((called.report.find("strands not separable, assembled together") != string::npos)
                == per_strand);
    }
    REQUIRE(given->runs > 0);
}

TEST_CASE("An assembly of both copies' reads is given a genome size from the sample's coverage",
          "[read_consensus_step][assembly_proposer]") {
    bdsg::HashGraph graph;
    make_long(graph);
    const string flank0 = graph.get_sequence(graph.get_handle(1));
    const string flank1 = graph.get_sequence(graph.get_handle(4));
    const string inserted = inserted_bases();
    const vector<Alignment> reads = reads_ending_in(flank0, flank1, inserted);
    // Every read is in the one assembly.
    size_t bases = 0;
    for (const Alignment& read : reads) {
        bases += read.sequence().size();
    }
    auto assembler = make_shared<OneContigAssembler>();
    assembler->contig = flank0 + "A" + inserted + flank1;
    // Call with a coverage of `coverage`, where a read depth is taken as the coverage from
    // `min_sites` sites or more, and return the genome size the assembler is given and the
    // proposer's report.
    auto call = [&](optional<double> coverage, size_t min_sites) {
        const size_t runs_before = assembler->runs;
        assembler->genome_size = std::numeric_limits<size_t>::max();
        const Called called = call_graph(
            make_long, {{1, 2, 4}, {1, 3, 4}, {1, 2, 4}, {1, 3, 4}}, reads, ReadConsensusOptions(),
            false, true, false, assembler, [coverage, min_sites](AssemblyOptions& assembly) {
                assembly.coverage = coverage;
                assembly.min_depth_sites = min_sites;
                assembly.report = true;
            });
        REQUIRE(assembler->runs > runs_before);
        return make_pair(assembler->genome_size.load(), called.report);
    };
    const size_t min_sites = AssemblyOptions().min_depth_sites;

    SECTION("a coverage of 0 gives none") {
        // From 1 site or more the call's read depth would give one, so none comes from the 0.
        REQUIRE(call(0.0, 1).first == 0);
    }
    SECTION("a given coverage gives the read bases over it") {
        REQUIRE(call(2.0, min_sites).first == assembly_genome_size(bases, 2.0, 2));
    }
    SECTION("with no coverage given, the read depth of the call's sites gives one where it is "
            "measured at enough sites and none where too few") {
        const auto [size, report] = call(std::nullopt, 1);
        CAPTURE(report);
        std::smatch median;
        REQUIRE(std::regex_search(report, median,
                                  std::regex("median read depth \\(DP\\) of \\d+ top-level sites? "
                                             "called at two copies is ([0-9.]+)x, taken as the "
                                             "base coverage")));
        REQUIRE(size == assembly_genome_size(bases, std::stod(median[1]), 2));
        // The chain has far fewer sites than the proposer's own floor.
        const auto [none, too_few] = call(std::nullopt, min_sites);
        CAPTURE(too_few);
        REQUIRE(none == 0);
        REQUIRE(too_few.find("it is taken as the base coverage only from "
                             + std::to_string(min_sites) + " sites or more")
                != string::npos);
    }
}

TEST_CASE("Two snarls the reads assemble to insertions are a unit proposed across its run",
          "[read_consensus_step][assembly_proposer]") {
    // Three snarls in a chain, 1-4, 4-7 and 7-10, each a choice of two single bases, with long
    // nodes between them. The sample has 200 bases after node 2's A and 200 after node 8's A.
    auto make_three = [](bdsg::HashGraph& graph) {
        std::mt19937 random(29);
        auto bases = [&](size_t length) {
            string seq;
            for (size_t i = 0; i < length; ++i) {
                seq += "ACGT"[random() % 4];
            }
            return seq;
        };
        const vector<string> sequences{bases(1500), "A", "T", bases(800), "C", "G", bases(800),
                                       "A", "T", bases(1500)};
        for (size_t i = 0; i < sequences.size(); ++i) {
            graph.create_handle(sequences[i], (nid_t)i + 1);
        }
        for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
                 {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
                 {8, 10}, {9, 10}}) {
            graph.create_edge(graph.get_handle(from), graph.get_handle(to));
        }
    };
    bdsg::HashGraph graph;
    make_three(graph);
    auto node = [&](nid_t id) { return graph.get_sequence(graph.get_handle(id)); };
    const string first = inserted_bases();
    string second;
    {
        std::mt19937 random(7);
        for (size_t i = 0; i < 200; ++i) {
            second += "ACGT"[random() % 4];
        }
    }
    // Every read ends in an insertion, so none spans either outer snarl: some come from the left
    // flank, some go from the first insertion to the second, across the middle snarl, and some
    // go on from the second to the right flank.
    vector<Alignment> reads;
    for (size_t i = 0; i < 6; ++i) {
        const size_t bases = 1300 + 20 * i;
        Alignment left;
        Alignment middle;
        Alignment right;
        auto add_mapping = [](Alignment& aln, nid_t id, size_t offset) {
            Mapping* mapping = aln.mutable_path()->add_mapping();
            mapping->mutable_position()->set_node_id(id);
            mapping->mutable_position()->set_offset((int64_t)offset);
            return mapping;
        };
        auto insert = [](Mapping* mapping, const string& inserted) {
            Edit* edit = mapping->add_edit();
            edit->set_to_length((int32_t)inserted.size());
            edit->set_sequence(inserted);
        };
        auto match = [](Mapping* mapping, size_t length) {
            Edit* edit = mapping->add_edit();
            edit->set_from_length((int32_t)length);
            edit->set_to_length((int32_t)length);
        };
        left.set_name("l" + std::to_string(i));
        match(add_mapping(left, 1, node(1).size() - bases), bases);
        Mapping* into = add_mapping(left, 2, 0);
        match(into, 1);
        insert(into, first);
        left.set_sequence(node(1).substr(node(1).size() - bases) + "A" + first);
        middle.set_name("m" + std::to_string(i));
        Mapping* from = add_mapping(middle, 4, 0);
        insert(from, first);
        match(from, node(4).size());
        match(add_mapping(middle, 5, 0), 1);
        match(add_mapping(middle, 7, 0), node(7).size());
        Mapping* to = add_mapping(middle, 8, 0);
        match(to, 1);
        insert(to, second);
        middle.set_sequence(first + node(4) + "C" + node(7) + "A" + second);
        right.set_name("r" + std::to_string(i));
        Mapping* out = add_mapping(right, 10, 0);
        insert(out, second);
        match(out, bases);
        right.set_sequence(second + node(10).substr(0, bases));
        for (Alignment* aln : {&left, &middle, &right}) {
            aln->set_quality(string(aln->sequence().size(), (char)30));
            aln->set_mapping_quality(60);
            reads.push_back(*aln);
        }
    }
    ReadConsensusOptions options;
    auto call = [&](shared_ptr<const ReadAssembler> assembler = nullptr,
                    const function<void(AssemblyOptions&)>& set_assembly = nullptr) {
        return call_graph(make_three, {{1, 2, 4, 5, 7, 8, 10}, {1, 3, 4, 6, 7, 9, 10},
                                       {1, 2, 4, 5, 7, 8, 10}, {1, 3, 4, 6, 7, 9, 10}},
                          reads, options, false, true, false, assembler, set_assembly);
    };
    SECTION("The sample's read depth is measured at all its top-level snarls, not only those "
            "selected for assembly") {
        // The proposer selects the two snarls with an insertion, not the middle one. A read depth
        // taken from 3 sites or more gives a genome size only where the middle snarl counts too.
        auto assembler = make_shared<OneContigAssembler>();
        assembler->contig = node(1) + "A" + first + node(4) + "C" + node(7) + "A" + second
                            + node(10);
        for (const size_t min_sites : {3, 4}) {
            assembler->genome_size = std::numeric_limits<size_t>::max();
            const Called called = call(assembler, [min_sites](AssemblyOptions& assembly) {
                assembly.min_depth_sites = min_sites;
                assembly.report = true;
            });
            CAPTURE(min_sites, called.report);
            REQUIRE(called.report.find("median read depth (DP) of 3 top-level sites")
                    != string::npos);
            REQUIRE((assembler->genome_size > 0) == (min_sites == 3));
        }
    }
    SECTION("A contig across both insertions makes them one site with the snarl between them") {
        const HifiasmOnPath hifiasm(node(1) + "A" + first + node(4) + "C" + node(7) + "A" + second
                                    + node(10));
        const Called called = call();
        CAPTURE(called.report);
        REQUIRE(called.committed.assembled_filed == 1);
        REQUIRE(called.report.find("1 units of several snarls, 1 made one site across their run, "
                                   "holding 3 top-level snarls, 1 of them unselected snarls between selected ones")
                != string::npos);
        // The one site runs from the first snarl's start bound to the last one's end bound, and an
        // ALT has both insertions.
        const string record = record_of(called.records, ">1>10");
        REQUIRE(!record.empty());
        stringstream alts(field(record, 4));
        bool both = false;
        for (string alt; getline(alts, alt, ',');) {
            both = both || alt.size() == field(record, 3).size() + first.size() + second.size();
        }
        REQUIRE(both);
        REQUIRE((";" + field(record, 7) + ";").find(";AS;") != string::npos);
        for (const string id : {">1>4", ">4>7", ">7>10"}) {
            REQUIRE(record_of(called.records, id).empty());
        }
    }
    SECTION("A run that keeps no allele is proposed snarl by snarl, its strands counted once") {
        // The one contig spells the strands' called bases, so neither the run nor a snarl keeps
        // an allele.
        const HifiasmOnPath hifiasm(node(1) + "A" + node(4) + "C" + node(7) + "A" + node(10));
        const Called called = call();
        CAPTURE(called.report);
        REQUIRE(called.report.find("1 units of several snarls, 0 made one site across their run")
                != string::npos);
        REQUIRE(called.report.find("1 no allele kept, 0 not made") != string::npos);
        // Each strand of the two selected snarls is placed or refused once, and the run's strands
        // are not counted as well.
        std::smatch counts;
        REQUIRE(std::regex_search(
            called.report, counts,
            std::regex("(\\d+) selected, .* (\\d+) site strands placed, (\\d+) kept, \\d+ "
                       "dropped [^,]*, [^,]*, (\\d+) refused")));
        REQUIRE(counts[1] == "2");
        REQUIRE(std::stoul(counts[2]) + std::stoul(counts[4]) == 4);
        REQUIRE(counts[3] == "0");
        REQUIRE(called.committed.assembled_filed == 0);
        REQUIRE(record_of(called.records, ">1>10").empty());
    }
}

TEST_CASE("Stage 2C widened repeat tails, pure-repeat chaining, and keep_hp guard",
          "[read_consensus_step]") {
    if (!have_plegma()) {
        return;
    }

    SECTION("widened SiteRun absorbs edits in linear repeat tail into merged VCF site") {
        // Linear repeat chain after the bubble:
        //   1 (anchor) -> 2/3 (A / G) -> 4 (A) -> 5 (AAAAAA) -> 6 (AAAAAAAACGTACGT...)
        // Strand 0 matches the graph (1+7 = 8 A's after the bubble? Wait: 4="A", 5="A*6", 6="A*8...")
        // Strand 1 deletes 3 A's inside node 5 (pure linear repeat tail outside snarl >1>4!).
        auto make_tail_graph = [](bdsg::HashGraph& g) {
            g.create_handle("CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATGC", 1);
            g.create_handle("T", 2);
            g.create_handle("C", 3);
            g.create_handle("A", 4);
            g.create_handle("AAAAAAAA", 5);
            g.create_handle("AAAAAAACGTACGTTAGCGATCGATGCTAGCATCGATCGA", 6);
            g.create_edge(g.get_handle(1), g.get_handle(2));
            g.create_edge(g.get_handle(1), g.get_handle(3));
            g.create_edge(g.get_handle(2), g.get_handle(4));
            g.create_edge(g.get_handle(3), g.get_handle(4));
            g.create_edge(g.get_handle(4), g.get_handle(5));
            g.create_edge(g.get_handle(5), g.get_handle(6));
        };
        bdsg::HashGraph g;
        make_tail_graph(g);
        const vector<vector<nid_t>> panel{{1, 2, 4, 5, 6}, {1, 3, 4, 5, 6}};
        vector<Alignment> reads;
        for (size_t i = 0; i < 10; ++i) {
            reads.push_back(read_of(g, "h0_" + std::to_string(i), panel[0]));
            Alignment aln;
            aln.set_name("h1_" + std::to_string(i));
            string seq;
            for (nid_t n : panel[1]) {
                const string ns = g.get_sequence(g.get_handle(n));
                Mapping* m = aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                if (n == 5) {
                    // Delete 3 A's inside node 5 (outside snarl >1>4).
                    Edit* e1 = m->add_edit();
                    e1->set_from_length(5);
                    e1->set_to_length(5);
                    Edit* e2 = m->add_edit();
                    e2->set_from_length(3);
                    e2->set_to_length(0);
                    seq += ns.substr(0, 5);
                } else {
                    Edit* e = m->add_edit();
                    e->set_from_length((int32_t)ns.size());
                    e->set_to_length((int32_t)ns.size());
                    seq += ns;
                }
            }
            aln.set_sequence(seq);
            aln.set_mapping_quality(60);
            reads.push_back(aln);
        }
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = false;
        opts.consensus.homopolymer_min_run = 0;
        const Called called = call_graph(make_tail_graph, panel, reads, opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.counts.deep_tail_edits == 0);
        // The widened site should replace >1>4 with >1>6 and carry the -3 A deletion allele.
        const string rec = record_of(called.records, ">1>6");
        REQUIRE(!rec.empty());
        REQUIRE(record_of(called.records, ">1>4").empty());
        REQUIRE(field(rec, 3).size() > 3);
        const string alts = field(rec, 4);
        bool has_del3 = false;
        stringstream ss(alts);
        for (string alt; getline(ss, alt, ',');) {
            if (alt.size() + 3 == field(rec, 3).size()) {
                has_del3 = true;
            }
        }
        REQUIRE(has_del3);
    }

    SECTION("pure-repeat junction chains two phased bubbles in HiFi plegma mode") {
        auto make_rep_junc = [](bdsg::HashGraph& g) {
            g.create_handle("CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATGC", 1);
            g.create_handle("C", 2);
            g.create_handle("G", 3);
            g.create_handle("AAAAAAAAAA", 4);
            g.create_handle("T", 5);
            g.create_handle("G", 6);
            g.create_handle("TACGTTAGCGATCGATGCTAGCATCGATCGATCGATGCAT", 7);
            for (const auto& [u, v] : vector<pair<nid_t, nid_t>>{
                     {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}}) {
                g.create_edge(g.get_handle(u), g.get_handle(v));
            }
        };
        bdsg::HashGraph g;
        make_rep_junc(g);
        const vector<vector<nid_t>> panel{{1, 2, 4, 5, 7}, {1, 3, 4, 6, 7}};
        vector<Alignment> reads;
        for (size_t i = 0; i < 10; ++i) {
            reads.push_back(read_of(g, "r0_" + std::to_string(i), panel[0]));
            Alignment aln;
            aln.set_name("r1_" + std::to_string(i));
            string seq;
            for (nid_t n : panel[1]) {
                const string ns = g.get_sequence(g.get_handle(n));
                Mapping* m = aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                if (n == 4) {
                    // Delete 4 A's inside the pure-repeat junction node 4.
                    Edit* e1 = m->add_edit();
                    e1->set_from_length(6);
                    e1->set_to_length(6);
                    Edit* e2 = m->add_edit();
                    e2->set_from_length(4);
                    e2->set_to_length(0);
                    seq += ns.substr(0, 6);
                } else {
                    Edit* e = m->add_edit();
                    e->set_from_length((int32_t)ns.size());
                    e->set_to_length((int32_t)ns.size());
                    seq += ns;
                }
            }
            aln.set_sequence(seq);
            aln.set_mapping_quality(60);
            reads.push_back(aln);
        }
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = false;
        opts.consensus.homopolymer_min_run = 0;
        const Called called = call_graph(make_rep_junc, panel, reads, opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.committed.runs_merged == 1);
        REQUIRE(!record_of(called.records, ">1>7").empty());
    }

    SECTION("diploid plegma respects keep_homopolymer_lengths when enabled") {
        auto make_hp_bubble = [](bdsg::HashGraph& g) {
            g.create_handle("CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATGC", 1);
            g.create_handle("GCAAAAAAAAAAAATC", 2);
            g.create_handle("GTAAAAAAAAAAAATC", 3);
            g.create_handle("TACGTTAGCGATCGATGCTAGCATCGATCGATCGATGCAT", 4);
            for (const auto& [u, v] : vector<pair<nid_t, nid_t>>{{1, 2}, {1, 3}, {2, 4}, {3, 4}}) {
                g.create_edge(g.get_handle(u), g.get_handle(v));
            }
        };
        bdsg::HashGraph g;
        make_hp_bubble(g);
        const vector<vector<nid_t>> panel{{1, 2, 4}, {1, 3, 4}};
        vector<Alignment> reads;
        for (size_t i = 0; i < 10; ++i) {
            reads.push_back(read_of(g, "a_" + std::to_string(i), panel[0]));
            // Strand 1 reads differ only by shrinking A*12 -> A*10 inside node 3.
            Alignment aln;
            aln.set_name("b_" + std::to_string(i));
            string seq;
            for (nid_t n : panel[1]) {
                const string ns = g.get_sequence(g.get_handle(n));
                Mapping* m = aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                if (n == 3) {
                    Edit* e1 = m->add_edit();
                    e1->set_from_length(12);
                    e1->set_to_length(12);
                    Edit* e2 = m->add_edit();
                    e2->set_from_length(2);
                    e2->set_to_length(0);
                    Edit* e3 = m->add_edit();
                    e3->set_from_length(2);
                    e3->set_to_length(2);
                    seq += ns.substr(0, 12) + ns.substr(14);
                } else {
                    Edit* e = m->add_edit();
                    e->set_from_length((int32_t)ns.size());
                    e->set_to_length((int32_t)ns.size());
                    seq += ns;
                }
            }
            aln.set_sequence(seq);
            aln.set_mapping_quality(60);
            reads.push_back(aln);
        }
        ReadConsensusOptions keep_opts;
        keep_opts.enabled = true;
        keep_opts.consensus.method = ConsensusMethod::plegma;
        keep_opts.consensus.keep_homopolymer_lengths = true;
        keep_opts.consensus.homopolymer_min_run = 9;
        const Called kept = call_graph(make_hp_bubble, panel, reads, keep_opts);
        CAPTURE(kept.report, kept.records);
        REQUIRE(kept.counts.candidate_strands == 0);
        REQUIRE(kept.committed.sites_called == 0);
    }

    SECTION("compound low-complexity tandem junction chains two phased bubbles in HiFi plegma mode") {
        auto make_comp_junc = [](bdsg::HashGraph& g) {
            g.create_handle("CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATGC", 1);
            g.create_handle("C", 2);
            g.create_handle("G", 3);
            g.create_handle("CCCTCCCTCCCTCCCTCTTCCTTCCTTCCTTC", 4);
            g.create_handle("T", 5);
            g.create_handle("A", 6);
            g.create_handle("TACGTTAGCGATCGATGCTAGCATCGATCGATCGATGCAT", 7);
            for (const auto& [u, v] : vector<pair<nid_t, nid_t>>{
                     {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}}) {
                g.create_edge(g.get_handle(u), g.get_handle(v));
            }
        };
        bdsg::HashGraph g;
        make_comp_junc(g);
        const vector<vector<nid_t>> panel{{1, 2, 4, 5, 7}, {1, 3, 4, 6, 7}};
        vector<Alignment> reads;
        for (size_t i = 0; i < 10; ++i) {
            reads.push_back(read_of(g, "c0_" + std::to_string(i), panel[0]));
            Alignment aln;
            aln.set_name("c1_" + std::to_string(i));
            string seq;
            for (nid_t n : panel[1]) {
                const string ns = g.get_sequence(g.get_handle(n));
                Mapping* m = aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                if (n == 4) {
                    // Delete 4 bp (one CCCT unit) inside the compound junction node 4.
                    Edit* e1 = m->add_edit();
                    e1->set_from_length(4);
                    e1->set_to_length(4);
                    Edit* e2 = m->add_edit();
                    e2->set_from_length(4);
                    e2->set_to_length(0);
                    Edit* e3 = m->add_edit();
                    e3->set_from_length((int32_t)ns.size() - 8);
                    e3->set_to_length((int32_t)ns.size() - 8);
                    seq += ns.substr(0, 4) + ns.substr(8);
                } else {
                    Edit* e = m->add_edit();
                    e->set_from_length((int32_t)ns.size());
                    e->set_to_length((int32_t)ns.size());
                    seq += ns;
                }
            }
            aln.set_sequence(seq);
            aln.set_mapping_quality(60);
            reads.push_back(aln);
        }
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = false;
        opts.consensus.homopolymer_min_run = 0;
        const Called called = call_graph(make_comp_junc, panel, reads, opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.committed.runs_merged == 1);
        REQUIRE(!record_of(called.records, ">1>7").empty());
    }

    SECTION("extend_linear_repeat_bounds steps 1 node past a partial-repeat anchor node") {
        // Bubble 1 -> {2:C, 3:G} -> 4 ("CACACACACACAAGTGC") -> 5 ("TACGTTAGCG...")
        // Strand 1 reads delete 4 bp ("CACA") inside node 4 (the partial-repeat anchor node).
        auto make_anchor_rep = [](bdsg::HashGraph& g) {
            g.create_handle("CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATGC", 1);
            g.create_handle("C", 2);
            g.create_handle("G", 3);
            g.create_handle("CACACACACACAAGTGC", 4);
            g.create_handle("TACGTTAGCGATCGATGCTAGCATCGATCGATCGATGCAT", 5);
            g.create_edge(g.get_handle(1), g.get_handle(2));
            g.create_edge(g.get_handle(1), g.get_handle(3));
            g.create_edge(g.get_handle(2), g.get_handle(4));
            g.create_edge(g.get_handle(3), g.get_handle(4));
            g.create_edge(g.get_handle(4), g.get_handle(5));
        };
        bdsg::HashGraph g;
        make_anchor_rep(g);
        const vector<vector<nid_t>> panel{{1, 2, 4, 5}, {1, 3, 4, 5}};
        vector<Alignment> reads;
        for (size_t i = 0; i < 10; ++i) {
            reads.push_back(read_of(g, "p0_" + std::to_string(i), panel[0]));
            Alignment aln;
            aln.set_name("p1_" + std::to_string(i));
            string seq;
            for (nid_t n : panel[1]) {
                const string ns = g.get_sequence(g.get_handle(n));
                Mapping* m = aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                if (n == 4) {
                    Edit* e1 = m->add_edit();
                    e1->set_from_length(4);
                    e1->set_to_length(0);
                    Edit* e2 = m->add_edit();
                    e2->set_from_length((int32_t)ns.size() - 4);
                    e2->set_to_length((int32_t)ns.size() - 4);
                    seq += ns.substr(4);
                } else {
                    Edit* e = m->add_edit();
                    e->set_from_length((int32_t)ns.size());
                    e->set_to_length((int32_t)ns.size());
                    seq += ns;
                }
            }
            aln.set_sequence(seq);
            aln.set_mapping_quality(60);
            reads.push_back(aln);
        }
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = false;
        opts.consensus.homopolymer_min_run = 0;
        const Called called = call_graph(make_anchor_rep, panel, reads, opts);
        CAPTURE(called.report, called.records);
        const string rec = record_of(called.records, ">1>5");
        REQUIRE(!rec.empty());
        bool has_del4 = false;
        stringstream ss(field(rec, 4));
        for (string alt; getline(ss, alt, ',');) {
            if (alt.size() + 4 == field(rec, 3).size()) {
                has_del4 = true;
            }
        }
        REQUIRE(has_del4);
    }
}


TEST_CASE("Direct GraphHomopolymerSite proposes missing HP length with edits inside bound node",
          "[read_consensus_step]") {
    const string tmp_path = "/tmp/vg_test_direct_hp_model.csv";
    {
        std::ofstream out(tmp_path);
        out << "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
        for (int strand = 0; strand <= 1; ++strand) {
            for (int n = 10; n <= 15; ++n) {
                for (int m = 10; m <= 15; ++m) {
                    const double db = (n == m) ? -0.5 : -6.0 * std::abs(n - m);
                    const double prob = std::pow(10.0, db / 10.0);
                    out << "A," << strand << ",*,*," << n << "," << m << ",100," << prob << ","
                        << db << "\n";
                }
            }
        }
    }
    string err;
    auto model = HomopolymerModel::load(tmp_path, err);
    std::remove(tmp_path.c_str());
    REQUIRE(model != nullptr);

    // 1 ("...G") -> [2 ("A") / 3 ("AAA")] -> 4 ("AAAAAAAAAAAG...")
    // Panel has 12 A's and 14 A's; 13 A's is off-panel.
    auto make_hp = [](bdsg::HashGraph& g) {
        g.create_handle("CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATCG", 1);
        g.create_handle("A", 2);
        g.create_handle("AAA", 3);
        g.create_handle("AAAAAAAAAAAGCTAGCATCGATCGATCGATCGATCGATC", 4);
        g.create_edge(g.get_handle(1), g.get_handle(2));
        g.create_edge(g.get_handle(1), g.get_handle(3));
        g.create_edge(g.get_handle(2), g.get_handle(4));
        g.create_edge(g.get_handle(3), g.get_handle(4));
    };
    bdsg::HashGraph g;
    make_hp(g);
    const vector<vector<nid_t>> panel{{1, 2, 4}, {1, 3, 4}};
    vector<Alignment> reads;
    for (size_t i = 0; i < 20; ++i) {
        // 20 reads supporting the panel 14-A allele.
        reads.push_back(read_of(g, "p14_" + std::to_string(i), panel[1]));
        // 20 reads walking 1->3->4 WITH a -1A CIGAR deletion inside node 4 => 13 A's.
        Alignment aln;
        aln.set_name("p13_" + std::to_string(i));
        string seq;
        for (nid_t n : panel[1]) {
            const string ns = g.get_sequence(g.get_handle(n));
            Mapping* m = aln.mutable_path()->add_mapping();
            m->mutable_position()->set_node_id(n);
            if (n == 4) {
                Edit* e1 = m->add_edit();
                e1->set_from_length(1);
                e1->set_to_length(0);
                Edit* e2 = m->add_edit();
                e2->set_from_length((int32_t)ns.size() - 1);
                e2->set_to_length((int32_t)ns.size() - 1);
                seq += ns.substr(1);
            } else {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
            }
        }
        aln.set_sequence(seq);
        aln.set_mapping_quality(60);
        reads.push_back(aln);
    }
    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = false;
    opts.consensus.homopolymer_min_run = 0;
    const Called called = call_graph(make_hp, panel, reads, opts, false, false, false, nullptr,
                                     nullptr, model);
    CAPTURE(called.report, called.records);
    const string rec = record_of(called.records, ">1>4");
    REQUIRE(!rec.empty());
    // Should contain the off-panel 13-A allele (length == ref.size() + 1 when ref is 12-A "GA").
    bool has_plus1 = false;
    stringstream ss(field(rec, 4));
    for (string alt; getline(ss, alt, ',');) {
        if (alt.size() == field(rec, 3).size() + 1) {
            has_plus1 = true;
        }
    }
    REQUIRE(has_plus1);
}

TEST_CASE("Boundary-gap widening walks multiple tiny linear nodes to capture a deleted flank",
          "[read_consensus]") {
    // Pattern of chr20:1439535:
    //   1 (flank ending C) -> 2 ("GGGGA") -> 3 ("G") -> 4 ("G", snarl start)
    //   -> [5 ("A") / 6 ("G")] -> 7 ("GGGAGGGGGGA" + flank)
    // Reads carry a 7-bp deletion spanning nodes 2..4 (leaving just the anchor before node 7).
    auto make_multi = [](bdsg::HashGraph& g) {
        g.create_handle("TGCATGCATGCATGCATGCATGCATGCATGCATGCATG", 10);
        g.create_handle("ACGTACGTACGTACGTACGTACGTACGTACGTACGTAC", 1);
        g.create_handle("GGGGA", 2);
        g.create_handle("G", 3);
        g.create_handle("G", 4);
        g.create_handle("A", 5);
        g.create_handle("G", 6);
        g.create_handle("GGGAGGGGGGAACGTACGTACGTACGTACGTACGTAC", 7);
        g.create_edge(g.get_handle(10), g.get_handle(1));
        g.create_edge(g.get_handle(1), g.get_handle(2));
        g.create_edge(g.get_handle(2), g.get_handle(3));
        g.create_edge(g.get_handle(3), g.get_handle(4));
        g.create_edge(g.get_handle(4), g.get_handle(5));
        g.create_edge(g.get_handle(4), g.get_handle(6));
        g.create_edge(g.get_handle(5), g.get_handle(7));
        g.create_edge(g.get_handle(6), g.get_handle(7));
    };
    bdsg::HashGraph g;
    make_multi(g);
    const vector<vector<nid_t>> panel{{10, 1, 2, 3, 4, 5, 7}, {10, 1, 2, 3, 4, 6, 7}};
    vector<Alignment> reads;
    for (size_t i = 0; i < 16; ++i) {
        reads.push_back(read_of(g, "ref_" + std::to_string(i), panel[1]));
        // Delete 7 bases ("GGGGAGG") spanning nodes 2 (5bp), 3 (1bp), 4 (1bp).
        Alignment aln;
        aln.set_name("del7_" + std::to_string(i));
        string seq;
        for (nid_t n : panel[1]) {
            const string ns = g.get_sequence(g.get_handle(n));
            Mapping* m = aln.mutable_path()->add_mapping();
            m->mutable_position()->set_node_id(n);
            if (n == 2 || n == 3 || n == 4) {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length(0);
            } else {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
            }
        }
        aln.set_sequence(seq);
        aln.set_mapping_quality(60);
        reads.push_back(aln);
    }
    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = false;
    opts.consensus.homopolymer_min_run = 0;
    const Called called = call_graph(make_multi, panel, reads, opts);
    CAPTURE(called.report, called.records);
    bool found_del7 = false;
    for (const string& rec : called.records) {
        const size_t rlen = field(rec, 3).size();
        stringstream ss(field(rec, 4));
        for (string alt; getline(ss, alt, ',');) {
            if (alt.size() + 7 == rlen) {
                found_del7 = true;
            }
        }
    }
    REQUIRE(found_del7);
}

TEST_CASE("Boundary-gap widening refuses to stop inside a neighboring homopolymer tract",
          "[read_consensus]") {
    // Pattern of chr20:5590429:
    //   1 (flank) -> [2 ("A") / 3 ("AA")] -> 4 ("A") -> 5 ("A") -> 6 ("A")
    //   -> 7 ("AAAAAAAAAAAAAAATCCTTAATGA") -> [8 ("T") / 9 ("C")] -> 10 (flank)
    // A 3-bp gap inside node 7's poly-A tract must NOT pull >7>10's start bound into node 4/5/6.
    auto make_adj_hp = [](bdsg::HashGraph& g) {
        g.create_handle("ACGTACGTACGTACGTACGTACGTACGTACGTACGTC", 1);
        g.create_handle("A", 2);
        g.create_handle("AA", 3);
        g.create_handle("A", 4);
        g.create_handle("A", 5);
        g.create_handle("A", 6);
        g.create_handle("AAAAAAAAAAAAAAATCCTTAATGA", 7);
        g.create_handle("T", 8);
        g.create_handle("C", 9);
        g.create_handle("TTCAGGGAAATAGCATGTTCATTAAATGAGAATAGGA", 10);
        g.create_edge(g.get_handle(1), g.get_handle(2));
        g.create_edge(g.get_handle(1), g.get_handle(3));
        g.create_edge(g.get_handle(2), g.get_handle(4));
        g.create_edge(g.get_handle(3), g.get_handle(4));
        g.create_edge(g.get_handle(4), g.get_handle(5));
        g.create_edge(g.get_handle(5), g.get_handle(6));
        g.create_edge(g.get_handle(6), g.get_handle(7));
        g.create_edge(g.get_handle(7), g.get_handle(8));
        g.create_edge(g.get_handle(7), g.get_handle(9));
        g.create_edge(g.get_handle(8), g.get_handle(10));
        g.create_edge(g.get_handle(9), g.get_handle(10));
    };
    bdsg::HashGraph g;
    make_adj_hp(g);
    const vector<vector<nid_t>> panel{{1, 2, 4, 5, 6, 7, 8, 10}, {1, 3, 4, 5, 6, 7, 9, 10}};
    vector<Alignment> reads;
    for (size_t i = 0; i < 16; ++i) {
        reads.push_back(read_of(g, "hp0_" + std::to_string(i), panel[0]));
        // Reads on panel[1] carry a 3-bp deletion in the poly-A tract of node 7.
        Alignment aln;
        aln.set_name("hp1_" + std::to_string(i));
        string seq;
        for (nid_t n : panel[1]) {
            const string ns = g.get_sequence(g.get_handle(n));
            Mapping* m = aln.mutable_path()->add_mapping();
            m->mutable_position()->set_node_id(n);
            if (n == 7) {
                Edit* e1 = m->add_edit();
                e1->set_from_length(3);
                e1->set_to_length(0);
                Edit* e2 = m->add_edit();
                e2->set_from_length((int32_t)ns.size() - 3);
                e2->set_to_length((int32_t)ns.size() - 3);
                seq += ns.substr(3);
            } else {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
            }
        }
        aln.set_sequence(seq);
        aln.set_mapping_quality(60);
        reads.push_back(aln);
    }
    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = false;
    opts.consensus.homopolymer_min_run = 0;
    const Called called = call_graph(make_adj_hp, panel, reads, opts);
    CAPTURE(called.report, called.records);
    // Node 6 (inside the A-tract) must NOT become a snarl boundary.
    for (const string& rec : called.records) {
        const string id = field(rec, 2);
        REQUIRE(id.find(">6>") == string::npos);
        REQUIRE(id.find(">5>") == string::npos);
        REQUIRE(id.find(">4>") == string::npos);
    }
}

TEST_CASE("read consensus repeat walk stops before adjacent snarl homopolymer bound",
          "[read_consensus]") {
    // Topology:
    //   snarl 1 (1 -> 4): alleles 2=G, 3=T (with a consensus mismatch on node 5? No,
    //   make reads differ inside snarl 1 via a 1-bp deletion in node 5's leading A?
    //   Actually place a tandem repeat node 4 (AT)*4 before A-tract nodes 5(AAAA), 6(AAAA),
    //   followed by adjacent snarl 2 (6 -> 9): alleles 7=A, 8=AA, 10=GTTT...
    //   The repeat walk forward from node 4 must NOT adopt node 6 (snarl bound inside A-tract).
    auto make_graph = [](bdsg::HashGraph& g) {
        g.create_handle("CCGGTTAACCGGTTAACCG", 1);  // 19bp anchor
        g.create_handle("G", 2);
        g.create_handle("T", 3);
        g.create_handle("ACACACAC", 4);             // snarl 1 end (period 2 repeat)
        g.create_handle("GTAAAA", 5);               // non-repeat anchor into A-tract
        g.create_handle("AAAA", 6);                 // snarl 2 start (HP bound!)
        g.create_handle("A", 7);
        g.create_handle("AA", 8);
        g.create_handle("GCTTACCGGTTAACCGGTT", 9);  // snarl 2 end
        g.create_edge(g.get_handle(1), g.get_handle(2));
        g.create_edge(g.get_handle(1), g.get_handle(3));
        g.create_edge(g.get_handle(2), g.get_handle(4));
        g.create_edge(g.get_handle(3), g.get_handle(4));
        g.create_edge(g.get_handle(4), g.get_handle(5));
        g.create_edge(g.get_handle(5), g.get_handle(6));
        g.create_edge(g.get_handle(6), g.get_handle(7));
        g.create_edge(g.get_handle(6), g.get_handle(8));
        g.create_edge(g.get_handle(7), g.get_handle(9));
        g.create_edge(g.get_handle(8), g.get_handle(9));
    };
    bdsg::HashGraph g;
    make_graph(g);
    const vector<vector<nid_t>> panel = {
        {1, 2, 4, 5, 6, 7, 9},
        {1, 3, 4, 5, 6, 8, 9},
        {1, 2, 4, 5, 6, 8, 9},
        {1, 3, 4, 5, 6, 7, 9},
    };
    vector<Alignment> reads;
    // 10 reads carrying an extra AC in node 4 (period-2 repeat) and matching panel at snarl 2.
    for (int r = 0; r < 10; ++r) {
        Alignment aln;
        aln.set_name("r" + std::to_string(r));
        const nid_t a1 = (r % 2 == 0) ? 2 : 3;
        const nid_t a2 = (r % 2 == 0) ? 7 : 8;
        const vector<nid_t> walk = {1, a1, 4, 5, 6, a2, 9};
        string seq;
        for (nid_t n : walk) {
            const string ns = g.get_sequence(g.get_handle(n));
            Mapping* m = aln.mutable_path()->add_mapping();
            m->mutable_position()->set_node_id(n);
            if (n == 4) {
                Edit* e1 = m->add_edit();
                e1->set_from_length(0);
                e1->set_to_length(2);
                e1->set_sequence("AC");
                Edit* e2 = m->add_edit();
                e2->set_from_length((int32_t)ns.size());
                e2->set_to_length((int32_t)ns.size());
                seq += "AC" + ns;
            } else {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
            }
        }
        aln.set_sequence(seq);
        aln.set_mapping_quality(60);
        reads.push_back(aln);
    }
    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = false;
    opts.consensus.homopolymer_min_run = 0;
    const Called called = call_graph(make_graph, panel, reads, opts);
    CAPTURE(called.report, called.records);
    // Snarl 1 must NOT swallow node 6 (snarl 2's homopolymer bound).
    for (const string& rec : called.records) {
        const string id = field(rec, 2);
        REQUIRE(id.find(">1>6") == string::npos);
    }
}

TEST_CASE("read consensus widens across compound tandem repeat and long anchor node",
          "[read_consensus]") {
    // Models chr20:22756400 / chr20:6274299: a ~148 bp start bound ending in (TCTTC)* followed
    // by a snarl and a compound (TCTTC)*(TCTCT)* tail ending in a unique anchor node.
    const string prefix130 =
        "GCTAGCATCGATCGATGCTAGCATCGATGCTAGCATCGATGCTAGCATCGATGCTAGCATCGATG"
        "CTAGCATCGATGCTAGCATCGATGCTAGCATCGATGCTAGCATCGATGCTAGCATCGATGCTAGC";
    const string start_seq = prefix130 + "TCTTCTCTTCTCTTCT";  // 146 bp ending in TCTTC repeat
    auto make_graph = [&](bdsg::HashGraph& g) {
        g.create_handle("AAACCCGGGTTTAAACCCGG", 1);
        g.create_handle(start_seq, 2);
        g.create_handle("TCTTC", 3);
        g.create_handle("TCTTCTCTTC", 4);
        g.create_handle("TCTTC", 5);
        g.create_handle("TCTCTCTCT", 6);  // chained compound repeat tract
        g.create_handle("CCGGAATTCCGGAATTCCGG", 7);
        g.create_edge(g.get_handle(1), g.get_handle(2));
        g.create_edge(g.get_handle(2), g.get_handle(3));
        g.create_edge(g.get_handle(2), g.get_handle(4));
        g.create_edge(g.get_handle(3), g.get_handle(5));
        g.create_edge(g.get_handle(4), g.get_handle(5));
        g.create_edge(g.get_handle(5), g.get_handle(6));
        g.create_edge(g.get_handle(6), g.get_handle(7));
    };
    bdsg::HashGraph g;
    make_graph(g);
    const vector<vector<nid_t>> panel = {
        {1, 2, 3, 5, 6, 7},
        {1, 2, 4, 5, 6, 7},
        {1, 2, 3, 5, 6, 7},
        {1, 2, 4, 5, 6, 7},
    };
    vector<Alignment> reads;
    // 10 reads carry an extra TCTTC inside node 5 (outside the original 2->5 snarl).
    for (int r = 0; r < 10; ++r) {
        Alignment aln;
        aln.set_name("rc" + std::to_string(r));
        const vector<nid_t> walk = {1, 2, (r % 2 == 0) ? 3 : 4, 5, 6, 7};
        string seq;
        for (nid_t n : walk) {
            const string ns = g.get_sequence(g.get_handle(n));
            Mapping* m = aln.mutable_path()->add_mapping();
            m->mutable_position()->set_node_id(n);
            if (n == 5) {
                Edit* e1 = m->add_edit();
                e1->set_from_length(0);
                e1->set_to_length(5);
                e1->set_sequence("TCTTC");
                Edit* e2 = m->add_edit();
                e2->set_from_length((int32_t)ns.size());
                e2->set_to_length((int32_t)ns.size());
                seq += "TCTTC" + ns;
            } else {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
            }
        }
        aln.set_sequence(seq);
        aln.set_mapping_quality(60);
        reads.push_back(aln);
    }
    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = false;
    opts.consensus.homopolymer_min_run = 0;
    const Called called = call_graph(make_graph, panel, reads, opts);
    CAPTURE(called.report, called.records);
    bool found_cr = false;
    for (const string& rec : called.records) {
        if (field(rec, 7).find("CR") != string::npos) {
            found_cr = true;
        }
    }
    REQUIRE(found_cr);
}

TEST_CASE("read consensus allows bounded STR stop at adjacent snarl bound", "[read_consensus]") {
    // Models chr20:1268564 / chr20:11072319: a period-4 (TCTT)* repeat runs from snarl 1's end
    // straight into snarl 2's start bound without hitting a non-repeat base first.
    auto make_graph = [](bdsg::HashGraph& g) {
        g.create_handle("CCGGTTAACCGGTTAACCG", 1);
        g.create_handle("TCTT", 2);
        g.create_handle("TCTTTCTT", 3);
        g.create_handle("TCTT", 4);
        g.create_handle("TCTT", 5);
        g.create_handle("TCTT", 6);  // snarl 2 start bound (still inside TCTT repeat!)
        g.create_handle("G", 7);
        g.create_handle("A", 8);
        g.create_handle("TTGGCCAATTGGCCAATTG", 9);
        g.create_edge(g.get_handle(1), g.get_handle(2));
        g.create_edge(g.get_handle(1), g.get_handle(3));
        g.create_edge(g.get_handle(2), g.get_handle(4));
        g.create_edge(g.get_handle(3), g.get_handle(4));
        g.create_edge(g.get_handle(4), g.get_handle(5));
        g.create_edge(g.get_handle(5), g.get_handle(6));
        g.create_edge(g.get_handle(6), g.get_handle(7));
        g.create_edge(g.get_handle(6), g.get_handle(8));
        g.create_edge(g.get_handle(7), g.get_handle(9));
        g.create_edge(g.get_handle(8), g.get_handle(9));
    };
    bdsg::HashGraph g;
    make_graph(g);
    const vector<vector<nid_t>> panel = {
        {1, 2, 4, 5, 6, 7, 9},
        {1, 3, 4, 5, 6, 8, 9},
        {1, 2, 4, 5, 6, 8, 9},
        {1, 3, 4, 5, 6, 7, 9},
    };
    vector<Alignment> reads;
    // 10 reads carry a +4 bp TCTT insertion shifted into linear node 5.
    for (int r = 0; r < 10; ++r) {
        Alignment aln;
        aln.set_name("rs" + std::to_string(r));
        const vector<nid_t> walk = {1, 2, 4, 5, 6, (r % 2 == 0) ? 7 : 8, 9};
        string seq;
        for (nid_t n : walk) {
            const string ns = g.get_sequence(g.get_handle(n));
            Mapping* m = aln.mutable_path()->add_mapping();
            m->mutable_position()->set_node_id(n);
            if (n == 5) {
                Edit* e1 = m->add_edit();
                e1->set_from_length(0);
                e1->set_to_length(4);
                e1->set_sequence("TCTT");
                Edit* e2 = m->add_edit();
                e2->set_from_length((int32_t)ns.size());
                e2->set_to_length((int32_t)ns.size());
                seq += "TCTT" + ns;
            } else {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
            }
        }
        aln.set_sequence(seq);
        aln.set_mapping_quality(60);
        reads.push_back(aln);
    }
    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = false;
    opts.consensus.homopolymer_min_run = 0;
    const Called called = call_graph(make_graph, panel, reads, opts);
    CAPTURE(called.report, called.records);
    bool found_cr = false;
    for (const string& rec : called.records) {
        if (field(rec, 7).find("CR") != string::npos) {
            found_cr = true;
        }
    }
    REQUIRE(found_cr);
}

TEST_CASE("binomial_upper_tail_half and uneven_cluster_split reject skewed splits",
          "[read_consensus][read_consensus_step]") {
    REQUIRE(binomial_upper_tail_half(0, 0) == 1.0);
    // 43 vs 7: P(Bin(50, 0.5) >= 43) < 0.01.
    REQUIRE(binomial_upper_tail_half(43, 7) < 1e-6);
    REQUIRE(uneven_cluster_split(43, 7));
    REQUIRE(uneven_cluster_split(7, 43));

    // Even split is never uneven.
    REQUIRE(binomial_upper_tail_half(25, 25) > 0.5);
    REQUIRE_FALSE(uneven_cluster_split(25, 25));

    // Boundary checks around n = 20 and n = 12.
    REQUIRE(binomial_upper_tail_half(15, 5) == Approx(0.0206947).margin(1e-5));
    REQUIRE_FALSE(uneven_cluster_split(15, 5));
    REQUIRE(binomial_upper_tail_half(16, 4) == Approx(0.00590897).margin(1e-5));
    REQUIRE(uneven_cluster_split(16, 4));
    REQUIRE(binomial_upper_tail_half(10, 2) == Approx(0.0192871).margin(1e-5));
    REQUIRE_FALSE(uneven_cluster_split(10, 2));
    REQUIRE(binomial_upper_tail_half(11, 1) == Approx(0.00317383).margin(1e-5));
    REQUIRE(uneven_cluster_split(11, 1));
}

TEST_CASE("suppress_unphased_het_cluster enforces 15% floor when total_reads >= 12",
          "[read_consensus][read_consensus_step]") {
    // Below depth 12, never suppress.
    REQUIRE_FALSE(ReadConsensusStep::suppress_unphased_het_cluster(1, 11));
    // At depth 12, 1/12 = 8.3% < 15% -> suppress; 2/12 = 16.7% >= 15% -> keep.
    REQUIRE(ReadConsensusStep::suppress_unphased_het_cluster(1, 12));
    REQUIRE_FALSE(ReadConsensusStep::suppress_unphased_het_cluster(2, 12));
    // At depth 20, 2/20 = 10% < 15% -> suppress; 3/20 = 15% >= 15% -> keep.
    REQUIRE(ReadConsensusStep::suppress_unphased_het_cluster(2, 20));
    REQUIRE_FALSE(ReadConsensusStep::suppress_unphased_het_cluster(3, 20));
}

TEST_CASE("detect_leading_repeat_span tolerates a single 1-bp mismatch in p >= 2 repeats",
          "[read_consensus][read_consensus_step]") {
    // Exact period-2 repeat stops at non-repeat tail.
    const string exact = "CACACACACATGATCGTTAG";
    auto r0 = ReadConsensusStep::detect_leading_repeat_span(exact);
    REQUIRE(r0.first == 2);
    REQUIRE(r0.second == 10);

    // Single 1-bp substitution ('G' for 'C') followed by 12 bp of (CA)* -> widened whole.
    const string sub_long = "CACACACACAGACACACACACATGATCG";
    auto r1 = ReadConsensusStep::detect_leading_repeat_span(sub_long);
    REQUIRE(r1.first == 2);
    REQUIRE(r1.second == 22);

    // Single 1-bp substitution followed by only 8 bp (< 10 bp) -> does not bridge.
    const string sub_short = "CACACACACAGACACACATGATCG";
    auto r2 = ReadConsensusStep::detect_leading_repeat_span(sub_short);
    REQUIRE(r2.first == 2);
    REQUIRE(r2.second == 10);

    // Single 1-bp insertion ('T') interrupting (CA)* followed by 12 bp of (CA)* -> widened whole.
    const string ins_long = "CACACACACATCACACACACACATGATC";
    auto r3 = ReadConsensusStep::detect_leading_repeat_span(ins_long);
    REQUIRE(r3.first == 2);
    REQUIRE(r3.second == 23);

    // Period-1 homopolymer does not use the p >= 2 mismatch bridge (chained-tract loop still
    // requires >= 8 bp of exact repeat).
    const string hp_mm = "AAAAAAAAAAGAAAAAAATGATC";
    auto r4 = ReadConsensusStep::detect_leading_repeat_span(hp_mm);
    REQUIRE(r4.first == 1);
    REQUIRE(r4.second == 10);

    // Non-repeat sequence returns {0, 0}.
    auto r5 = ReadConsensusStep::detect_leading_repeat_span("ACGTACGTACGTTAGCTA");
    REQUIRE(r5.first == 4);
    auto r6 = ReadConsensusStep::detect_leading_repeat_span("ACGTTAGCTGCA");
    REQUIRE(r6.first == 0);
    REQUIRE(r6.second == 0);
}

TEST_CASE("Oversized HiFi runs split at clean non-repeat boundaries while compound repeats and ONT stay intact",
          "[read_consensus][read_consensus_step]") {
    auto unique_seq = [](size_t len, uint32_t seed) {
        std::mt19937 rng(seed);
        string s;
        s.reserve(len);
        while (s.size() < len) {
            char c = "ACGT"[rng() % 4];
            // Avoid homopolymers >= 4 and obvious edge repeats.
            if (s.size() >= 2 && s[s.size() - 1] == c && s[s.size() - 2] == c) {
                continue;
            }
            s.push_back(c);
        }
        return s;
    };
    auto repeat_seq = [](size_t len) {
        string s;
        s.reserve(len);
        while (s.size() < len) {
            s += (s.size() % 2 == 0) ? 'C' : 'A';
        }
        return s;
    };
    // Build a linear chain of `n_snarls` bubbles with bound length `jlen`.
    // Each bubble's inner allele nodes are 2 bp ("AG" / "TC"), and strand-1 reads carry a 10-bp
    // insertion strictly inside each inner node so every snarl seeds with zero boundary gaps.
    auto make_chain_case = [&](size_t n_snarls, size_t jlen, bool repeat_junctions,
                               vector<vector<nid_t>>& panel_out,
                               vector<Alignment>& reads_out) {
        auto builder = [=](bdsg::HashGraph& g) {
            for (size_t i = 0; i <= n_snarls; ++i) {
                const string bseq = repeat_junctions && i > 0 && i < n_snarls
                                        ? repeat_seq(jlen)
                                        : unique_seq(jlen, 100 + (uint32_t)i);
                g.create_handle(bseq, (nid_t)(3 * i + 1));
            }
            for (size_t i = 0; i < n_snarls; ++i) {
                const nid_t b0 = (nid_t)(3 * i + 1);
                const nid_t a0 = (nid_t)(3 * i + 2);
                const nid_t a1 = (nid_t)(3 * i + 3);
                const nid_t b1 = (nid_t)(3 * (i + 1) + 1);
                g.create_handle("AG", a0);
                g.create_handle("TC", a1);
                g.create_edge(g.get_handle(b0), g.get_handle(a0));
                g.create_edge(g.get_handle(b0), g.get_handle(a1));
                g.create_edge(g.get_handle(a0), g.get_handle(b1));
                g.create_edge(g.get_handle(a1), g.get_handle(b1));
            }
        };
        bdsg::HashGraph g;
        builder(g);
        vector<nid_t> w0, w1;
        map<nid_t, pair<size_t, string>> inner_ins;
        for (size_t i = 0; i < n_snarls; ++i) {
            w0.push_back((nid_t)(3 * i + 1));
            w0.push_back((nid_t)(3 * i + 2));
            w1.push_back((nid_t)(3 * i + 1));
            w1.push_back((nid_t)(3 * i + 3));
            inner_ins[(nid_t)(3 * i + 3)] = {1, "TTGACCATGC"};
        }
        w0.push_back((nid_t)(3 * n_snarls + 1));
        w1.push_back((nid_t)(3 * n_snarls + 1));
        panel_out = {w0, w1, w0, w1};
        reads_out.clear();
        for (size_t r = 0; r < 12; ++r) {
            reads_out.push_back(read_with(g, "x" + std::to_string(r), w0, {}));
            reads_out.push_back(read_with(g, "y" + std::to_string(r), w1, {}, {}, inner_ins));
        }
        return builder;
    };

    auto hifi_opts = []() {
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = false;
        opts.consensus.homopolymer_min_run = 0;
        return opts;
    };
    auto ont_opts = []() {
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = true;
        opts.consensus.homopolymer_min_run = 9;
        return opts;
    };

    SECTION("HiFi splits a 12-snarl run (> 10 snarls) at the balanced clean interior boundary") {
        vector<vector<nid_t>> panel;
        vector<Alignment> reads;
        auto builder = make_chain_case(12, 50, false, panel, reads);

        const Called hifi = call_graph(builder, panel, reads, hifi_opts());
        CAPTURE(hifi.report, hifi.records);
        REQUIRE(hifi.committed.runs_merged == 2);
        // Balanced split at k=6: snarls [0..5] -> >1>19, snarls [6..11] -> >19>37.
        REQUIRE(!record_of(hifi.records, ">1>19").empty());
        REQUIRE(!record_of(hifi.records, ">19>37").empty());

        const Called ont = call_graph(builder, panel, reads, ont_opts());
        CAPTURE(ont.report, ont.records);
        REQUIRE(ont.committed.runs_merged == 1);
        REQUIRE(!record_of(ont.records, ">1>37").empty());
    }

    SECTION("HiFi splits an oversized > 950 bp run with <= 10 snarls at the balanced boundary") {
        vector<vector<nid_t>> panel;
        vector<Alignment> reads;
        // 6 snarls, 5 interior junctions of 220 bp each -> 6*2 + 5*220 = 1112 bp > 950 bp.
        auto builder = make_chain_case(6, 220, false, panel, reads);

        const Called hifi = call_graph(builder, panel, reads, hifi_opts());
        CAPTURE(hifi.report, hifi.records);
        REQUIRE(hifi.committed.runs_merged == 2);
        REQUIRE(!record_of(hifi.records, ">1>10").empty());
        REQUIRE(!record_of(hifi.records, ">10>19").empty());

        const Called ont = call_graph(builder, panel, reads, ont_opts());
        CAPTURE(ont.report, ont.records);
        REQUIRE(ont.committed.runs_merged == 1);
        REQUIRE(!record_of(ont.records, ">1>19").empty());
    }

    SECTION("HiFi keeps 500-800 bp runs intact even with >= 40 bp unique spacers") {
        vector<vector<nid_t>> panel;
        vector<Alignment> reads;
        // 8 snarls, 7 interior junctions of 90 bp each -> 8*2 + 7*90 = 646 bp (in 500-800 bp).
        auto builder = make_chain_case(8, 90, false, panel, reads);

        const Called hifi = call_graph(builder, panel, reads, hifi_opts());
        CAPTURE(hifi.report, hifi.records);
        REQUIRE(hifi.committed.runs_merged == 1);
        REQUIRE(!record_of(hifi.records, ">1>25").empty());
    }

    SECTION("HiFi does not split an oversized run across pure repeat interior junctions") {
        vector<vector<nid_t>> panel;
        vector<Alignment> reads;
        // 12 snarls (> 10), but all interior junctions are pure (CA)* repeat -> no clean split.
        auto builder = make_chain_case(12, 50, true, panel, reads);

        const Called hifi = call_graph(builder, panel, reads, hifi_opts());
        CAPTURE(hifi.report, hifi.records);
        REQUIRE(hifi.committed.runs_merged == 1);
        REQUIRE(!record_of(hifi.records, ">1>37").empty());
    }
}

TEST_CASE("Phased DIRECT_HP collapses weak long-HP hets using 5.0 dB margin while "
          "preserving short HPs and ONT",
          "[read_consensus_step][hp_likelihood]") {
    const string tmp_path = "/tmp/vg_test_phased_hp_het_margin.csv";
    {
        std::ofstream out(tmp_path);
        out << "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
        for (int strand = 0; strand <= 1; ++strand) {
            for (int n = 8; n <= 32; ++n) {
                for (int m = 8; m <= 32; ++m) {
                    const int d = std::abs(n - m);
                    const double db = (d <= 2) ? (-1.0 - 0.5 * d) : (-6.0 * d);
                    const double prob = std::pow(10.0, db / 10.0);
                    out << "A," << strand << ",*,*," << n << "," << m << ",100," << prob << ","
                        << db << "\n";
                }
            }
        }
    }
    string err;
    auto model = HomopolymerModel::load(tmp_path, err);
    std::remove(tmp_path.c_str());
    REQUIRE(model != nullptr);

    auto run_case = [&](int short_len, bool keep_hp) {
        // Adjacent SNV (2 vs 3) phases reads into strand 0 and strand 1 ahead of HP (5 vs 6).
        auto make = [short_len](bdsg::HashGraph& g) {
            const string flank = "CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATCG";
            g.create_handle(flank + "G", 1);
            g.create_handle("C", 2);
            g.create_handle("T", 3);
            g.create_handle("GCTAGCATCGATCGATCGATCGATCGATCGATCGATC", 4);
            g.create_handle(string((size_t)short_len, 'A'), 5);
            g.create_handle(string((size_t)(short_len + 1), 'A'), 6);
            g.create_handle("GCTAGCATCGATCGATCGATCGATCGATCGATCGATC", 7);
            g.create_edge(g.get_handle(1), g.get_handle(2));
            g.create_edge(g.get_handle(1), g.get_handle(3));
            g.create_edge(g.get_handle(2), g.get_handle(4));
            g.create_edge(g.get_handle(3), g.get_handle(4));
            g.create_edge(g.get_handle(4), g.get_handle(5));
            g.create_edge(g.get_handle(4), g.get_handle(6));
            g.create_edge(g.get_handle(5), g.get_handle(7));
            g.create_edge(g.get_handle(6), g.get_handle(7));
        };
        bdsg::HashGraph g;
        make(g);
        const vector<vector<nid_t>> panel{{1, 2, 4, 5, 7}, {1, 3, 4, 6, 7}};
        vector<Alignment> reads;
        int rid = 0;
        auto add_reads = [&](nid_t snv, nid_t hp, int count) {
            for (int i = 0; i < count; ++i) {
                reads.push_back(read_of(g, "r" + std::to_string(rid++), {1, snv, 4, hp, 7}));
            }
        };
        // S0: 10 L, 6 L+1, 2 L-1 (favors L by 3.0 dB).
        // S1: 7 L, 9 L+1, 2 L+2 (favors L+1 by 2.0 dB = 0.461 nats).
        // Shared hom best is L; dip_ll - best_hom_ll = 2.0 dB = 0.461 nats < 5.0 dB (1.1513).
        add_reads(2, 5, 10);
        add_reads(2, 6, 6);
        add_reads(3, 5, 7);
        add_reads(3, 6, 9);
        for (int i = 0; i < 2; ++i) {
            // L-1 read on strand 0 (1-bp deletion inside node 5).
            Alignment del_aln;
            del_aln.set_name("del_" + std::to_string(rid++));
            string seq;
            for (nid_t n : {nid_t(1), nid_t(2), nid_t(4), nid_t(5), nid_t(7)}) {
                const string ns = g.get_sequence(g.get_handle(n));
                Mapping* m = del_aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                if (n == 5) {
                    Edit* e1 = m->add_edit();
                    e1->set_from_length(1);
                    e1->set_to_length(0);
                    Edit* e2 = m->add_edit();
                    e2->set_from_length((int32_t)ns.size() - 1);
                    e2->set_to_length((int32_t)ns.size() - 1);
                    seq += ns.substr(1);
                } else {
                    Edit* e = m->add_edit();
                    e->set_from_length((int32_t)ns.size());
                    e->set_to_length((int32_t)ns.size());
                    seq += ns;
                }
            }
            del_aln.set_sequence(seq);
            del_aln.set_mapping_quality(60);
            reads.push_back(del_aln);

            // L+2 read on strand 1 (1-bp insertion inside node 6).
            Alignment ins_aln;
            ins_aln.set_name("ins_" + std::to_string(rid++));
            string iseq;
            for (nid_t n : {nid_t(1), nid_t(3), nid_t(4), nid_t(6), nid_t(7)}) {
                const string ns = g.get_sequence(g.get_handle(n));
                Mapping* m = ins_aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                if (n == 6) {
                    Edit* e1 = m->add_edit();
                    e1->set_from_length(0);
                    e1->set_to_length(1);
                    e1->set_sequence("A");
                    Edit* e2 = m->add_edit();
                    e2->set_from_length((int32_t)ns.size());
                    e2->set_to_length((int32_t)ns.size());
                    iseq += "A" + ns;
                } else {
                    Edit* e = m->add_edit();
                    e->set_from_length((int32_t)ns.size());
                    e->set_to_length((int32_t)ns.size());
                    iseq += ns;
                }
            }
            ins_aln.set_sequence(iseq);
            ins_aln.set_mapping_quality(60);
            reads.push_back(ins_aln);
        }

        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = keep_hp;
        opts.consensus.homopolymer_min_run = 0;
        opts.min_gain = 0.1;
        return call_graph(make, panel, reads, opts, false, false, false, nullptr, nullptr, model);
    };

    SECTION("HiFi long HP with weak phased dph (< 5.0 dB) collapses to homozygote") {
        const Called called = run_case(26, false);
        CAPTURE(called.report, called.records);
        const string rec = record_of(called.records, ">4>7");
        REQUIRE((rec.empty() || field(rec, 9).starts_with("0|0")
                 || field(rec, 9).starts_with("0/0")));
    }

    SECTION("HiFi short HP (< 15 bp) with identical weak phased dph stays heterozygous") {
        const Called called = run_case(11, false);
        CAPTURE(called.report, called.records);
        const string rec = record_of(called.records, ">4>7");
        REQUIRE(!rec.empty());
        const string gt = field(rec, 9);
        REQUIRE((gt.starts_with("0|1") || gt.starts_with("1|0")));
    }

    SECTION("ONT (keep_homopolymer_lengths=true) leaves long HP untouched") {
        const Called called = run_case(26, true);
        CAPTURE(called.report, called.records);
        const string rec = record_of(called.records, ">4>7");
        REQUIRE(!rec.empty());
        const string gt = field(rec, 9);
        REQUIRE((gt.starts_with("0|1") || gt.starts_with("1|0")));
    }

    SECTION("HiFi long HP where need_gain rejects weak hom argmax (negative dph) stays het") {
        const int short_len = 26;
        auto make = [short_len](bdsg::HashGraph& g) {
            const string flank = "CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATCG";
            g.create_handle(flank + "G", 1);
            g.create_handle("C", 2);
            g.create_handle("T", 3);
            g.create_handle("GCTAGCATCGATCGATCGATCGATCGATCGATCGATC", 4);
            g.create_handle(string((size_t)short_len, 'A'), 5);
            g.create_handle(string((size_t)(short_len + 1), 'A'), 6);
            g.create_handle("GCTAGCATCGATCGATCGATCGATCGATCGATCGATC", 7);
            g.create_edge(g.get_handle(1), g.get_handle(2));
            g.create_edge(g.get_handle(1), g.get_handle(3));
            g.create_edge(g.get_handle(2), g.get_handle(4));
            g.create_edge(g.get_handle(3), g.get_handle(4));
            g.create_edge(g.get_handle(4), g.get_handle(5));
            g.create_edge(g.get_handle(4), g.get_handle(6));
            g.create_edge(g.get_handle(5), g.get_handle(7));
            g.create_edge(g.get_handle(6), g.get_handle(7));
        };
        bdsg::HashGraph g;
        make(g);
        const vector<vector<nid_t>> panel{{1, 2, 4, 5, 7}, {1, 3, 4, 6, 7}};
        vector<Alignment> reads;
        int rid = 0;
        auto add_reads = [&](nid_t snv, nid_t hp, int count) {
            for (int i = 0; i < count; ++i) {
                reads.push_back(read_of(g, "r" + std::to_string(rid++), {1, snv, 4, hp, 7}));
            }
        };
        // S0: 10 L, 6 L+1 (favors L by 2.0 dB = 0.461 nats).
        // S1: 9 L, 7 L+1 (favors L by 1.0 dB = 0.230 nats, below need_gain = 1.0).
        // Raw argmax is (L, L), but need_gain keeps called (L, L+1), giving dph_chosen = -0.230.
        add_reads(2, 5, 10);
        add_reads(2, 6, 6);
        add_reads(3, 5, 9);
        add_reads(3, 6, 7);

        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = false;
        opts.consensus.homopolymer_min_run = 0;
        opts.min_gain = 1.0;
        const Called called =
            call_graph(make, panel, reads, opts, false, false, false, nullptr, nullptr, model);
        CAPTURE(called.report, called.records);
        const string rec = record_of(called.records, ">4>7");
        REQUIRE(!rec.empty());
        const string gt = field(rec, 9);
        REQUIRE((gt.starts_with("0|1") || gt.starts_with("1|0")));
    }
}

TEST_CASE("Nested level=1 intra-parent repeat extension runs on HiFi without crossing parent bounds and stays off on ONT",
          "[read_consensus][read_consensus_step]") {
    // Parent snarl 1->9 contains a bypass allele (node 8) and a nested chain 10 -> 2 -> (3 -> {4,5} -> 6) -> 7.
    // Child snarl 3->6 is level=1. Linear node 2 sits strictly inside parent 1->9 and ends in a
    // (TCTTC)* tandem repeat continuing into child bound node 3. Reads on the child carry an extra
    // TCTTC copy in node 2 (outside 3->6, strictly inside parent 1->9).
    const string unique_l = "CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATCG";
    const string unique_r = "ACGTTAGCGATCGATGCTAGCATCGATCGATCGATCGTTT";
    auto make_graph = [&](bdsg::HashGraph& g) {
        g.create_handle(unique_l, 1);                          // parent start
        g.create_handle("GCTAGCATCGATCGATGCTAGCATGCTAGC", 10); // inner non-repeat anchor inside parent
        g.create_handle("TCTTCTCTTCTCTTCT", 2);                // repeat tract strictly inside parent
        g.create_handle("TCTTC", 3);                           // child start
        g.create_handle("A", 4);                               // child allele 0
        g.create_handle("G", 5);                               // child allele 1
        g.create_handle("GGATCCTAGCTAGCTAGCTAGCTAGCT", 6);     // child end (unique anchor)
        g.create_handle("ACGTACGTACGTTTAGCTAGCTAGCT", 7);      // linear node inside parent
        g.create_handle("TTTTGGGGCCCCAAAA", 8);                // bypass allele of parent 1->9
        g.create_handle(unique_r, 9);                          // parent end
        g.create_edge(g.get_handle(1), g.get_handle(10));
        g.create_edge(g.get_handle(10), g.get_handle(2));
        g.create_edge(g.get_handle(2), g.get_handle(3));
        g.create_edge(g.get_handle(3), g.get_handle(4));
        g.create_edge(g.get_handle(3), g.get_handle(5));
        g.create_edge(g.get_handle(4), g.get_handle(6));
        g.create_edge(g.get_handle(5), g.get_handle(6));
        g.create_edge(g.get_handle(6), g.get_handle(7));
        g.create_edge(g.get_handle(7), g.get_handle(9));
        g.create_edge(g.get_handle(1), g.get_handle(8));
        g.create_edge(g.get_handle(8), g.get_handle(9));
    };
    bdsg::HashGraph g;
    make_graph(g);
    const vector<vector<nid_t>> panel = {
        {1, 10, 2, 3, 4, 6, 7, 9},
        {1, 10, 2, 3, 5, 6, 7, 9},
        {1, 10, 2, 3, 4, 6, 7, 9},
        {1, 10, 2, 3, 5, 6, 7, 9},
    };
    vector<Alignment> reads;
    for (int r = 0; r < 12; ++r) {
        const vector<nid_t> w = {1, 10, 2, 3, (r % 2 == 0) ? nid_t(4) : nid_t(5), 6, 7, 9};
        if (r % 2 == 0) {
            reads.push_back(read_with(g, "r" + std::to_string(r), w, {}, {},
                                      {{nid_t(2), {0, "TCTTC"}}}));
        } else {
            reads.push_back(read_of(g, "r" + std::to_string(r), w));
        }
    }
    // HiFi (keep_homopolymer_lengths = false): nested child widens strictly inside parent 1->9
    // (to 10->6, never touching parent bounds 1 or 9) and emits a CR call.
    {
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = false;
        opts.consensus.homopolymer_min_run = 0;
        const Called called = call_graph(make_graph, panel, reads, opts);
        CAPTURE(called.report, called.records);
        bool found_nested_cr = false;
        for (const string& rec : called.records) {
            const string id = field(rec, 2);
            const string info = field(rec, 7);
            if (info.find("CR") != string::npos) {
                REQUIRE(id.find(">1>") == string::npos);
                REQUIRE(id.find(">9") == string::npos);
                found_nested_cr = true;
            }
        }
        REQUIRE(found_nested_cr);
    }
    // ONT (keep_homopolymer_lengths = true): intra-parent nested widening stays strictly off.
    {
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = ConsensusMethod::plegma;
        opts.consensus.keep_homopolymer_lengths = true;
        opts.consensus.homopolymer_min_run = 0;
        const Called called = call_graph(make_graph, panel, reads, opts);
        CAPTURE(called.report, called.records);
        bool widened_to_10 = false;
        for (const string& rec : called.records) {
            if (field(rec, 2).find(">10>") != string::npos
                && field(rec, 7).find("CR") != string::npos) {
                widened_to_10 = true;
            }
        }
        REQUIRE_FALSE(widened_to_10);
    }
}


TEST_CASE("Phased DIRECT_HP retains spelled second-strand allele when rebuilding single site",
          "[read_consensus_step][hp_likelihood]") {
    const string tmp_path = "/tmp/vg_test_phased_hp_pin_handoff.csv";
    {
        std::ofstream out(tmp_path);
        out << "base,strand,left,right,n,m,count,probability,logProbabilityDb\n";
        for (int strand = 0; strand <= 1; ++strand) {
            for (int n = 10; n <= 30; ++n) {
                for (int m = 10; m <= 30; ++m) {
                    const int d = std::abs(n - m);
                    const double db = (d == 0) ? -0.5 : (-6.0 * d);
                    const double prob = std::pow(10.0, db / 10.0);
                    out << "A," << strand << ",*,*," << n << "," << m << ",100," << prob << ","
                        << db << "\n";
                }
            }
        }
    }
    string err;
    auto model = HomopolymerModel::load(tmp_path, err);
    std::remove(tmp_path.c_str());
    REQUIRE(model != nullptr);

    // Adjacent SNV (2 vs 3) phases reads into strand 0 and strand 1 ahead of a 21A extended HP.
    // Panel spells 21A (node 5, ref) and 23A (node 7) on both haplotypes; 22A (node 6) is an
    // existing uncalled graph allele, and 25A is absent from the graph.
    auto make = [](bdsg::HashGraph& g) {
        const string flank = "CGTACGTTAGCGATCGATGCTAGCATCGATCGATCGATCG";
        g.create_handle(flank + "G", 1);
        g.create_handle("C", 2);
        g.create_handle("T", 3);
        string sep;
        for (int i = 0; i < 210; ++i) {
            sep += "CGTAG";
        }
        g.create_handle(sep + "GCTAGCATCGATCGATCGATCGATCGATCGATCGATCC", 4);
        g.create_handle("G", 5);       // 0 extra A (ref, 21A total via node 8)
        g.create_handle("GA", 6);      // 1 extra A (uncalled existing allele, 22A)
        g.create_handle("GAA", 7);     // 2 extra A (called on both strands, 23A)
        g.create_handle(string(21, 'A') + "GCTAGCATCGATCGATCGATCGATCGATCGATCGATC", 8);
        for (nid_t snv : {nid_t(2), nid_t(3)}) {
            g.create_edge(g.get_handle(1), g.get_handle(snv));
            g.create_edge(g.get_handle(snv), g.get_handle(4));
        }
        for (nid_t hp : {nid_t(5), nid_t(6), nid_t(7)}) {
            g.create_edge(g.get_handle(4), g.get_handle(hp));
            g.create_edge(g.get_handle(hp), g.get_handle(8));
        }
    };
    bdsg::HashGraph g;
    make(g);
    // Panel has 23A (node 7) on both haplotypes, so linkage initially calls 23A|23A.
    const vector<vector<nid_t>> panel{
        {1, 2, 4, 7, 8},
        {1, 3, 4, 7, 8},
        {1, 2, 4, 7, 8},
        {1, 3, 4, 7, 8},
    };
    vector<Alignment> reads;
    int rid = 0;
    // Strand 0 (SNV node 2): 12 reads with 25A (inserted AA on node 7).
    for (int i = 0; i < 12; ++i) {
        reads.push_back(read_with(g, "s0_" + std::to_string(rid++), {1, 2, 4, 7, 8}, {}, {},
                                  {{nid_t(7), {1, "AAAA"}}}));
    }
    // Strand 1 (SNV node 3): 12 reads with 22A (existing uncalled allele node 6).
    for (int i = 0; i < 12; ++i) {
        reads.push_back(read_of(g, "s1_" + std::to_string(rid++), {1, 3, 4, 6, 8}));
    }

    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = false;
    opts.consensus.homopolymer_min_run = 0;
    const Called called = call_graph(make, panel, reads, opts, false, false, false, nullptr, nullptr, model);
    CAPTURE(called.report, called.records);

    bool saw_hp_cr = false;
    for (const string& rec : called.records) {
        if (field(rec, 2).find(">4>8") == string::npos) {
            continue;
        }
        saw_hp_cr = true;
        const string info = field(rec, 7);
        const string fmt = field(rec, 8);
        const string sample = field(rec, 9);
        const string alts = field(rec, 4);
        CAPTURE(rec);
        REQUIRE(info.find("CR") != string::npos);
        // Pinned genotype has no GL field.
        REQUIRE(fmt.find("GL") == string::npos);
        // Both GAAAA (25A) and GA (22A) must be present and called as the diploid het.
        REQUIRE(alts.find("GAAAA") != string::npos);
        REQUIRE(alts.find("GA") != string::npos);
        const string gt = sample.substr(0, sample.find(':'));
        REQUIRE((gt == "1|2" || gt == "2|1" || gt == "1/2" || gt == "2/1"
                 || gt == "2|3" || gt == "3|2" || gt == "2/3" || gt == "3/2"));
    }
    REQUIRE(saw_hp_cr);
}

TEST_CASE("read consensus gap extension measures extra bases beyond a long end node",
          "[read_consensus_step]") {
    auto make = [](bdsg::HashGraph& g) {
        // Node 4 is 35 bp (long enough that acc.size() already exceeds end_gap + 12 on hop 1).
        // Node 5 is the 1-bp "C" completing the 16-bp repeat "TGTCCATTTATCCATC".
        // Nodes 6, 7, 8 provide the trailing repeat and a long anchor node.
        const handle_t n1 = g.create_handle("ACGTACGTACGTACGTACGT");
        const handle_t n2 = g.create_handle("G");
        const handle_t n3 = g.create_handle("A");
        const handle_t n4 = g.create_handle("AGGCCACAAGCTCATCCATGTGTCCATTTATCCAT");
        const handle_t n5 = g.create_handle("C");
        const handle_t n6 = g.create_handle("TGTCCATTTAT");
        const handle_t n7 = g.create_handle("CCATCTGTCCATTTAT");
        const handle_t n8 = g.create_handle(
            "CCATCTGTTTACAGAGTGTCTATTGCATGCACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT");
        g.create_edge(n1, n2);
        g.create_edge(n1, n3);
        g.create_edge(n2, n4);
        g.create_edge(n3, n4);
        g.create_edge(n4, n5);
        g.create_edge(n5, n6);
        g.create_edge(n6, n7);
        g.create_edge(n7, n8);
    };
    bdsg::HashGraph g;
    make(g);
    const vector<vector<nid_t>> panel{
        {1, 2, 4, 5, 6, 7, 8},
        {1, 3, 4, 5, 6, 7, 8},
        {1, 2, 4, 5, 6, 7, 8},
        {1, 3, 4, 5, 6, 7, 8},
    };
    vector<Alignment> reads;
    int rid = 0;
    // Strand 0 carries a 16-bp deletion removing the last 15 bp of node 4 plus node 5 ("C").
    for (int i = 0; i < 12; ++i) {
        Alignment aln;
        aln.set_name("del_" + std::to_string(rid++));
        aln.set_mapping_quality(60);
        string seq;
        for (nid_t n : {nid_t(1), nid_t(2), nid_t(4), nid_t(5), nid_t(6), nid_t(7), nid_t(8)}) {
            const string ns = g.get_sequence(g.get_handle(n, false));
            Mapping* m = aln.mutable_path()->add_mapping();
            m->mutable_position()->set_node_id(n);
            if (n == 4) {
                Edit* e1 = m->add_edit();
                e1->set_from_length(20);
                e1->set_to_length(20);
                seq += ns.substr(0, 20);
                Edit* e2 = m->add_edit();
                e2->set_from_length(15);
                e2->set_to_length(0);
            } else if (n == 5) {
                Edit* e = m->add_edit();
                e->set_from_length(1);
                e->set_to_length(0);
            } else {
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
            }
        }
        aln.set_sequence(seq);
        reads.push_back(std::move(aln));
    }
    // Strand 1 matches the reference.
    for (int i = 0; i < 12; ++i) {
        reads.push_back(read_of(g, "ref_" + std::to_string(rid++), {1, 3, 4, 5, 6, 7, 8}));
    }

    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = false;
    opts.consensus.homopolymer_min_run = 0;
    const Called called = call_graph(make, panel, reads, opts);
    CAPTURE(called.report, called.records);
    bool saw_16bp_del = false;
    for (const string& rec : called.records) {
        if (field(rec, 2) == ">1>8" && field(rec, 7).find("CR") != string::npos) {
            const string ref = field(rec, 3);
            const string alts = field(rec, 4);
            size_t pos = 0;
            while (pos <= alts.size()) {
                const size_t comma = alts.find(',', pos);
                const string alt = alts.substr(pos, comma == string::npos ? string::npos : comma - pos);
                if (ref.size() == alt.size() + 16) {
                    saw_16bp_del = true;
                }
                if (comma == string::npos) {
                    break;
                }
                pos = comma + 1;
            }
        }
    }
    REQUIRE(saw_16bp_del);
}

TEST_CASE("A snarl that drops long reads does not emit a short-biased consensus",
          "[read_consensus_step][limits]") {
    bdsg::HashGraph graph;
    make_chain(graph);
    const string short_spurious = "GTACGTACGTACGTACGTAC";  // 20 bp (<= 30)
    vector<Alignment> reads;
    for (size_t i = 0; i < 12; ++i) {
        reads.push_back(read_of(graph, "x" + std::to_string(i), PANEL[0]));
        reads.push_back(read_of(graph, "y_long_" + std::to_string(i), PANEL[1], NOVEL));
    }
    for (size_t i = 0; i < 4; ++i) {
        reads.push_back(read_of(graph, "y_short_" + std::to_string(i), PANEL[1], short_spurious));
    }

    auto check_method = [&](ConsensusMethod method) {
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.consensus.method = method;
        if (method == ConsensusMethod::plegma) {
            opts.consensus.keep_homopolymer_lengths = false;
            opts.consensus.homopolymer_min_run = 0;
        }
        clear_limit_counts();
        scoring_max_bases = 30;
        const Called called = call_graph(make_chain, PANEL, reads, opts);
        scoring_max_bases = 0;
        CAPTURE(called.report, called.records);
        REQUIRE(limit_count(Limit::consensus_read_bases).times == 12);
        REQUIRE(called.counts.long_reads.times == 12);
        REQUIRE(called.counts.over_cap >= 1);
        REQUIRE(called.committed.sites_changed == 0);
        for (const string& rec : called.records) {
            REQUIRE(rec.find(short_spurious) == string::npos);
        }
    };

    SECTION("vote path aborts when strand reads exceed max_bases") {
        check_method(ConsensusMethod::vote);
    }
    SECTION("plegma path aborts when spanning reads exceed max_bases") {
        if (!have_plegma()) {
            return;
        }
        check_method(ConsensusMethod::plegma);
    }
}

TEST_CASE("min_mapq excludes low-MAPQ reads from read consensus",
          "[read_consensus_step]") {
    bdsg::HashGraph graph;
    make_chain(graph);
    // On strand 1, only 2 MAPQ=60 reads carry the novel allele while 4 MAPQ=5 reads do too,
    // so consensus reaches min_reads (and min_gain) only when low-MAPQ reads are kept.
    vector<Alignment> reads;
    for (size_t i = 0; i < 12; ++i) {
        reads.push_back(read_of(graph, "x" + std::to_string(i), PANEL[0]));
    }
    for (size_t i = 0; i < 2; ++i) {
        Alignment a = read_of(graph, "y_hi_" + std::to_string(i), PANEL[1], NOVEL);
        a.set_mapping_quality(60);
        reads.push_back(std::move(a));
    }
    for (size_t i = 0; i < 4; ++i) {
        Alignment a = read_of(graph, "y_lo_" + std::to_string(i), PANEL[1], NOVEL);
        a.set_mapping_quality(5);
        reads.push_back(std::move(a));
    }

    SECTION("with min_mapq 0, low-MAPQ reads drive the novel consensus") {
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.min_mapq = 0;
        const Called called = call_graph(make_chain, PANEL, reads, opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.committed.sites_changed == 1);
        REQUIRE(record_of(called.records, ">4>7").find(NOVEL) != string::npos);
    }

    SECTION("with min_mapq 10, low-MAPQ reads are filtered out and consensus does not fire") {
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.min_mapq = 10;
        const Called called = call_graph(make_chain, PANEL, reads, opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.committed.sites_changed == 0);
        for (const string& rec : called.records) {
            REQUIRE(rec.find(NOVEL) == string::npos);
        }
    }
}

TEST_CASE("A large snarl with severely depleted spanning reads is left alone",
          "[read_consensus_step][limits]") {
    // Outer flanks (1,500 bp) exceed the interior nodes (1,100 bp) so IntegratedSnarlFinder
    // roots the chain at 1 -> 10, giving top-level snarls >1>4, >4>7, and >7>10.
    auto make_large = [&](bdsg::HashGraph& graph) {
        std::mt19937 random(19);
        auto bases = [&](size_t length) {
            string seq;
            for (size_t i = 0; i < length; ++i) {
                seq += "ACGT"[random() % 4];
            }
            return seq;
        };
        const string long_ref = bases(1100);
        const string long_alt = bases(60) + long_ref.substr(60);
        const vector<string> sequences{bases(1500), "A", "T", bases(30), long_ref, long_alt,
                                       bases(30), "A", "C", bases(1500)};
        for (size_t i = 0; i < sequences.size(); ++i) {
            graph.create_handle(sequences[i], (nid_t)i + 1);
        }
        for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
                 {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
                 {8, 10}, {9, 10}}) {
            graph.create_edge(graph.get_handle(from), graph.get_handle(to));
        }
    };
    bdsg::HashGraph graph;
    make_large(graph);
    const string novel_mid = graph.get_sequence(graph.get_handle(5, false)).substr(0, 500) + NOVEL
                             + graph.get_sequence(graph.get_handle(5, false)).substr(560);

    auto make_partial = [&](size_t i) {
        Alignment a;
        a.set_name("partial_" + std::to_string(i));
        a.set_mapping_quality(60);
        string seq;
        for (nid_t n : {nid_t(1), nid_t(2), nid_t(4), nid_t(5)}) {
            string ns = graph.get_sequence(graph.get_handle(n, false));
            size_t off = 0;
            if (n == 1) {
                off = ns.size() - 40;
                ns = ns.substr(off);
            } else if (n == 5) {
                ns = ns.substr(0, 60);
            }
            Mapping* m = a.mutable_path()->add_mapping();
            m->mutable_position()->set_node_id(n);
            m->mutable_position()->set_offset((int64_t)off);
            Edit* e = m->add_edit();
            e->set_from_length((int32_t)ns.size());
            e->set_to_length((int32_t)ns.size());
            seq += ns;
        }
        a.set_sequence(seq);
        return a;
    };

    ReadConsensusOptions opts;
    opts.enabled = true;

    SECTION("depleted spanning reads (4 spanning vs >= 20 total DP) abort consensus") {
        vector<Alignment> reads;
        for (size_t i = 0; i < 20; ++i) {
            reads.push_back(make_partial(i));
        }
        reads.push_back(read_of(graph, "x_full_0", PANEL[0]));
        for (size_t i = 0; i < 3; ++i) {
            reads.push_back(read_of(graph, "span_" + std::to_string(i), PANEL[1], novel_mid));
        }
        const Called called = call_graph(make_large, PANEL, reads, opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.counts.over_cap >= 1);
        REQUIRE(called.committed.sites_changed == 0);
        for (const string& rec : called.records) {
            REQUIRE(rec.find(NOVEL) == string::npos);
        }
    }

    SECTION("control: when spanning reads are not depleted, consensus fires") {
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_of(graph, "x_" + std::to_string(i), PANEL[0]));
            reads.push_back(read_of(graph, "y_" + std::to_string(i), PANEL[1], novel_mid));
        }
        const Called called = call_graph(make_large, PANEL, reads, opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.counts.over_cap == 0);
        REQUIRE(called.committed.sites_changed == 1);
    }
}

TEST_CASE("run_max_bases caps multi-snarl runs without blocking larger single snarls",
          "[read_consensus_step][limits]") {
    auto random_bases = [](std::mt19937& rng, size_t len) {
        string seq;
        seq.reserve(len);
        for (size_t i = 0; i < len; ++i) {
            seq += "ACGT"[rng() % 4];
        }
        return seq;
    };

    SECTION("two discordant snarls exceeding run_max_bases are not merged into one run") {
        // Outer flanks (300 bp) exceed every interior node (80 bp) so IntegratedSnarlFinder
        // roots the chain at 1 -> 10, giving top-level snarls >1>4, >4>7, and >7>10.
        // >1>4 (60 bp) + junction 4 (80 bp) + >4>7 (60 bp) = 200 bp:
        // > run_max_bases (150) but <= scoring_max_bases (600).
        auto make_two = [&](bdsg::HashGraph& graph) {
            std::mt19937 rng(23);
            const string ref_a = random_bases(rng, 60);
            const string alt_a = random_bases(rng, 60);
            const string ref_b = random_bases(rng, 60);
            const string alt_b = random_bases(rng, 60);
            const vector<string> seqs{random_bases(rng, 300), ref_a, alt_a,
                                      random_bases(rng, 80),  ref_b, alt_b,
                                      random_bases(rng, 30),  "A",   "C",
                                      random_bases(rng, 300)};
            for (size_t i = 0; i < seqs.size(); ++i) {
                graph.create_handle(seqs[i], (nid_t)i + 1);
            }
            for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
                     {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
                     {8, 10}, {9, 10}}) {
                graph.create_edge(graph.get_handle(from), graph.get_handle(to));
            }
        };
        bdsg::HashGraph graph;
        make_two(graph);
        const string novel_a = "ACGTACGTTGCATGCAAAGCTTAGCGTACGTAGGCCTTAATTGGCCGGTTAACCGGTTAA";
        const string novel_b = NOVEL;

        auto make_pair_read = [&](const string& name, const vector<nid_t>& walk, bool with_novel) {
            Alignment aln;
            aln.set_name(name);
            aln.set_mapping_quality(60);
            string seq;
            for (nid_t n : walk) {
                if (with_novel && (n == 2 || n == 3 || n == 5 || n == 6)) {
                    continue;
                }
                const string ns = graph.get_sequence(graph.get_handle(n, false));
                Mapping* m = aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
                if (with_novel && n == 1) {
                    Edit* ins = m->add_edit();
                    ins->set_to_length((int32_t)novel_a.size());
                    ins->set_sequence(novel_a);
                    seq += novel_a;
                } else if (with_novel && n == 4) {
                    Edit* ins = m->add_edit();
                    ins->set_to_length((int32_t)novel_b.size());
                    ins->set_sequence(novel_b);
                    seq += novel_b;
                }
            }
            aln.set_sequence(seq);
            return aln;
        };

        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(make_pair_read("x_" + std::to_string(i), PANEL[0], false));
            reads.push_back(make_pair_read("y_" + std::to_string(i), PANEL[1], true));
        }

        ReadConsensusOptions capped;
        capped.enabled = true;
        capped.run_max_bases = 150;
        scoring_max_bases = 600;
        const Called split = call_graph(make_two, PANEL, reads, capped);
        scoring_max_bases = 0;
        CAPTURE(split.report, split.records);
        REQUIRE(split.counts.tested == 2);
        REQUIRE(split.committed.sites_changed == 2);
        REQUIRE(record_of(split.records, ">1>4").find(novel_a) != string::npos);
        REQUIRE(record_of(split.records, ">4>7").find(novel_b) != string::npos);

        ReadConsensusOptions uncapped;
        uncapped.enabled = true;
        uncapped.run_max_bases = 600;
        scoring_max_bases = 600;
        const Called merged = call_graph(make_two, PANEL, reads, uncapped);
        scoring_max_bases = 0;
        CAPTURE(merged.report, merged.records);
        REQUIRE(merged.counts.tested == 0);
        REQUIRE(merged.committed.runs_treated == 1);
    }

    SECTION("single snarl between run_max_bases and scoring_max_bases is still called") {
        // Outer flanks (300 bp) exceed the 200 bp snarl (>4>7) so IntegratedSnarlFinder roots
        // the chain at 1 -> 10. >4>7 exceeds run_max_bases (150) but fits in
        // scoring_max_bases (600), so it must still be tested and updated on its own.
        auto make_single = [&](bdsg::HashGraph& graph) {
            std::mt19937 rng(29);
            const string ref_mid = random_bases(rng, 200);
            const string alt_mid = random_bases(rng, 60) + ref_mid.substr(60);
            const vector<string> seqs{random_bases(rng, 300), "A",     "T",
                                      random_bases(rng, 30),  ref_mid, alt_mid,
                                      random_bases(rng, 30),  "A",     "C",
                                      random_bases(rng, 300)};
            for (size_t i = 0; i < seqs.size(); ++i) {
                graph.create_handle(seqs[i], (nid_t)i + 1);
            }
            for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
                     {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
                     {8, 10}, {9, 10}}) {
                graph.create_edge(graph.get_handle(from), graph.get_handle(to));
            }
        };
        bdsg::HashGraph graph;
        make_single(graph);
        const string novel_mid = graph.get_sequence(graph.get_handle(5, false)).substr(0, 70) + NOVEL
                                 + graph.get_sequence(graph.get_handle(5, false)).substr(130);
        vector<Alignment> reads;
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(read_of(graph, "x_" + std::to_string(i), PANEL[0]));
            reads.push_back(read_of(graph, "y_" + std::to_string(i), PANEL[1], novel_mid));
        }
        ReadConsensusOptions opts;
        opts.enabled = true;
        opts.run_max_bases = 150;
        scoring_max_bases = 600;
        const Called called = call_graph(make_single, PANEL, reads, opts);
        scoring_max_bases = 0;
        CAPTURE(called.report, called.records);
        REQUIRE(called.counts.over_cap == 0);
        REQUIRE(called.counts.tested == 1);
        REQUIRE(called.committed.sites_changed == 1);
        const string rec = record_of(called.records, ">4>7");
        REQUIRE(rec.find(";CR") != string::npos);
        // Leading 'T' of NOVEL may be left-trimmed against the preceding ref base.
        REQUIRE(rec.find(NOVEL.substr(1)) != string::npos);
    }
}

TEST_CASE("ONT plegma breaks multi-snarl runs across long clean non-repeat junctions",
          "[read_consensus_step]") {
    auto random_bases = [](std::mt19937& rng, size_t len) {
        string seq;
        seq.reserve(len);
        for (size_t i = 0; i < len; ++i) {
            seq += "ACGT"[rng() % 4];
        }
        return seq;
    };
    auto make_with_junction = [&](size_t jlen) {
        return [random_bases, jlen](bdsg::HashGraph& graph) {
            std::mt19937 rng(41);
            const vector<string> seqs{random_bases(rng, 500), "A",  "T",
                                      random_bases(rng, jlen), "C", "G",
                                      random_bases(rng, 40),  "A",  "C",
                                      random_bases(rng, 500)};
            for (size_t i = 0; i < seqs.size(); ++i) {
                graph.create_handle(seqs[i], (nid_t)i + 1);
            }
            for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
                     {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
                     {8, 10}, {9, 10}}) {
                graph.create_edge(graph.get_handle(from), graph.get_handle(to));
            }
        };
    };
    const string novel_a = "ACGTACGTTGCATGCAAAGCTTAGCGTACGTAGGCCTTAATTGGCCGGTTAACCGGTTAA";
    const string novel_b = NOVEL;
    auto make_reads = [&](const bdsg::HashGraph& graph) {
        vector<Alignment> reads;
        auto mk = [&](const string& name, const vector<nid_t>& walk, bool with_novel) {
            Alignment aln;
            aln.set_name(name);
            aln.set_mapping_quality(60);
            string seq;
            for (nid_t n : walk) {
                if (with_novel && (n == 2 || n == 3 || n == 5 || n == 6)) {
                    continue;
                }
                const string ns = graph.get_sequence(graph.get_handle(n, false));
                Mapping* m = aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
                if (with_novel && n == 1) {
                    Edit* ins = m->add_edit();
                    ins->set_to_length((int32_t)novel_a.size());
                    ins->set_sequence(novel_a);
                    seq += novel_a;
                } else if (with_novel && n == 4) {
                    Edit* ins = m->add_edit();
                    ins->set_to_length((int32_t)novel_b.size());
                    ins->set_sequence(novel_b);
                    seq += novel_b;
                }
            }
            aln.set_sequence(seq);
            return aln;
        };
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(mk("x_" + std::to_string(i), PANEL[0], false));
            reads.push_back(mk("y_" + std::to_string(i), PANEL[1], true));
        }
        return reads;
    };

    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = true;
    opts.consensus.repeat_consensus_ext = true;

    SECTION("400 bp clean non-repeat junction breaks the ONT run into two sites") {
        auto make_fn = make_with_junction(400);
        bdsg::HashGraph g;
        make_fn(g);
        const Called called = call_graph(make_fn, PANEL, make_reads(g), opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.counts.tested == 2);
        REQUIRE(called.committed.sites_changed == 2);
    }

    SECTION("control: 100 bp junction still merges the ONT run") {
        auto make_fn = make_with_junction(100);
        bdsg::HashGraph g;
        make_fn(g);
        const Called called = call_graph(make_fn, PANEL, make_reads(g), opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.counts.tested == 0);
        REQUIRE(called.committed.runs_treated == 1);
    }
}

TEST_CASE("HiFi plegma breaks multi-snarl runs across >=250 bp clean non-repeat junctions",
          "[read_consensus_step]") {
    auto random_bases = [](std::mt19937& rng, size_t len) {
        string seq;
        seq.reserve(len);
        for (size_t i = 0; i < len; ++i) {
            seq += "ACGT"[rng() % 4];
        }
        return seq;
    };
    auto make_with_junction = [&](size_t jlen) {
        return [random_bases, jlen](bdsg::HashGraph& graph) {
            std::mt19937 rng(43);
            const vector<string> seqs{random_bases(rng, 500), "A",  "T",
                                      random_bases(rng, jlen), "C", "G",
                                      random_bases(rng, 40),  "A",  "C",
                                      random_bases(rng, 500)};
            for (size_t i = 0; i < seqs.size(); ++i) {
                graph.create_handle(seqs[i], (nid_t)i + 1);
            }
            for (const auto& [from, to] : vector<pair<nid_t, nid_t>>{
                     {1, 2}, {1, 3}, {2, 4}, {3, 4}, {4, 5}, {4, 6}, {5, 7}, {6, 7}, {7, 8}, {7, 9},
                     {8, 10}, {9, 10}}) {
                graph.create_edge(graph.get_handle(from), graph.get_handle(to));
            }
        };
    };
    const string novel_a = "ACGTACGTTGCATGCAAAGCTTAGCGTACGTAGGCCTTAATTGGCCGGTTAACCGGTTAA";
    const string novel_b = NOVEL;
    auto make_reads = [&](const bdsg::HashGraph& graph) {
        vector<Alignment> reads;
        auto mk = [&](const string& name, const vector<nid_t>& walk, bool with_novel) {
            Alignment aln;
            aln.set_name(name);
            aln.set_mapping_quality(60);
            string seq;
            for (nid_t n : walk) {
                if (with_novel && (n == 2 || n == 3 || n == 5 || n == 6)) {
                    continue;
                }
                const string ns = graph.get_sequence(graph.get_handle(n, false));
                Mapping* m = aln.mutable_path()->add_mapping();
                m->mutable_position()->set_node_id(n);
                Edit* e = m->add_edit();
                e->set_from_length((int32_t)ns.size());
                e->set_to_length((int32_t)ns.size());
                seq += ns;
                if (with_novel && n == 1) {
                    Edit* ins = m->add_edit();
                    ins->set_to_length((int32_t)novel_a.size());
                    ins->set_sequence(novel_a);
                    seq += novel_a;
                } else if (with_novel && n == 4) {
                    Edit* ins = m->add_edit();
                    ins->set_to_length((int32_t)novel_b.size());
                    ins->set_sequence(novel_b);
                    seq += novel_b;
                }
            }
            aln.set_sequence(seq);
            return aln;
        };
        for (size_t i = 0; i < 12; ++i) {
            reads.push_back(mk("x_" + std::to_string(i), PANEL[0], false));
            reads.push_back(mk("y_" + std::to_string(i), PANEL[1], true));
        }
        return reads;
    };

    ReadConsensusOptions opts;
    opts.enabled = true;
    opts.consensus.method = ConsensusMethod::plegma;
    opts.consensus.keep_homopolymer_lengths = false;
    opts.consensus.repeat_consensus_ext = true;

    SECTION("300 bp clean non-repeat junction breaks the HiFi run into two sites") {
        auto make_fn = make_with_junction(300);
        bdsg::HashGraph g;
        make_fn(g);
        const Called called = call_graph(make_fn, PANEL, make_reads(g), opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.counts.tested == 2);
        REQUIRE(called.committed.sites_changed == 2);
    }

    SECTION("control: 150 bp junction stays merged in HiFi") {
        auto make_fn = make_with_junction(150);
        bdsg::HashGraph g;
        make_fn(g);
        const Called called = call_graph(make_fn, PANEL, make_reads(g), opts);
        CAPTURE(called.report, called.records);
        REQUIRE(called.counts.tested == 0);
        REQUIRE(called.committed.runs_treated == 1);
    }
}
}
}

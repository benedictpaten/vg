/// \file unittest/allele_likelihood_realigned.cpp
///
/// Unit tests for scoring a read against an allele by its alignment to that allele with flanks
/// (`CandidateAlleles::realigned`), and against the other alleles by its own record.

#include <memory>
#include <vector>

#include <bdsg/hash_graph.hpp>

#include "../allele_likelihood.hpp"
#include "../allele_read_likelihoods.hpp"
#include "../../src/alignment_scorer.hpp"
#include "../../src/unittest/catch.hpp"
#include "support/snarl_fixtures.hpp"
#include "../in_memory_read_source.hpp"
#include "../site_values.hpp"
#include "../../src/snarls.hpp"
#include "../../src/utility.hpp"

namespace vg {
namespace unittest {

using namespace std;
using namespace vg::multipass;

namespace {

/// A SNP between two bound nodes: 1 (AAAACCCC), then 2 (T) or 3 (G), then 4 (GGGGTTTT).
struct SnpSite {
    bdsg::HashGraph graph;
    Snarl snarl;
    vector<SnarlTraversal> traversals;  // allele 0: 1, 2, 4; allele 1: 1, 3, 4
    SnpSite() {
        handle_t h1 = graph.create_handle("AAAACCCC", 1);
        handle_t h2 = graph.create_handle("T", 2);
        handle_t h3 = graph.create_handle("G", 3);
        handle_t h4 = graph.create_handle("GGGGTTTT", 4);
        graph.create_edge(h1, h2);
        graph.create_edge(h2, h4);
        graph.create_edge(h1, h3);
        graph.create_edge(h3, h4);
        snarl.mutable_start()->set_node_id(1);
        snarl.mutable_end()->set_node_id(4);
        snarl.set_type(ULTRABUBBLE);
        snarl.set_start_end_reachable(true);
        for (const vector<nid_t>& ids : vector<vector<nid_t>>{{1, 2, 4}, {1, 3, 4}}) {
            SnarlTraversal& walk = traversals.emplace_back();
            for (nid_t id : ids) {
                walk.add_visit()->set_node_id(id);
            }
        }
    }
};

/// The bases of allele 0: the read's own.
const string READ = "AAAACCCCTGGGGTTTT";

/// Return a read named `name` whose record matches nodes 1, 2 and 4 base for base.
Alignment record(const string& name) {
    Alignment aln;
    aln.set_name(name);
    for (const auto& [id, length] : vector<pair<nid_t, int>>{{1, 8}, {2, 1}, {4, 8}}) {
        Mapping* mapping = aln.mutable_path()->add_mapping();
        mapping->mutable_position()->set_node_id(id);
        Edit* edit = mapping->add_edit();
        edit->set_from_length(length);
        edit->set_to_length(length);
    }
    aln.set_sequence(READ);
    aln.set_quality(string(READ.size(), (char)30));
    aln.set_mapping_quality(60);
    return aln;
}

/// Return an alignment of `bases`, read forward or backwards, to a one-node graph of the same
/// length, base for base, with mapping quality `quality`.
Alignment exact_alignment(const string& name, const string& bases, bool backwards, int quality) {
    Alignment aln;
    aln.set_name(name);
    Mapping* mapping = aln.mutable_path()->add_mapping();
    mapping->mutable_position()->set_node_id(1);
    mapping->mutable_position()->set_is_reverse(backwards);
    Edit* edit = mapping->add_edit();
    edit->set_from_length((int)bases.size());
    edit->set_to_length((int)bases.size());
    aln.set_sequence(backwards ? reverse_complement(bases) : bases);
    aln.set_quality(string(bases.size(), (char)30));
    aln.set_mapping_quality(quality);
    return aln;
}

/// Score `reads` at the SNP site, with `realigned` as allele 1's reads aligned to it.
AlleleReadLikelihoods score(SnpSite& site, const vector<Alignment>& reads,
                            shared_ptr<const RealignedReads> realigned) {
    InMemorySiteReadSource source;
    for (const Alignment& read : reads) {
        source.add(read);
    }
    QualAdjAlignmentScorer qual_scorer;
    MatrixAlignmentScorer plain_scorer;
    AlleleLikelihoodParams params;
    GraphAlignedAlleleLikelihoodCalculator calculator(site.graph, source, qual_scorer,
                                                      plain_scorer, params);
    CandidateAlleles alleles{walks_of(site.graph, site.traversals), 0};
    if (realigned) {
        alleles.realigned = {nullptr, realigned};
    }
    return calculator.compute(materialized_of(site.graph, site.snarl, alleles), {}, 2);
}

/// Return allele 1's reads aligned to it: `aligned`, on a one-node graph of `READ`, the whole of
/// which is the site.
shared_ptr<const RealignedReads> realigned_reads(const vector<Alignment>& aligned) {
    auto reads = make_shared<RealignedReads>();
    for (const Alignment& aln : aligned) {
        reads->by_read.insert_or_assign(aln.name(), PackedAlignment(aln));
    }
    reads->site_from = 0;
    reads->site_to = READ.size();
    reads->length = READ.size();
    return reads;
}

}

TEST_CASE("A read is scored against an allele by its alignment to that allele",
          "[allele_likelihood][realigned]") {
    SnpSite site;
    // By its record, the read fits allele 0 and has a mismatch against allele 1.
    const AlleleReadLikelihoods before = score(site, {record("r")}, nullptr);
    REQUIRE(before.num_reads() == 1);
    REQUIRE(before.rel(0, 0) == Approx(1.0));
    REQUIRE(before.rel(0, 1) < 0.5);

    SECTION("An exact alignment to allele 1 makes it fit as well as allele 0") {
        const AlleleReadLikelihoods after =
            score(site, {record("r")}, realigned_reads({exact_alignment("r", READ, false, 60)}));
        REQUIRE(after.rel(0, 0) == Approx(1.0));
        REQUIRE(after.rel(0, 1) == Approx(1.0));
    }
    SECTION("An alignment that reads the read backwards is turned to read it forward") {
        const AlleleReadLikelihoods after =
            score(site, {record("r")}, realigned_reads({exact_alignment("r", READ, true, 60)}));
        REQUIRE(after.rel(0, 1) == Approx(1.0));
    }
    SECTION("A read with no alignment to the allele is scored by its record") {
        const AlleleReadLikelihoods after =
            score(site, {record("r")},
                  realigned_reads({exact_alignment("other", READ, false, 60)}));
        REQUIRE(after.rel(0, 1) == Approx(before.rel(0, 1)));
    }
}

TEST_CASE("A realigned read's mapping quality is its alignment's",
          "[allele_likelihood][realigned]") {
    SnpSite site;
    const AlleleReadLikelihoods high =
        score(site, {record("r")}, realigned_reads({exact_alignment("r", READ, false, 60)}));
    const AlleleReadLikelihoods low =
        score(site, {record("r")}, realigned_reads({exact_alignment("r", READ, false, 10)}));
    REQUIRE(low.mismap_prob(0) > high.mismap_prob(0));

    // Where the read fits another allele by its record better, how badly it fits this one says nothing.
    Alignment unlike = exact_alignment("r", READ, false, 0);
    Mapping* mapping = unlike.mutable_path()->mutable_mapping(0);
    mapping->clear_edit();
    for (const auto& [length, other] : vector<pair<int, string>>{{4, ""}, {4, "GAGA"}, {(int)READ.size() - 8, ""}}) {
        Edit* edit = mapping->add_edit();
        edit->set_from_length(length);
        edit->set_to_length(length);
        edit->set_sequence(other);
    }
    const AlleleReadLikelihoods other = score(site, {record("r")}, realigned_reads({unlike}));
    REQUIRE(other.rel(0, 1) < 0.5);
    REQUIRE(other.mismap_prob(0) == high.mismap_prob(0));
}

TEST_CASE("A read whose record is too uncertain counts at a site where it fits a new allele best",
          "[allele_likelihood][realigned]") {
    SnpSite site;
    /// Reads of which those named in `below` are given only as below the floor.
    struct Source : InMemorySiteReadSource {
        vector<Alignment> below;
        void for_each_read_below_floor(const vector<pair<nid_t, nid_t>>&,
                                       const function<void(const SiteRead&)>& iteratee) const override {
            for (const Alignment& aln : below) {
                SiteRead read;
                read.aln = &aln;
                iteratee(read);
            }
        }
    };
    Source source;
    source.add(record("r"));
    for (const string name : {"fits", "elsewhere"}) {
        source.below.push_back(record(name));
        source.below.back().set_mapping_quality(1);
    }
    QualAdjAlignmentScorer qual_scorer;
    MatrixAlignmentScorer plain_scorer;
    const AlleleLikelihoodParams params;
    GraphAlignedAlleleLikelihoodCalculator calculator(site.graph, source, qual_scorer, plain_scorer, params);
    CandidateAlleles alleles{walks_of(site.graph, site.traversals), 0};
    REQUIRE(calculator.compute(materialized_of(site.graph, site.snarl, alleles), {}, 2).num_reads() == 1);
    alleles.realigned = {nullptr, realigned_reads({exact_alignment("fits", READ, false, 60)})};
    const AlleleReadLikelihoods scored =
        calculator.compute(materialized_of(site.graph, site.snarl, alleles), {}, 2);
    REQUIRE(scored.num_reads() == 2);
    REQUIRE(scored.mismap_prob(1) == scored.mismap_prob(0));

    // A read with one record above the floor and another below it counts once, and so does one with two
    // below it.
    Source twice;
    twice.add(record("fits"));
    for (const string name : {"fits", "low", "low"}) {
        twice.below.push_back(record(name));
        twice.below.back().set_mapping_quality(0);
    }
    CandidateAlleles again = alleles;
    again.realigned = {nullptr, realigned_reads({exact_alignment("fits", READ, false, 60),
                                                 exact_alignment("low", READ, false, 60)})};
    GraphAlignedAlleleLikelihoodCalculator counts(site.graph, twice, qual_scorer, plain_scorer, params);
    REQUIRE(counts.compute(materialized_of(site.graph, site.snarl, again), {}, 2).num_reads() == 2);

    // Not where the alignments have the mapping quality of the records.
    RealignedReads as_recorded = *alleles.realigned[1];
    as_recorded.by_fit = false;
    alleles.realigned[1] = make_shared<const RealignedReads>(std::move(as_recorded));
    REQUIRE(calculator.compute(materialized_of(site.graph, site.snarl, alleles), {}, 2).num_reads() == 1);
}

}
}

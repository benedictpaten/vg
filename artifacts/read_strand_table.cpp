#include <cmath>
#include <limits>

#include "read_strand_table.hpp"

namespace vg::multipass {

void TemperFit::keep(const RegenotypeCounters& counters) {
    calibration = counters.calibration;
    abs_lambda = counters.fit_abs_lambda;
    observed = counters.fit_observed;
    predicted = counters.fit_predicted;
    count = counters.fit_count;
}

void TemperFit::restore(RegenotypeCounters& counters) const {
    counters.calibration = calibration;
    counters.fit_abs_lambda = abs_lambda;
    counters.fit_observed = observed;
    counters.fit_predicted = predicted;
    counters.fit_count = count;
}

void ReadStrandTable::build_lambda(
    const vector<PhaseCall>& calls,
    const function<size_t(const string& contig, size_t phase_set)>& phase_set_id,
    const StrandCalibration& fitted, const RegenotypeParams& params) {
    lambda.clear();
    lambda_site.clear();
    lambda_phase_set.clear();
    calibration = StrandCalibration();
    if (phase_sites.empty()) {
        return;
    }
    RegenotypeCounters scratch;
    accumulate_lambda(phase_sites, phase_flips, lambda, scratch);
    for (const PhaseSite& site : phase_sites) {
        lambda_site[site.record_key] = &site;
    }
    // Let the last PhaseCall for a record win, as `PhaseTable::freeze_for_render` does.
    for (const PhaseCall& pc : calls) {
        lambda_phase_set[pc.record_key] = phase_set_id(pc.contig, pc.phase_set);
    }
    // The summed strand log-odds overstate how sure the strand is, so we temper them. Use the
    // calibration that re-genotyping used, if it ran, or else fit one here.
    if (fitted.temper > 0.0) {
        calibration = fitted;
    } else {
        RegenotypeCounters fit_scratch;
        const StrandCalibration fit =
            fit_calibration(phase_sites, phase_flips, lambda, params, fit_scratch);
        if (fit.temper > 0.0) {
            calibration = fit;
        }
    }
}

bool ReadStrandTable::site_own_strand_log_odds(size_t record_key,
                                               unordered_map<uint64_t, double>& out) const {
    if (lambda.empty() || calibration.temper <= 0.0) {
        return false;
    }
    const auto site = lambda_site.find(record_key);
    if (site == lambda_site.end()) {
        return false;
    }
    site_own_log_odds(*site->second, phase_flips.contains(record_key), out);
    return true;
}

optional<pair<int, size_t>> ReadStrandTable::read_strand_of(std::string_view read_name) const {
    if (lambda.empty() || calibration.temper <= 0.0) {
        return std::nullopt;
    }
    const auto found = lambda.find((uint64_t)std::hash<std::string_view>{}(read_name));
    if (found == lambda.end() || found->second.multi_phase_set) {
        return std::nullopt;
    }
    const double log_odds = read_strand(found->second, NO_RUN, false, 0.0).log_odds;
    if (log_odds == 0.0 || std::isnan(log_odds)) {
        return std::nullopt;
    }
    return make_pair(log_odds > 0.0 ? 0 : 1, found->second.phase_set);
}

size_t ReadStrandTable::phase_set_of(size_t record_key) const {
    const auto found = lambda_phase_set.find(record_key);
    return found != lambda_phase_set.end() ? found->second : NO_PHASE_SET;
}

double ReadStrandTable::read_strand_log_odds(size_t record_key, std::string_view read_name,
                                             const unordered_map<uint64_t, double>* site_own) const {
    if (lambda.empty() || calibration.temper <= 0.0) {
        return 0.0;
    }
    const auto key = (uint64_t)std::hash<std::string_view>{}(read_name);
    const auto found = lambda.find(key);
    const auto ps = lambda_phase_set.find(record_key);
    const size_t phase_set = ps != lambda_phase_set.end() ? ps->second : NO_PHASE_SET;
    if (found == lambda.end()) {
        // The read lies on no phased site.
        return 0.0;
    }
    if (!read_strand_usable(found->second, phase_set)) {
        // The strand of the read belongs to another phase set, which labels its strands
        // independently of this site's phase set. Return NaN, because a split homozygous site
        // drops such a read, but places a read with no strand by a coin (see
        // `build_site_anchors`).
        return std::numeric_limits<double>::quiet_NaN();
    }
    const ReadLambda& rl = found->second;
    size_t sites = rl.sites;
    // Subtract the contribution of this site, so that a site is not judged by its own evidence.
    // Keep `built` in this scope, because `site_own` can point to it.
    unordered_map<uint64_t, double> built;
    if (site_own == nullptr && site_own_strand_log_odds(record_key, built)) {
        site_own = &built;
    }
    double own_log_odds = 0.0;
    bool has_own = false;
    if (site_own != nullptr) {
        const auto mine = site_own->find(key);
        if (mine != site_own->end()) {
            own_log_odds = mine->second;
            has_own = true;
            if (sites > 0) {
                --sites;
            }
        }
    }
    if (sites == 0) {
        return 0.0;
    }
    const auto site = lambda_site.find(record_key);
    const size_t site_run = site != lambda_site.end() ? site->second->run : NO_RUN;
    if (site_run == NO_RUN) {
        // A site in no run, such as a homozygous one, has no frame to keep, so the read's whole
        // sum over its other sites counts.
        return calibration.log_odds(rl.lambda - own_log_odds);
    }
    // The site's order is in the frame of its run, so a strand from another run counts only as far
    // as read phasing orients that run as reads would.
    const ReadStrand strand = read_strand(rl, site_run, has_own, own_log_odds);
    const double y = calibration.log_odds(strand.log_odds);
    if (strand.run.run == NO_RUN || strand.run.run == site_run) {
        return y;
    }
    return reoriented_log_odds(y, correlations.agreement(RunKey {phase_set, site_run}, strand.run));
}

ReadStrandTable::ExcludedSites ReadStrandTable::prepare_excluded_sites(
    const vector<size_t>& record_keys) const {
    ExcludedSites ex;
    const bool use_hash = record_keys.size() > 8;
    unordered_set<size_t> seen;
    if (use_hash) {
        seen.reserve(record_keys.size() * 2 + 1);
    }
    ex.record_keys.reserve(record_keys.size());
    ex.site_own.reserve(record_keys.size());
    ex.site_run.reserve(record_keys.size());
    for (const size_t rk : record_keys) {
        if (use_hash) {
            if (!seen.insert(rk).second) {
                continue;
            }
        } else {
            bool dup = false;
            for (const size_t prev : ex.record_keys) {
                if (prev == rk) {
                    dup = true;
                    break;
                }
            }
            if (dup) {
                continue;
            }
        }
        const auto ps = lambda_phase_set.find(rk);
        if (ps != lambda_phase_set.end() && ps->second != NO_PHASE_SET) {
            if (ex.phase_set == NO_PHASE_SET) {
                ex.phase_set = ps->second;
            } else if (ex.phase_set != ps->second) {
                ex.multi_phase_set = true;
            }
        }
        const auto site = lambda_site.find(rk);
        const size_t sr = site != lambda_site.end() ? site->second->run : NO_RUN;
        if (sr != NO_RUN) {
            if (ex.frame_run == NO_RUN) {
                ex.frame_run = sr;
            } else if (ex.frame_run != sr) {
                ex.multi_run = true;
            }
        }
        unordered_map<uint64_t, double> own;
        if (!lambda.empty() && calibration.temper > 0.0 && site != lambda_site.end()) {
            site_own_log_odds(*site->second, phase_flips.contains(rk), own);
        }
        ex.record_keys.push_back(rk);
        ex.site_own.push_back(std::move(own));
        ex.site_run.push_back(sr);
    }
    return ex;
}

double ReadStrandTable::read_strand_log_odds_excluding(
    const ExcludedSites& excluded, std::string_view read_name) const {
    if (lambda.empty() || calibration.temper <= 0.0) {
        return 0.0;
    }
    const auto key = (uint64_t)std::hash<std::string_view>{}(read_name);
    const auto found = lambda.find(key);
    if (found == lambda.end()) {
        return 0.0;
    }
    if (excluded.multi_phase_set || !read_strand_usable(found->second, excluded.phase_set)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const ReadLambda& rl = found->second;
    size_t sites = rl.sites;
    double rem_lambda = rl.lambda;
    std::array<ReadLambda::RunPart, 2> rem_parts = rl.run_parts;
    for (size_t i = 0; i < excluded.record_keys.size(); ++i) {
        const auto& own = excluded.site_own[i];
        const auto mine = own.find(key);
        if (mine == own.end()) {
            continue;
        }
        const double l = mine->second;
        rem_lambda -= l;
        if (sites > 0) {
            --sites;
        }
        const size_t sr = excluded.site_run[i];
        if (sr != NO_RUN && !rl.many_runs) {
            for (ReadLambda::RunPart& part : rem_parts) {
                if (part.run == sr) {
                    if (part.sites > 0) {
                        --part.sites;
                    }
                    part.lambda -= l;
                    break;
                }
            }
        }
    }
    if (sites == 0) {
        return 0.0;
    }
    if (excluded.frame_run == NO_RUN) {
        return calibration.log_odds(rem_lambda);
    }
    if (rl.many_runs) {
        return 0.0;
    }
    ReadStrand strand;
    strand.run.phase_set = rl.phase_set;
    size_t kept = 0;
    for (const ReadLambda::RunPart& part : rem_parts) {
        if (part.sites == 0) {
            continue;
        }
        ++kept;
        const size_t kept_run = strand.run.run;
        if (kept_run == NO_RUN || part.run == excluded.frame_run
            || (kept_run != excluded.frame_run
                && std::fabs(part.lambda) > std::fabs(strand.log_odds))) {
            strand.log_odds = part.lambda;
            strand.run.run = part.run;
        }
    }
    if (kept < 2) {
        strand.log_odds = rem_lambda;
    }
    const double y = calibration.log_odds(strand.log_odds);
    if (strand.run.run == NO_RUN || strand.run.run == excluded.frame_run) {
        return y;
    }
    return reoriented_log_odds(
        y, correlations.agreement(RunKey {excluded.phase_set, excluded.frame_run}, strand.run));
}

}

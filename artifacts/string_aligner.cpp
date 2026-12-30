#include <algorithm>
#include <cstring>
#include <limits>

#include <simde/x86/sse4.1.h>

#include "string_aligner.hpp"

extern "C" {
#include "wavefront/wavefront_align.h"
}

namespace vg {

namespace {

/// A cost no alignment has.
constexpr int32_t g_no_cost = 1 << 29;

/// The most cells of a band that is always traced as its costs are found.
constexpr size_t g_small_band = 1 << 16;

/// Where the cost of a cell's match state came from, in the low bits of its trace byte.
enum TraceSource : uint8_t {
    FromDiagonal = 0,
    FromInsertion = 1,
    FromLongInsertion = 2,
    FromDeletion = 3,
    FromLongDeletion = 4,
    SourceMask = 7
};

/// The bits of a trace byte that say a gap state was reached by extending the same gap.
constexpr uint8_t g_insertion_extended = 8;
constexpr uint8_t g_long_insertion_extended = 16;
constexpr uint8_t g_deletion_extended = 32;
constexpr uint8_t g_long_deletion_extended = 64;

/// Add `length` bases of `op` to the end of `runs`, joining them to a last run of the same kind.
void add_run(vector<AlignmentRun>& runs, AlignmentOp op, size_t length) {
    if (length == 0) {
        return;
    }
    if (!runs.empty() && runs.back().op == op) {
        runs.back().length += length;
    } else {
        runs.push_back(AlignmentRun{op, length});
    }
}

/// The cost of a gap state reached by opening a gap from `from_match` or extending one from
/// `from_gap`, and whether extending is the cheaper.
struct GapStep {
    int32_t cost;
    bool extended;
};

GapStep gap_step(int32_t from_match, int32_t from_gap, int32_t open, int32_t extend) {
    const int32_t opened = from_match + open + extend;
    const int32_t extended = from_gap + extend;
    if (extended < opened) {
        return {std::min(extended, g_no_cost), true};
    }
    return {std::min(opened, g_no_cost), false};
}

/**
 * The costs of the cells of one row of an alignment matrix, by column.
 *
 * Entry `j + 1` is the cost of the cell in column `j`, and entry 0 that of column -1, which no
 * alignment reaches. Every cell outside the row's range holds `g_no_cost`, so a cell of the next
 * row can read the cells above it and above to its left without testing where they lie.
 */
struct CellRow {
    vector<int32_t> match;
    vector<int32_t> deletion;
    vector<int32_t> long_deletion;
    /// The columns the row last held, from `lo` to `hi`, or none where `lo > hi`.
    size_t lo = 1;
    size_t hi = 0;

    /// Make a row for a matrix of `m` + 1 columns, holding no cell.
    explicit CellRow(size_t m)
        : match(m + 2, g_no_cost), deletion(m + 2, g_no_cost), long_deletion(m + 2, g_no_cost) {}
};

/// The cell to the left of the one to fill: its match state, and its two insertion states.
struct LeftCell {
    int32_t match = g_no_cost;
    int32_t insertion = g_no_cost;
    int32_t long_insertion = g_no_cost;
};

/// The rows and strings that one row of an alignment matrix is filled from, and where its cells go.
struct RowCells {
    /// The base of the first string that the row is of.
    char base;
    const char* b;
    const int32_t* match_up;
    const int32_t* deletion_up;
    const int32_t* long_deletion_up;
    int32_t* match;
    int32_t* deletion;
    int32_t* long_deletion;
};

/**
 * Fill the cell in column `j` of row `i`, given the cell to its left, `left`, which is set to this
 * one. Return its trace byte.
 *
 * A cell's match state comes from the cell above and to the left, then an insertion, a long
 * insertion, a deletion and a long deletion, each taken only where it is cheaper.
 */
uint8_t fill_cell(const RowCells& row, size_t i, size_t j, const StringAlignerParams& params,
                  LeftCell& left) {
    // Column 0 has no base of `b` before it.
    int32_t best = j == 0 ? (i == 0 ? 0 : g_no_cost)
                          : std::min(g_no_cost, row.match_up[j - 1]
                                                    + (row.base == row.b[j - 1] ? 0 : params.mismatch));
    uint8_t source = FromDiagonal;
    uint8_t bits = 0;
    auto take = [&](int32_t cost, TraceSource from) {
        if (cost < best) {
            best = cost;
            source = from;
        }
    };
    const GapStep insertion = gap_step(left.match, left.insertion, params.gap_open,
                                       params.gap_extend);
    left.insertion = insertion.cost;
    bits |= insertion.extended ? g_insertion_extended : 0;
    take(insertion.cost, FromInsertion);
    if (params.long_gaps) {
        const GapStep long_insertion = gap_step(left.match, left.long_insertion,
                                                params.long_gap_open, params.long_gap_extend);
        left.long_insertion = long_insertion.cost;
        bits |= long_insertion.extended ? g_long_insertion_extended : 0;
        take(long_insertion.cost, FromLongInsertion);
    }
    const GapStep deletion = gap_step(row.match_up[j], row.deletion_up[j], params.gap_open,
                                      params.gap_extend);
    row.deletion[j] = deletion.cost;
    bits |= deletion.extended ? g_deletion_extended : 0;
    take(deletion.cost, FromDeletion);
    if (params.long_gaps) {
        const GapStep long_deletion = gap_step(row.match_up[j], row.long_deletion_up[j],
                                               params.long_gap_open, params.long_gap_extend);
        row.long_deletion[j] = long_deletion.cost;
        bits |= long_deletion.extended ? g_long_deletion_extended : 0;
        take(long_deletion.cost, FromLongDeletion);
    }
    row.match[j] = best;
    left.match = best;
    return bits | source;
}

/**
 * Fill four cells of a row at a time, as `fill_cell` does, from column `j` on, as far as four are
 * left up to column `hi`. Return the first column not filled. The trace byte of column `lo` goes to
 * `traced[0]`, and so on, where `Traced`, and the long gap states are filled where `Long`.
 *
 * An insertion state is the least, over the cells to its left, of the cell's match state and the
 * gap from there. The match states of the four cells are not known yet, so they stand in it without
 * the insertions that can end there: an insertion that follows one costs more than one gap over both
 * (so this needs costs as `gaps_join` says). Every match state is the same as cell by cell. An
 * insertion state, and whether it extends one, can differ from those cell by cell only in cells
 * whose state no best alignment takes: where one gap of the other kind over the same bases is
 * cheaper. So `trace_cells`, which only follows the states taken, finds the same alignment.
 */
template<bool Traced, bool Long>
size_t fill_cells(const RowCells& row, size_t lo, size_t j, size_t hi, const StringAlignerParams& params,
                  LeftCell& left, uint8_t* traced) {
    const simde__m128i none = simde_mm_set1_epi32(g_no_cost);
    const simde__m128i base = simde_mm_set1_epi32((uint8_t)row.base);
    const simde__m128i mismatch = simde_mm_set1_epi32(params.mismatch);
    const simde__m128i open = simde_mm_set1_epi32(params.gap_open + params.gap_extend);
    const simde__m128i extend = simde_mm_set1_epi32(params.gap_extend);
    const simde__m128i extend_two = simde_mm_set1_epi32(2 * params.gap_extend);
    const simde__m128i long_open = simde_mm_set1_epi32(params.long_gap_open + params.long_gap_extend);
    const simde__m128i long_extend = simde_mm_set1_epi32(params.long_gap_extend);
    const simde__m128i long_extend_two = simde_mm_set1_epi32(2 * params.long_gap_extend);
    const simde__m128i low_bytes = simde_mm_set_epi8(-1, -1, -1, -1, -1, -1, -1, -1,
                                                     -1, -1, -1, -1, 12, 8, 4, 0);
    auto load = [](const int32_t* from) {
        return simde_mm_loadu_si128((const simde__m128i*)from);
    };
    auto store = [](int32_t* to, simde__m128i cells) {
        simde_mm_storeu_si128((simde__m128i*)to, cells);
    };
    // Four cells and the last of the four before them, moved one to the right.
    auto after = [](simde__m128i before, simde__m128i cells) {
        return simde_mm_alignr_epi8(cells, before, 12);
    };
    // The insertions into four cells, from the match states of the cells to their left, and from
    // `before`, those into the four cells before them, which are the last to come in, so that four
    // cells wait on the four before them for as little as can be. They are no more than one gap's
    // opening over `g_no_cost`.
    auto insertions = [&](simde__m128i from_match, simde__m128i before, simde__m128i opening,
                          simde__m128i one, simde__m128i two, simde__m128i each) {
        simde__m128i cells = simde_mm_add_epi32(from_match, opening);
        cells = simde_mm_min_epi32(cells, simde_mm_add_epi32(after(none, cells), one));
        cells = simde_mm_min_epi32(cells, simde_mm_add_epi32(simde_mm_alignr_epi8(cells, none, 8), two));
        return simde_mm_min_epi32(cells, simde_mm_add_epi32(simde_mm_shuffle_epi32(before, 0xFF), each));
    };
    const simde__m128i one_to_four = simde_mm_set_epi32(4, 3, 2, 1);
    const simde__m128i extend_each = simde_mm_mullo_epi32(extend, one_to_four);
    const simde__m128i long_extend_each = simde_mm_mullo_epi32(long_extend, one_to_four);
    simde__m128i match_left = simde_mm_set1_epi32(left.match);
    simde__m128i not_inserted_left = match_left;
    simde__m128i insertion_left = simde_mm_set1_epi32(left.insertion);
    simde__m128i long_insertion_left = simde_mm_set1_epi32(left.long_insertion);
    for (; j + 3 <= hi; j += 4) {
        // From the row above.
        int32_t bases;
        std::memcpy(&bases, row.b + j - 1, sizeof(bases));
        const simde__m128i same = simde_mm_cmpeq_epi32(
            simde_mm_cvtepu8_epi32(simde_mm_cvtsi32_si128(bases)), base);
        const simde__m128i diagonal = simde_mm_min_epi32(
            none, simde_mm_add_epi32(load(row.match_up + j - 1), simde_mm_andnot_si128(same, mismatch)));
        const simde__m128i up = load(row.match_up + j);
        const simde__m128i opened = simde_mm_add_epi32(up, open);
        const simde__m128i extended = simde_mm_add_epi32(load(row.deletion_up + j), extend);
        const simde__m128i deletion = simde_mm_min_epi32(none, simde_mm_min_epi32(opened, extended));
        store(row.deletion + j, deletion);
        simde__m128i not_inserted = simde_mm_min_epi32(diagonal, deletion);
        simde__m128i long_opened = none, long_extended = none, long_deletion = none;
        if constexpr (Long) {
            long_opened = simde_mm_add_epi32(up, long_open);
            long_extended = simde_mm_add_epi32(load(row.long_deletion_up + j), long_extend);
            long_deletion = simde_mm_min_epi32(none, simde_mm_min_epi32(long_opened, long_extended));
            store(row.long_deletion + j, long_deletion);
            not_inserted = simde_mm_min_epi32(not_inserted, long_deletion);
        }
        // From the left.
        const simde__m128i from_match = after(not_inserted_left, not_inserted);
        const simde__m128i insertion = insertions(from_match, insertion_left, open, extend, extend_two,
                                                  extend_each);
        simde__m128i match = simde_mm_min_epi32(not_inserted, insertion);
        simde__m128i long_insertion = none;
        if constexpr (Long) {
            long_insertion = insertions(from_match, long_insertion_left, long_open, long_extend,
                                        long_extend_two, long_extend_each);
            match = simde_mm_min_epi32(match, long_insertion);
        }
        store(row.match + j, match);
        if constexpr (Traced) {
            simde__m128i best = diagonal;
            simde__m128i trace = simde_mm_setzero_si128();
            auto take = [&](simde__m128i cost, uint8_t from) {
                trace = simde_mm_blendv_epi8(trace, simde_mm_set1_epi32(from),
                                             simde_mm_cmplt_epi32(cost, best));
                best = simde_mm_min_epi32(best, cost);
            };
            take(insertion, FromInsertion);
            if constexpr (Long) {
                take(long_insertion, FromLongInsertion);
            }
            take(deletion, FromDeletion);
            if constexpr (Long) {
                take(long_deletion, FromLongDeletion);
            }
            auto mark = [&](simde__m128i extending, simde__m128i opening, uint8_t bit) {
                trace = simde_mm_or_si128(trace, simde_mm_and_si128(
                    simde_mm_cmplt_epi32(extending, opening), simde_mm_set1_epi32(bit)));
            };
            const simde__m128i before = after(match_left, match);
            mark(simde_mm_add_epi32(after(insertion_left, insertion), extend),
                 simde_mm_add_epi32(before, open), g_insertion_extended);
            mark(extended, opened, g_deletion_extended);
            if constexpr (Long) {
                mark(simde_mm_add_epi32(after(long_insertion_left, long_insertion), long_extend),
                     simde_mm_add_epi32(before, long_open), g_long_insertion_extended);
                mark(long_extended, long_opened, g_long_deletion_extended);
            }
            const int32_t bytes = simde_mm_cvtsi128_si32(simde_mm_shuffle_epi8(trace, low_bytes));
            std::memcpy(traced + (j - lo), &bytes, sizeof(bytes));
        }
        match_left = match;
        not_inserted_left = not_inserted;
        insertion_left = insertion;
        long_insertion_left = long_insertion;
    }
    left.match = simde_mm_extract_epi32(match_left, 3);
    left.insertion = std::min(g_no_cost, simde_mm_extract_epi32(insertion_left, 3));
    left.long_insertion = std::min(g_no_cost, simde_mm_extract_epi32(long_insertion_left, 3));
    return j;
}

/// Return whether one gap costs less than two, of either kind, that follow each other over the same
/// bases, as `fill_cells` needs.
bool gaps_join(const StringAlignerParams& params) {
    return params.mismatch >= 0 && params.gap_open > 0 && params.gap_extend >= 0
           && (!params.long_gaps || (params.long_gap_open > 0 && params.long_gap_extend >= 0
                                     && params.long_gap_extend <= params.gap_extend));
}

/**
 * Fill the cells of row `i` from column `lo` to `hi` of the alignment of `a` to `b` into `here`,
 * from the row above, `above`, and write their trace bytes to `trace`, at `trace[j - trace_lo]`
 * for column `j`, if it is not null.
 */
void fill_row(const char* a, const char* b, size_t i, size_t lo, size_t hi,
              const StringAlignerParams& params, const CellRow& above, CellRow& here,
              uint8_t* trace, int64_t trace_lo) {
    // Clear what `here` held two rows ago.
    for (size_t j = here.lo; j <= here.hi; ++j) {
        here.match[j + 1] = g_no_cost;
        here.deletion[j + 1] = g_no_cost;
        here.long_deletion[j + 1] = g_no_cost;
    }
    here.lo = lo;
    here.hi = hi;
    const RowCells row{.base = i > 0 ? a[i - 1] : (char)0, .b = b,
                       .match_up = above.match.data() + 1,
                       .deletion_up = above.deletion.data() + 1,
                       .long_deletion_up = above.long_deletion.data() + 1,
                       .match = here.match.data() + 1, .deletion = here.deletion.data() + 1,
                       .long_deletion = here.long_deletion.data() + 1};
    LeftCell left;
    // The trace byte of column `lo` is at the start of the row's.
    uint8_t* traced = trace != nullptr ? trace + ((int64_t)lo - trace_lo) : nullptr;
    size_t j = lo;
    auto fill_one = [&]() {
        const uint8_t bits = fill_cell(row, i, j, params, left);
        if (traced != nullptr) {
            traced[j - lo] = bits;
        }
        ++j;
    };
    if (j == 0) {
        fill_one();
    }
    if (gaps_join(params)) {
        if (traced != nullptr) {
            j = params.long_gaps ? fill_cells<true, true>(row, lo, j, hi, params, left, traced)
                                 : fill_cells<true, false>(row, lo, j, hi, params, left, traced);
        } else {
            j = params.long_gaps ? fill_cells<false, true>(row, lo, j, hi, params, left, nullptr)
                                 : fill_cells<false, false>(row, lo, j, hi, params, left, nullptr);
        }
    }
    while (j <= hi) {
        fill_one();
    }
}

/**
 * Fill the band of diagonals `low` to `high` of the alignment of `a` to `b`.
 *
 * The diagonal of a cell is the number of bases of `b` before it minus the number of bases of
 * `a`. The band holds diagonal 0 and the diagonal of the last cell.
 *
 * @param trace If not null, set to one byte for each cell of each row of the band, which
 * `trace_back` reads.
 * @return The cost of the best alignment in the band.
 */
int32_t fill_band(const char* a, size_t n, const char* b, size_t m, int64_t low, int64_t high,
                  const StringAlignerParams& params, vector<uint8_t>* trace) {
    const size_t width = (size_t)(high - low + 1);
    if (trace != nullptr) {
        trace->assign((n + 1) * width, 0);
    }
    CellRow above(m);
    CellRow here(m);
    for (size_t i = 0; i <= n; ++i) {
        // The cells of the row that lie in the band and in the matrix.
        const int64_t row_lo = (int64_t)i + low;
        const auto lo = (size_t)std::max<int64_t>(0, row_lo);
        const auto hi = (size_t)std::min<int64_t>((int64_t)m, (int64_t)i + high);
        fill_row(a, b, i, lo, hi, params, above, here,
                 trace != nullptr ? trace->data() + i * width : nullptr, row_lo);
        std::swap(above, here);
    }
    return above.match[m + 1];
}

/// Trace the best alignment whose cells were traced in `trace` back from the last cell, where
/// `cell` gives the index in `trace` of cell (i, j), and return its runs, last first.
template<typename CellIndex>
vector<AlignmentRun> trace_cells(const vector<uint8_t>& trace, const char* a, size_t n,
                                 const char* b, size_t m, const CellIndex& cell) {
    vector<AlignmentRun> runs;
    // `state` is the state the alignment is in at cell (i, j).
    size_t i = n;
    size_t j = m;
    uint8_t state = FromDiagonal;
    while (i > 0 || j > 0) {
        const uint8_t traced = trace[cell(i, j)];
        if (state == FromDiagonal) {
            state = traced & SourceMask;
            if (state == FromDiagonal) {
                add_run(runs, a[i - 1] == b[j - 1] ? AlignmentOp::Match : AlignmentOp::Mismatch,
                        1);
                --i;
                --j;
            }
        } else if (state == FromInsertion || state == FromLongInsertion) {
            const uint8_t bit = state == FromInsertion ? g_insertion_extended
                                                       : g_long_insertion_extended;
            add_run(runs, AlignmentOp::Insertion, 1);
            --j;
            state = (traced & bit) ? state : (uint8_t)FromDiagonal;
        } else {
            const uint8_t bit = state == FromDeletion ? g_deletion_extended
                                                      : g_long_deletion_extended;
            add_run(runs, AlignmentOp::Deletion, 1);
            --i;
            state = (traced & bit) ? state : (uint8_t)FromDiagonal;
        }
    }
    return runs;
}

/// Trace the best alignment in the band whose cells `fill_band` traced in `trace` back from the
/// last cell, and return its runs, last first.
vector<AlignmentRun> trace_back(const vector<uint8_t>& trace, const char* a, size_t n,
                                const char* b, size_t m, int64_t low, int64_t high) {
    const size_t width = (size_t)(high - low + 1);
    return trace_cells(trace, a, n, b, m, [&](size_t i, size_t j) {
        return i * width + (size_t)((int64_t)j - (int64_t)i - low);
    });
}

/// The diagonals of a band.
struct Band {
    int64_t low;
    int64_t high;

    /// Return the number of cells the band has in a matrix of `n` + 1 rows, or the largest
    /// number if it does not fit one.
    size_t cells(size_t n) const {
        const auto width = (size_t)(high - low + 1);
        const size_t most = std::numeric_limits<size_t>::max();
        return width > most / (n + 1) ? most : width * (n + 1);
    }
};

/// Return the band of `reach` diagonals on each side of those between the two corners of the
/// matrix of `n` by `m` bases, cut to the diagonals the matrix has.
Band band_of(size_t n, size_t m, size_t reach) {
    const int64_t end = (int64_t)m - (int64_t)n;
    const auto side = (int64_t)std::min(reach, n + m);
    return Band{std::max(std::min<int64_t>(0, end) - side, -(int64_t)n),
                std::min(std::max<int64_t>(0, end) + side, (int64_t)m)};
}

/**
 * Return the least an alignment that leaves `band` can cost, or the largest number if the band
 * holds the whole matrix.
 *
 * An alignment that leaves the band above inserts enough bases to reach the first diagonal past
 * it, and deletes enough to come back to the last cell. One that leaves it below deletes and
 * then inserts. The gaps cost at least what one gap of each total length costs.
 */
int64_t cost_outside(const Band& band, size_t n, size_t m, const StringAlignerParams& params) {
    const int64_t end = (int64_t)m - (int64_t)n;
    int64_t outside = std::numeric_limits<int64_t>::max();
    if (band.high < (int64_t)m) {
        outside = std::min(outside, params.gap_cost((size_t)(band.high + 1))
                                        + params.gap_cost((size_t)(band.high + 1 - end)));
    }
    if (band.low > -(int64_t)n) {
        outside = std::min(outside, params.gap_cost((size_t)(1 - band.low))
                                        + params.gap_cost((size_t)(end - band.low + 1)));
    }
    return outside;
}

}

namespace {

/// The wavefront aligners of one thread: one for each set of costs it has aligned with.
struct WavefrontAligners {
    struct Entry {
        StringAlignerParams params;
        wavefront_aligner_t* aligner;
    };
    vector<Entry> entries;

    ~WavefrontAligners() {
        for (const Entry& entry : entries) {
            wavefront_aligner_delete(entry.aligner);
        }
    }

    /// Return the aligner with the costs of `params`.
    wavefront_aligner_t* with(const StringAlignerParams& params) {
        for (const Entry& entry : entries) {
            const StringAlignerParams& has = entry.params;
            if (has.mismatch == params.mismatch && has.gap_open == params.gap_open
                && has.gap_extend == params.gap_extend && has.long_gaps == params.long_gaps
                && (!has.long_gaps || (has.long_gap_open == params.long_gap_open
                                       && has.long_gap_extend == params.long_gap_extend))) {
                return entry.aligner;
            }
        }
        wavefront_aligner_attr_t attributes = wavefront_aligner_attr_default;
        attributes.alignment_scope = compute_alignment;
        attributes.alignment_form.span = alignment_end2end;
        attributes.heuristic.strategy = wf_heuristic_none;
        // The bidirectional aligner keeps memory in proportion to the cost of the alignment.
        attributes.memory_mode = wavefront_memory_ultralow;
        if (params.long_gaps) {
            attributes.distance_metric = gap_affine_2p;
            attributes.affine2p_penalties.match = 0;
            attributes.affine2p_penalties.mismatch = params.mismatch;
            attributes.affine2p_penalties.gap_opening1 = params.gap_open;
            attributes.affine2p_penalties.gap_extension1 = params.gap_extend;
            attributes.affine2p_penalties.gap_opening2 = params.long_gap_open;
            attributes.affine2p_penalties.gap_extension2 = params.long_gap_extend;
        } else {
            attributes.distance_metric = gap_affine;
            attributes.affine_penalties.match = 0;
            attributes.affine_penalties.mismatch = params.mismatch;
            attributes.affine_penalties.gap_opening = params.gap_open;
            attributes.affine_penalties.gap_extension = params.gap_extend;
        }
        entries.push_back({params, wavefront_aligner_new(&attributes)});
        return entries.back().aligner;
    }
};

/// Align all of `first` to all of `second` with the wavefront algorithm, which takes time and
/// memory in proportion to the cost of the alignment and not to the lengths of the strings.
optional<StringAlignment> align_wavefront(const string& first, const string& second,
                                          const StringAlignerParams& params) {
    StringAlignment alignment;
    if (first.empty() || second.empty()) {
        add_run(alignment.runs, AlignmentOp::Deletion, first.size());
        add_run(alignment.runs, AlignmentOp::Insertion, second.size());
        alignment.cost = params.gap_cost(first.size() + second.size());
        return alignment;
    }
    thread_local WavefrontAligners aligners;
    wavefront_aligner_t* aligner = aligners.with(params);
    // The aligner stops at a score. Its two directions can meet a little past the cost of the
    // alignment, by no more than the costs of opening gaps and of one step, so the score it
    // stops at is that much more than `max_cost`.
    const int64_t slack = 2 * ((int64_t)params.gap_open
                               + (params.long_gaps ? (int64_t)params.long_gap_open : 0)
                               + std::max<int64_t>(params.mismatch,
                                                   params.gap_open + params.gap_extend))
                          + 2;
    wavefront_aligner_set_max_alignment_steps(
        aligner, params.max_cost < 0
                     ? std::numeric_limits<int>::max()
                     : (int)std::min<int64_t>(std::numeric_limits<int>::max(),
                                              params.max_cost + slack));
    if (wavefront_align(aligner, first.data(), (int)first.size(), second.data(),
                        (int)second.size()) != WF_STATUS_ALG_COMPLETED) {
        return std::nullopt;
    }
    const cigar_t& cigar = *aligner->cigar;
    for (int i = cigar.begin_offset; i < cigar.end_offset; ++i) {
        const char op = cigar.operations[i];
        add_run(alignment.runs,
                op == 'M' ? AlignmentOp::Match
                          : op == 'X' ? AlignmentOp::Mismatch
                                      : op == 'I' ? AlignmentOp::Insertion
                                                  : AlignmentOp::Deletion,
                1);
    }
    for (const AlignmentRun& run : alignment.runs) {
        if (run.op == AlignmentOp::Mismatch) {
            alignment.cost += (int64_t)params.mismatch * (int64_t)run.length;
        } else if (run.op != AlignmentOp::Match) {
            alignment.cost += params.gap_cost(run.length);
        }
    }
    return alignment;
}

}

int64_t StringAlignerParams::gap_cost(size_t length) const {
    if (length == 0) {
        return 0;
    }
    const int64_t cost = gap_open + (int64_t)gap_extend * (int64_t)length;
    if (!long_gaps) {
        return cost;
    }
    return std::min(cost, long_gap_open + (int64_t)long_gap_extend * (int64_t)length);
}

optional<StringAlignment> align_global(const string& first, const string& second,
                                       const StringAlignerParams& params) {
    if (params.wavefront) {
        return align_wavefront(first, second, params);
    }
    // Some best alignment matches the bases the strings share at their starts, and then those
    // they share at their ends, so only what lies between needs a band.
    size_t prefix = 0;
    while (prefix < first.size() && prefix < second.size() && first[prefix] == second[prefix]) {
        ++prefix;
    }
    size_t suffix = 0;
    while (suffix < first.size() - prefix && suffix < second.size() - prefix
           && first[first.size() - 1 - suffix] == second[second.size() - 1 - suffix]) {
        ++suffix;
    }
    const size_t n = first.size() - prefix - suffix;
    const size_t m = second.size() - prefix - suffix;

    StringAlignment result;
    add_run(result.runs, AlignmentOp::Match, prefix);
    if (n == 0 || m == 0) {
        add_run(result.runs, n == 0 ? AlignmentOp::Insertion : AlignmentOp::Deletion,
                std::max(n, m));
        result.cost = params.gap_cost(std::max(n, m));
        add_run(result.runs, AlignmentOp::Match, suffix);
        return result;
    }

    const char* a = first.data() + prefix;
    const char* b = second.data() + prefix;
    vector<uint8_t> trace;
    // The least cost of any alignment, once a band wide enough to show it has been filled.
    optional<int64_t> least;
    int64_t narrower_cost = -1;
    for (size_t reach = std::max<size_t>(params.first_band, 1);; reach *= 2) {
        const Band band = band_of(n, m, reach);
        if (band.cells(n) > params.max_cells) {
            return std::nullopt;
        }
        // A trace takes as long again as the costs, and a byte for each cell, so a band is traced
        // with its costs only where it is small, or where its alignment is sure to be taken: it
        // costs no more than that of the narrower band, which is no more than leaving this one.
        const int64_t outside = cost_outside(band, n, m, params);
        const bool traced = band.cells(n) <= g_small_band
                            || (narrower_cost >= 0 && narrower_cost <= outside);
        const int64_t cost = fill_band(a, n, b, m, band.low, band.high, params,
                                       traced ? &trace : nullptr);
        if (!least && cost > outside && cost == narrower_cost) {
            // Doubling the band found nothing cheaper, so this is likely the least cost. Fill,
            // without tracing, the narrowest band that an alignment of this cost cannot leave.
            // The best alignment in that band is the best of all.
            size_t enough = reach;
            size_t too_few = reach;
            while (cost_outside(band_of(n, m, enough), n, m, params) < cost) {
                too_few = enough;
                enough *= 2;
            }
            while (enough - too_few > 1) {
                const size_t middle = too_few + (enough - too_few) / 2;
                (cost_outside(band_of(n, m, middle), n, m, params) < cost ? too_few : enough) =
                    middle;
            }
            const Band proof = band_of(n, m, enough);
            if (proof.cells(n) > params.max_work) {
                return std::nullopt;
            }
            least = fill_band(a, n, b, m, proof.low, proof.high, params, nullptr);
        }
        if (cost <= outside || (least && cost == *least)) {
            if (!traced) {
                fill_band(a, n, b, m, band.low, band.high, params, &trace);
            }
            const vector<AlignmentRun> middle = trace_back(trace, a, n, b, m, band.low,
                                                           band.high);
            for (size_t r = middle.size(); r-- > 0;) {
                add_run(result.runs, middle[r].op, middle[r].length);
            }
            add_run(result.runs, AlignmentOp::Match, suffix);
            result.cost = cost;
            result.band = reach;
            return result;
        }
        narrower_cost = cost;
    }
}

optional<StringAlignment> align_guided(const string& first, const string& second,
                                       const vector<vector<pair<size_t, size_t>>>& guides,
                                       size_t margin, const StringAlignerParams& params) {
    // As `align_global` does, match the bases the two share at their starts and then at their
    // ends, and align only what lies between.
    size_t prefix = 0;
    while (prefix < first.size() && prefix < second.size() && first[prefix] == second[prefix]) {
        ++prefix;
    }
    size_t suffix = 0;
    while (suffix < first.size() - prefix && suffix < second.size() - prefix
           && first[first.size() - 1 - suffix] == second[second.size() - 1 - suffix]) {
        ++suffix;
    }
    const size_t n = first.size() - prefix - suffix;
    const size_t m = second.size() - prefix - suffix;
    StringAlignment result;
    add_run(result.runs, AlignmentOp::Match, prefix);
    if (n == 0 || m == 0) {
        add_run(result.runs, n == 0 ? AlignmentOp::Insertion : AlignmentOp::Deletion,
                std::max(n, m));
        result.cost = params.gap_cost(std::max(n, m));
        add_run(result.runs, AlignmentOp::Match, suffix);
        return result;
    }
    // Each row's cells are the columns that the bands of each guide's corners hold in it, and
    // those between. The band of two corners that follow each other holds the rows from the one
    // to the other, and the diagonals from the one's to the other's, each widened by `margin`.
    vector<size_t> lo(n + 1, m);
    vector<size_t> hi(n + 1, 0);
    const vector<vector<pair<size_t, size_t>>> unguided(1);
    for (const vector<pair<size_t, size_t>>& corners : guides.empty() ? unguided : guides) {
        // The corners in what lies between, from its first cell to its last, never going back in
        // either string.
        vector<pair<size_t, size_t>> at{{0, 0}};
        for (const auto& [i, j] : corners) {
            at.emplace_back(std::clamp(i > prefix ? i - prefix : 0, at.back().first, n),
                            std::clamp(j > prefix ? j - prefix : 0, at.back().second, m));
        }
        at.emplace_back(n, m);
        for (size_t e = 0; e + 1 < at.size(); ++e) {
            const int64_t from = (int64_t)at[e].second - (int64_t)at[e].first;
            const int64_t to = (int64_t)at[e + 1].second - (int64_t)at[e + 1].first;
            const int64_t low = std::min(from, to) - (int64_t)margin;
            const int64_t high = std::max(from, to) + (int64_t)margin;
            const size_t top = at[e].first > margin ? at[e].first - margin : 0;
            const size_t bottom = std::min(n, at[e + 1].first + margin);
            for (size_t i = top; i <= bottom; ++i) {
                lo[i] = std::min(lo[i], (size_t)std::clamp<int64_t>((int64_t)i + low, 0,
                                                                    (int64_t)m));
                hi[i] = std::max(hi[i], (size_t)std::clamp<int64_t>((int64_t)i + high, 0,
                                                                    (int64_t)m));
            }
        }
    }
    // Where each row's cells start in the trace.
    vector<size_t> start(n + 2, 0);
    for (size_t i = 0; i <= n; ++i) {
        start[i + 1] = start[i] + (hi[i] - lo[i] + 1);
    }
    if (start[n + 1] > params.max_cells) {
        return std::nullopt;
    }
    const char* a = first.data() + prefix;
    const char* b = second.data() + prefix;
    vector<uint8_t> trace(start[n + 1]);
    CellRow above(m);
    CellRow here(m);
    for (size_t i = 0; i <= n; ++i) {
        fill_row(a, b, i, lo[i], hi[i], params, above, here, trace.data() + start[i],
                 (int64_t)lo[i]);
        std::swap(above, here);
    }
    result.cost = above.match[m + 1];
    const vector<AlignmentRun> runs = trace_cells(trace, a, n, b, m, [&](size_t i, size_t j) {
        return start[i] + (j - lo[i]);
    });
    for (size_t r = runs.size(); r-- > 0;) {
        add_run(result.runs, runs[r].op, runs[r].length);
    }
    add_run(result.runs, AlignmentOp::Match, suffix);
    return result;
}

void left_align_gaps(const string& first, const string& second, vector<AlignmentRun>& runs,
                     bool keep_first) {
    // One operation for each column of the alignment.
    vector<AlignmentOp> columns;
    for (const AlignmentRun& run : runs) {
        columns.insert(columns.end(), run.length, run.op);
    }
    const size_t floor = keep_first ? 1 : 0;
    // The numbers of bases of the two strings before the column.
    size_t i = 0;
    size_t j = 0;
    for (size_t c = 0; c < columns.size();) {
        const AlignmentOp op = columns[c];
        size_t end = c + 1;
        while (end < columns.size() && columns[end] == op) {
            ++end;
        }
        const size_t length = end - c;
        if (op == AlignmentOp::Match || op == AlignmentOp::Mismatch) {
            i += length;
            j += length;
            c = end;
            continue;
        }
        // Move the gap left while the base before it is matched and ends the gap as well.
        const string& gapped = op == AlignmentOp::Insertion ? second : first;
        size_t at = op == AlignmentOp::Insertion ? j : i;
        size_t start = c;
        while (start > floor && columns[start - 1] == AlignmentOp::Match
               && gapped[at - 1] == gapped[at + length - 1]) {
            columns[start - 1] = op;
            columns[start + length - 1] = AlignmentOp::Match;
            --start;
            --at;
        }
        // The matched bases the gap moved past now come after it, still before column `end`.
        (op == AlignmentOp::Insertion ? j : i) += length;
        c = end;
    }
    runs.clear();
    for (const AlignmentOp op : columns) {
        add_run(runs, op, 1);
    }
}

}

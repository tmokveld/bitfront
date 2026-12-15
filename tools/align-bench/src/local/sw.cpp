// Single-pair calls only. Keep each library's native result through validation;
// timed calls construct and destroy it without translating the path.
#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <string_view>
#include <vector>
#ifdef BF_SEQAN3
#include <seqan3/alignment/configuration/all.hpp>
#include <seqan3/alignment/pairwise/align_pairwise.hpp>
#include <seqan3/alignment/scoring/nucleotide_scoring_scheme.hpp>
#include <seqan3/alphabet/nucleotide/dna15.hpp>
#endif
#ifdef BF_SSW
#include <ssw.h>
#endif

namespace {
// Replay on the original bytes, not the library's substitution matrix or
// reported score. Both coordinates must reach their claimed exclusive ends.
struct Replay {
    std::string_view q, t;
    const int32_t *cost;
    size_t i, j;
    int64_t score = 0;
    char previous = 0;

    bool column(char op) {
        if ((op != 'D' && i >= q.size()) || (op != 'I' && j >= t.size())) return false;
        if (op == 'M') score += q[i] == t[j] ? cost[0] : -cost[1];
        else if (op == 'I' || op == 'D') score -= cost[3] + (op == previous ? 0 : cost[2]);
        else return false;
        i += op != 'D';
        j += op != 'I';
        previous = op;
        return true;
    }
};
} // namespace

#ifdef BF_SEQAN3
extern "C" int32_t bf_seqan3(const char *q, size_t n, const char *t, size_t m,
                              const int32_t *c, bool trace, bool verify) noexcept {
    namespace cfg = seqan3::align_cfg;
    // dna15 maps X to N, distinct from Y and the four generated DNA bases.
    auto encode = [](std::string_view bytes) {
        seqan3::dna15_vector dna(bytes.size());
        for (size_t i = 0; i < bytes.size(); ++i) dna[i].assign_char(bytes[i]);
        return dna;
    };
    auto query = encode({q, n}), target = encode({t, m});
    auto config = cfg::method_local{} | cfg::output_score{}
        | cfg::scoring_scheme{seqan3::nucleotide_scoring_scheme<int32_t>{
            seqan3::match_score{c[0]}, seqan3::mismatch_score{-c[1]}}}
        | cfg::gap_cost_affine{cfg::open_score{-c[2]}, cfg::extension_score{-c[3]}};
    auto pair = std::tie(query, target);
    if (!trace) {
        auto results = seqan3::align_pairwise(pair, config);
        return (*results.begin()).score();
    }
    auto results = seqan3::align_pairwise(pair, config | cfg::output_alignment{}
        | cfg::output_begin_position{} | cfg::output_end_position{});
    auto const &hit = *results.begin();
    if (verify) {
        Replay check{{q, n}, {t, m}, c, hit.sequence1_begin_position(), hit.sequence2_begin_position()};
        auto const &[a, b] = hit.alignment();
        if (a.size() != b.size()) return -1;
        auto it = b.begin();
        for (auto x : a) {
            const bool gap1 = seqan3::to_char(x) == '-', gap2 = seqan3::to_char(*it++) == '-';
            if ((gap1 && gap2) || !check.column(gap1 ? 'D' : gap2 ? 'I' : 'M')) return -1;
        }
        if (check.i != hit.sequence1_end_position() || check.j != hit.sequence2_end_position()
            || check.score != hit.score()) return -1;
    }
    return hit.score();
}
#endif

#ifdef BF_SSW
extern "C" int32_t bf_ssw(const char *q, size_t n, const char *t, size_t m,
                           const int32_t *c, bool trace, bool verify) noexcept {
    static constexpr auto ranks = [] {
        std::array<int8_t, 256> table{};
        for (int i = 0; i < 6; ++i) table["ACGTXY"[i]] = i;
        return table;
    }();
    std::vector<int8_t> bases(n + m);
    for (size_t i = 0; i < n; ++i) bases[i] = ranks[static_cast<uint8_t>(q[i])];
    for (size_t i = 0; i < m; ++i) bases[n + i] = ranks[static_cast<uint8_t>(t[i])];
    int8_t matrix[36];
    for (int i = 0; i < 36; ++i) matrix[i] = i % 7 == 0 ? c[0] : -c[1];
    // Word profile, not a saturating byte pass. SSW's opening replaces the
    // first extension; flag 0 skips traceback, flag 1 always requests CIGAR.
    std::unique_ptr<s_profile, decltype(&init_destroy)> profile{
        ssw_init(bases.data(), n, matrix, 6, 1), init_destroy};
    if (!profile) return -1;
    std::unique_ptr<s_align, decltype(&align_destroy)> hit{
        ssw_align(profile.get(), bases.data() + n, m, c[2] + c[3], c[3], trace, 0, 0,
                  std::max<int32_t>(15, n / 2)), align_destroy};
    if (!hit || hit->flag != 0) return -1;
    if (verify && trace && hit->score1 > 0) {
        if (!hit->cigar || hit->cigarLen <= 0 || hit->read_begin1 < 0 || hit->ref_begin1 < 0) return -1;
        Replay check{{q, n}, {t, m}, c, size_t(hit->read_begin1), size_t(hit->ref_begin1)};
        for (int i = 0; i < hit->cigarLen; ++i) {
            auto word = hit->cigar[i];
            if ((word & 15) > 2 || !cigar_int_to_len(word)) return -1;
            for (uint32_t j = 0; j < cigar_int_to_len(word); ++j)
                if (!check.column(cigar_int_to_op(word))) return -1;
        }
        if (check.i != size_t(hit->read_end1 + 1) || check.j != size_t(hit->ref_end1 + 1)
            || check.score != hit->score1) return -1;
    }
    return hit->score1;
}
#endif

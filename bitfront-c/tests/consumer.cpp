#include <bitfront.h>
#include <atomic>
#include <cstring>
#include <string>
#include <thread>
#include <type_traits>
#include "check.h"

// Check the installed declarations before redeclaring them with C linkage.
#define V1(result, name, args) \
    static_assert(std::is_same_v<decltype(&name), result (*) args>, #name); \
    extern "C" result name args;
#include "v1.inc"
#undef V1

static_assert(std::is_same_v<bitfront_status, int32_t>);
static_assert(!std::is_same_v<bitfront_searcher, bitfront_results>);
#define CONSTANT(name, value) static_assert(BITFRONT_##name == (value) && \
    std::is_same_v<decltype(BITFRONT_##name), decltype(value)>, #name)
CONSTANT(ABI_VERSION, 1u);
CONSTANT(OK, 0);
CONSTANT(MISS, 1);
CONSTANT(INVALID_ARGUMENT, -1);
CONSTANT(INVALID_OPTIONS, -2);
CONSTANT(OVERFLOW, -3);
CONSTANT(INVALID_PATTERN, -4);
CONSTANT(OUT_OF_RANGE, -5);
CONSTANT(PANIC, -6);
CONSTANT(GLOBAL, 0u);
CONSTANT(PREFIX, 1u);
CONSTANT(SUFFIX, 2u);
CONSTANT(INFIX, 3u);
CONSTANT(LOCAL, 4u);
CONSTANT(ENDS_FREE, 5u);
CONSTANT(UNIT, 0u);
CONSTANT(AFFINE, 1u);
CONSTANT(TWO_PIECE, 2u);
CONSTANT(IUPAC, 0u);
CONSTANT(DNA, 1u);
CONSTANT(LITERAL, 2u);
CONSTANT(MINIMA, 0u);
CONSTANT(BEST, 1u);
CONSTANT(ALL, 2u);
CONSTANT(ALIGNMENTS, 3u);
CONSTANT(STRANDS_AUTO, 0u);
CONSTANT(STRANDS_FORWARD, 1u);
CONSTANT(STRANDS_BOTH, 2u);
CONSTANT(FORWARD, 1);
CONSTANT(REVERSE, -1);
#undef CONSTANT

// Only the two size-tagged options records may grow, and only at the tail.
#define LAYOUT(type, size) static_assert(sizeof(type) size && alignof(type) == 8 && \
    std::is_standard_layout_v<type> && std::is_trivially_copyable_v<type>, #type)
#define FIELD(type, member, offset, kind) static_assert(offsetof(type, member) == offset && \
    std::is_same_v<decltype(type::member), kind>, #type "." #member)
LAYOUT(bitfront_bytes, == 16);
FIELD(bitfront_bytes, data, 0, const uint8_t *);
FIELD(bitfront_bytes, len, 8, size_t);
LAYOUT(bitfront_options, >= 104);
FIELD(bitfront_options, struct_size, 0, uint32_t);
FIELD(bitfront_options, mode, 4, uint32_t);
FIELD(bitfront_options, scoring, 8, uint32_t);
FIELD(bitfront_options, has_cutoff, 12, uint32_t);
FIELD(bitfront_options, cutoff, 16, uint64_t);
FIELD(bitfront_options, reward, 24, uint64_t);
FIELD(bitfront_options, mismatch, 32, uint64_t);
FIELD(bitfront_options, gap_open, 40, uint64_t);
FIELD(bitfront_options, gap_extend, 48, uint64_t);
FIELD(bitfront_options, second_gap_open, 56, uint64_t);
FIELD(bitfront_options, second_gap_extend, 64, uint64_t);
FIELD(bitfront_options, query_prefix, 72, size_t);
FIELD(bitfront_options, query_suffix, 80, size_t);
FIELD(bitfront_options, target_prefix, 88, size_t);
FIELD(bitfront_options, target_suffix, 96, size_t);
LAYOUT(bitfront_search_options, >= 32);
FIELD(bitfront_search_options, struct_size, 0, uint32_t);
FIELD(bitfront_search_options, alphabet, 4, uint32_t);
FIELD(bitfront_search_options, mode, 8, uint32_t);
FIELD(bitfront_search_options, strands, 12, uint32_t);
FIELD(bitfront_search_options, ignore_case, 16, uint32_t);
FIELD(bitfront_search_options, max_n_frac, 20, float);
FIELD(bitfront_search_options, max_distance, 24, uint64_t);
LAYOUT(bitfront_location, == 40);
FIELD(bitfront_location, score, 0, uint64_t);
FIELD(bitfront_location, query_start, 8, size_t);
FIELD(bitfront_location, query_end, 16, size_t);
FIELD(bitfront_location, target_start, 24, size_t);
FIELD(bitfront_location, target_end, 32, size_t);
LAYOUT(bitfront_score_result, == 16);
FIELD(bitfront_score_result, score, 0, uint64_t);
FIELD(bitfront_score_result, status, 8, bitfront_status);
FIELD(bitfront_score_result, reserved, 12, uint32_t);
LAYOUT(bitfront_hit, == 80);
FIELD(bitfront_hit, location, 0, bitfront_location);
FIELD(bitfront_hit, pattern_index, 40, size_t);
FIELD(bitfront_hit, text_index, 48, size_t);
FIELD(bitfront_hit, strand, 56, int32_t);
FIELD(bitfront_hit, reserved, 60, uint32_t);
FIELD(bitfront_hit, cigar, 64, const char *);
FIELD(bitfront_hit, cigar_len, 72, size_t);
#undef FIELD
#undef LAYOUT

static bitfront_bytes bytes(const std::string &s) {
    return {reinterpret_cast<const uint8_t *>(s.data()), s.size()};
}

int main() {
    const std::string pattern("X\0", 2);
    const bitfront_bytes needle = bytes(pattern);
    bitfront_search_options options;
    CHECK(bitfront_search_options_init(&options, sizeof options) == BITFRONT_OK);
    options.alphabet = BITFRONT_LITERAL;
    bitfront_searcher *panel;
    bitfront_results *shared;
    CHECK(bitfront_searcher_new(&needle, 1, &options, &panel) == BITFRONT_OK);
    CHECK(bitfront_search(panel, bytes(pattern + "-" + pattern), &shared) == BITFRONT_OK);
    CHECK(bitfront_results_count(shared) == 2);

    constexpr unsigned workers = 4;
    std::atomic<unsigned> ready{0};
    std::thread threads[workers];
    for (unsigned i = 0; i < workers; ++i) {
        threads[i] = std::thread([&, i] {
            const std::string query(65 + i, 'q');
            const std::string target = query + std::string(i, '!') + pattern;
            const auto cigar = std::to_string(query.size()) + "=" + std::to_string(i + 2) + "D";
            ++ready;
            while (ready.load() < workers) std::this_thread::yield();
            for (unsigned k = 0; k < 64; ++k) {
                bitfront_results *alignment, *hits;
                bitfront_hit row;
                CHECK(bitfront_align(bytes(query), bytes(target), nullptr, &alignment) == BITFRONT_OK);
                CHECK(bitfront_results_get(alignment, 0, &row) == BITFRONT_OK);
                CHECK(row.location.score == i + 2 && row.cigar && cigar == row.cigar);
                bitfront_results_free(alignment);

                CHECK(bitfront_results_get(shared, k % 2, &row) == BITFRONT_OK);
                CHECK(row.location.target_start == 3 * (k % 2));
                const char *borrowed = row.cigar;
                uint32_t present;
                CHECK(bitfront_contains(panel, bytes(k % 2 ? target : query), &present) == BITFRONT_OK);
                CHECK(present == k % 2);
                CHECK(bitfront_search(panel, bytes(target), &hits) == BITFRONT_OK);
                CHECK(bitfront_results_count(hits) == 1);
                CHECK(bitfront_results_get(hits, 0, &row) == BITFRONT_OK);
                CHECK(row.location.target_start == query.size() + i);
                bitfront_results_free(hits);
                CHECK(borrowed && !std::strcmp(borrowed, "2="));
            }
        });
    }
    for (auto &thread : threads) thread.join();
    bitfront_searcher_free(panel);
    bitfront_results_free(shared);
}

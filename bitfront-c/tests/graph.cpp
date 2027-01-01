#include <bitfront.h>
#include <array>
#include <cstring>
#include <thread>
#include <type_traits>
#include "check.h"

static_assert(!std::is_same_v<bitfront_graph, bitfront_graph_results>);
static_assert(!std::is_same_v<bitfront_results, bitfront_graph_results>);
static_assert(BITFRONT_GRAPH_SOURCE == 0 && BITFRONT_GRAPH_SINK == SIZE_MAX);

#define RECORD(type, bytes) static_assert(sizeof(type) == bytes && alignof(type) == 8)
#define FIELD(type, field, offset, kind) \
    static_assert(offsetof(type, field) == offset && std::is_same_v<decltype(type::field), kind>)

RECORD(bitfront_graph_node, 16);
FIELD(bitfront_graph_node, id, 0, size_t);
FIELD(bitfront_graph_node, byte, 8, uint8_t);
RECORD(bitfront_graph_edge, 16);
FIELD(bitfront_graph_edge, from, 0, size_t);
FIELD(bitfront_graph_edge, to, 8, size_t);
RECORD(bitfront_graph_bound, 16);
FIELD(bitfront_graph_bound, cutoff, 0, uint64_t);
FIELD(bitfront_graph_bound, has_cutoff, 8, uint32_t);
FIELD(bitfront_graph_bound, reserved, 12, uint32_t);
RECORD(bitfront_graph_score_result, 16);
FIELD(bitfront_graph_score_result, score, 0, uint64_t);
FIELD(bitfront_graph_score_result, status, 8, bitfront_status);
FIELD(bitfront_graph_score_result, strand, 12, int32_t);
static_assert(BITFRONT_STRANDS_FORWARD == 1 && BITFRONT_STRANDS_BOTH == 2 && BITFRONT_STRANDS_REVERSE == 3);
static_assert(BITFRONT_FORWARD == 1 && BITFRONT_REVERSE == -1);
RECORD(bitfront_graph_hit, 72);
FIELD(bitfront_graph_hit, score, 0, uint64_t);
FIELD(bitfront_graph_hit, query_start, 8, size_t);
FIELD(bitfront_graph_hit, query_end, 16, size_t);
FIELD(bitfront_graph_hit, start_cut, 24, size_t);
FIELD(bitfront_graph_hit, end_cut, 32, size_t);
FIELD(bitfront_graph_hit, walk_len, 40, size_t);
FIELD(bitfront_graph_hit, run_count, 48, size_t);
FIELD(bitfront_graph_hit, cigar, 56, const char *);
FIELD(bitfront_graph_hit, cigar_len, 64, size_t);
RECORD(bitfront_graph_run, 16);
FIELD(bitfront_graph_run, len, 0, size_t);
FIELD(bitfront_graph_run, op, 8, uint32_t);
FIELD(bitfront_graph_run, reserved, 12, uint32_t);

static bitfront_graph *target() {
    bitfront_graph *g;
    const bitfront_graph_node nodes[] = {{SIZE_MAX-1, 0}, {2, 255}, {77, 'G'}};
    const bitfront_graph_edge edges[] = {
        {0, SIZE_MAX-1}, {SIZE_MAX-1, 77}, {77, 2}, {SIZE_MAX-1, 2}, {2, SIZE_MAX}
    };
    CHECK(bitfront_graph_new(nodes, 3, edges, 5, &g) == BITFRONT_OK);
    return g; // construction buffers expire here
}

static void inspect(const bitfront_graph_results *r) {
    int32_t strand;
    CHECK(bitfront_graph_results_strand(r, 0, &strand) == BITFRONT_OK && strand == BITFRONT_FORWARD);
    bitfront_graph_hit hit;
    CHECK(bitfront_graph_results_get(r, 0, &hit) == BITFRONT_OK);
    CHECK(hit.score == 0 && hit.walk_len == 3);
    CHECK(hit.start_cut == BITFRONT_GRAPH_SOURCE && hit.end_cut == 2);
    CHECK(hit.cigar_len == 2 && std::strcmp(hit.cigar, "3=") == 0);
    constexpr size_t walk[] = {SIZE_MAX-1, 77, 2};
    for (size_t j = 0; j < 3; ++j) {
        size_t id;
        CHECK(bitfront_graph_results_vertex(r, 0, j, &id) == BITFRONT_OK);
        CHECK(walk[j] == id);
    }
}

int main() {
    const uint8_t bytes[] = {0, 'G', 255};
    const bitfront_bytes queries[] = {{bytes, 3}, {bytes, 1}, {nullptr, 0}};
    bitfront_graph *graph = target();
    bitfront_graph_results *r;
    CHECK(bitfront_graph_align(graph, queries[0], nullptr, &r) == BITFRONT_OK);
    std::array<std::thread, 4> readers;
    for (auto &reader : readers) {
        reader = std::thread([&] {
            for (int i = 0; i < 20; ++i) {
                inspect(r);
                bitfront_score_result scores[3];
                bitfront_graph_results *batch;
                CHECK(bitfront_graph_score_many(graph, queries, 3, nullptr, nullptr, scores) == BITFRONT_OK);
                for (size_t j = 0; j < 3; ++j) {
                    CHECK(scores[j].status == BITFRONT_OK && scores[j].score == j);
                }
                CHECK(bitfront_graph_align_many(graph, queries, 3, nullptr, nullptr, &batch) == BITFRONT_OK);
                inspect(batch);
                bitfront_graph_results_free(batch);
                CHECK(bitfront_graph_align_many_stranded(graph, queries, 3, nullptr, nullptr,
                                                         BITFRONT_STRANDS_FORWARD, &batch) == BITFRONT_OK);
                inspect(batch);
                bitfront_graph_results_free(batch);
                bitfront_graph_score_result selected[3];
                CHECK(bitfront_graph_score_many_stranded(graph, queries, 3, nullptr, nullptr,
                                                         BITFRONT_STRANDS_BOTH, selected) == BITFRONT_OK);
                CHECK(selected[0].status == BITFRONT_INVALID_DNA && selected[1].status == BITFRONT_INVALID_DNA);
                CHECK(selected[2].status == BITFRONT_OK && selected[2].strand == BITFRONT_FORWARD);
            }
        });
    }
    for (auto &reader : readers) reader.join();
    bitfront_graph_free(graph);
    inspect(r);
    bitfront_graph_results_free(r);
    return 0;
}

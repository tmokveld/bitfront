#include <bitfront.h>
#include <array>
#include <cstring>
#include <thread>
#include <type_traits>
#include "check.h"

#define SIZE(T, n) static_assert(sizeof(T) == n && alignof(T) == 8)
#define FIELD(T, m, n, F) static_assert(offsetof(T, m) == n && std::is_same_v<decltype(T::m), F>)

using Strands = bitfront_graph_strand_evidence;
using Walk = bitfront_graph_walk_evidence;
using Summary = bitfront_graph_support_summary;
using Vertex = bitfront_graph_vertex_counts;
using Edge = bitfront_graph_edge_counts;
using Progress = bitfront_graph_progress;

SIZE(Strands, 64);
FIELD(Strands, winner, 0, bitfront_graph_score_result);
FIELD(Strands, forward_score, 16, uint64_t);
FIELD(Strands, reverse_score, 24, uint64_t);
FIELD(Strands, margin, 32, uint64_t);
FIELD(Strands, strands, 40, uint32_t);
FIELD(Strands, forward_status, 44, uint32_t);
FIELD(Strands, reverse_status, 48, uint32_t);
FIELD(Strands, tied, 52, int32_t);
FIELD(Strands, has_margin, 56, uint32_t);
FIELD(Strands, reserved, 60, uint32_t);
SIZE(Walk, 56);
FIELD(Walk, winner, 0, bitfront_graph_score_result);
FIELD(Walk, alternative_score, 16, uint64_t);
FIELD(Walk, margin, 24, uint64_t);
FIELD(Walk, strands, 32, uint32_t);
FIELD(Walk, alternative_status, 36, uint32_t);
FIELD(Walk, alternative_strand, 40, int32_t);
FIELD(Walk, tied, 44, int32_t);
FIELD(Walk, has_margin, 48, uint32_t);
FIELD(Walk, reserved, 52, uint32_t);
SIZE(Summary, 104);
FIELD(Summary, reads, 0, uint64_t);
FIELD(Summary, accepted, 8, uint64_t);
FIELD(Summary, misses, 16, uint64_t);
FIELD(Summary, unpaired, 24, uint64_t);
FIELD(Summary, excluded, 32, uint64_t);
FIELD(Summary, visits, 40, uint64_t);
FIELD(Summary, traversals, 48, uint64_t);
FIELD(Summary, strand_ties, 56, uint64_t);
FIELD(Summary, walk_ties, 64, uint64_t);
FIELD(Summary, vertex_count, 72, size_t);
FIELD(Summary, edge_count, 80, size_t);
FIELD(Summary, strands, 88, uint32_t);
FIELD(Summary, filter, 92, uint32_t);
FIELD(Summary, has_strand_ties, 96, uint32_t);
FIELD(Summary, has_walk_ties, 100, uint32_t);
SIZE(Vertex, 32);
FIELD(Vertex, id, 0, size_t);
FIELD(Vertex, matches, 8, uint64_t);
FIELD(Vertex, mismatches, 16, uint64_t);
FIELD(Vertex, deletions, 24, uint64_t);
SIZE(Edge, 24);
FIELD(Edge, from, 0, size_t);
FIELD(Edge, to, 8, size_t);
FIELD(Edge, traversals, 16, uint64_t);
SIZE(Progress, 16);
FIELD(Progress, processed, 0, size_t);
FIELD(Progress, status, 8, bitfront_status);
FIELD(Progress, reserved, 12, uint32_t);

static bitfront_graph *parallel() {
    const bitfront_graph_node nodes[] = {{SIZE_MAX-2, 'A'}, {1, 'C'}, {9, 'C'}, {4, 'T'}};
    const bitfront_graph_edge edges[] = {
        {0, SIZE_MAX-2}, {SIZE_MAX-2, 9}, {SIZE_MAX-2, 1}, {1, 4}, {9, 4}, {4, SIZE_MAX}
    };
    bitfront_graph *dag;
    CHECK(bitfront_graph_new(nodes, 4, edges, 6, &dag) == BITFRONT_OK);
    return dag;
}

static void inspect(const bitfront_graph_report *r) {
    Strands s;
    Walk w;
    CHECK(bitfront_graph_report_strands(r, 0, &s) == BITFRONT_OK);
    CHECK(bitfront_graph_report_walk(r, 0, &w) == BITFRONT_OK);
    CHECK(s.winner.status == BITFRONT_OK && s.winner.strand == BITFRONT_FORWARD);
    CHECK(s.has_margin && s.margin == 1 && s.tied == 0);
    CHECK(w.tied == 1 && w.has_margin && w.margin == 0 && w.alternative_status == BITFRONT_GRAPH_HIT);
    CHECK(w.alternative_strand == BITFRONT_FORWARD && w.alternative_score == 0);
    size_t id;
    CHECK(bitfront_graph_results_vertex(bitfront_graph_report_winners(r), 0, 1, &id) == BITFRONT_OK && id == 1);
    CHECK(bitfront_graph_results_vertex(bitfront_graph_report_alternatives(r), 0, 1, &id) == BITFRONT_OK && id == 9);
    bitfront_graph_hit h;
    CHECK(bitfront_graph_results_get(bitfront_graph_report_alternatives(r), 0, &h) == BITFRONT_OK);
    CHECK(!std::strcmp(h.cigar, "3="));
}

int main() {
    auto *g = parallel();
    const uint8_t read[] = "ACT";
    const bitfront_bytes q{read, sizeof read - 1};
    const auto policy = BITFRONT_STRANDS_BOTH;
    const auto flags = BITFRONT_GRAPH_STRAND_EVIDENCE | BITFRONT_GRAPH_ALTERNATIVE;
    bitfront_graph_report *r;
    CHECK(bitfront_graph_align_report(g, q, nullptr, policy, flags, &r) == BITFRONT_OK);
    std::array<bitfront_graph_support *, 4> tables{};
    std::array<std::thread, 4> jobs;
    for (size_t i = 0; i < tables.size(); ++i) {
        CHECK(bitfront_graph_support_new(g, policy, BITFRONT_SUPPORT_EXCLUDE_WALK_TIES, &tables[i]) == BITFRONT_OK);
        jobs[i] = std::thread([&, i] {
            for (int j = 0; j < 20; ++j) {
                inspect(r);
                CHECK(bitfront_graph_support_observe_report(tables[i], q, r, 0) == BITFRONT_OK);
                CHECK(bitfront_graph_support_align(tables[i], q, nullptr) == BITFRONT_OK);
            }
        });
    }
    for (auto &job : jobs) job.join();
    for (size_t i = 1; i < tables.size(); ++i) {
        CHECK(bitfront_graph_support_merge(tables[0], tables[i]) == BITFRONT_OK);
        bitfront_graph_support_free(tables[i]);
    }
    Summary t;
    CHECK(bitfront_graph_support_totals(tables[0], &t) == BITFRONT_OK);
    CHECK(t.reads == 160 && t.excluded == 160 && !t.accepted && !t.has_strand_ties && t.walk_ties == 160);
    CHECK(t.vertex_count == 4 && t.edge_count == 4 && !t.visits && !t.traversals);
    Vertex v;
    CHECK(bitfront_graph_support_vertex(tables[0], 3, &v) == BITFRONT_OK && v.id == SIZE_MAX-2);
    bitfront_graph_support_free(tables[0]);
    bitfront_graph_free(g);
    inspect(r);
    bitfront_graph_report_free(r);
}

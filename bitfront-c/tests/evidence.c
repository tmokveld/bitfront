/* Public ABI only. Exercise ownership, slot errors and streaming updates. */
#include <bitfront.h>
#include <string.h>
#include "check.h"

static const uint32_t both = BITFRONT_STRANDS_BOTH;
static const uint32_t flags = BITFRONT_GRAPH_STRAND_EVIDENCE | BITFRONT_GRAPH_ALTERNATIVE;

static bitfront_bytes text(const char *s) {
    bitfront_bytes b = {(const uint8_t *)s, strlen(s)};
    return b;
}

static bitfront_graph *read_fixture(const char *name) {
    uint8_t data[1024];
    bitfront_graph *graph;
    FILE *file = fopen(name, "rb");
    CHECK(file);
    bitfront_bytes gfa = {data, fread(data, 1, sizeof data, file)};
    CHECK(feof(file) && !ferror(file));
    CHECK(fclose(file) == 0);
    CHECK(bitfront_graph_read(gfa, &graph) == BITFRONT_OK);
    return graph;
}

static bitfront_options prices(void) {
    bitfront_options o;
    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.mode = BITFRONT_INFIX;
    o.scoring = BITFRONT_AFFINE;
    o.mismatch = 2;
    o.gap_open = 5;
    o.gap_extend = 1;
    return o;
}

static void branch(const bitfront_graph_results *view, size_t index, int32_t sign, size_t id) {
    int32_t actual;
    bitfront_graph_hit hit;
    bitfront_graph_run run;
    size_t vertex;
    CHECK(bitfront_graph_results_strand(view, index, &actual) == BITFRONT_OK && actual == sign);
    CHECK(bitfront_graph_results_get(view, index, &hit) == BITFRONT_OK);
    CHECK(!hit.score && hit.query_start == 0 && hit.query_end == 3 && hit.start_cut == 4 && hit.end_cut == 6);
    CHECK(hit.walk_len == 3 && hit.run_count == 1 && !strcmp(hit.cigar, "3="));
    CHECK(bitfront_graph_results_vertex(view, index, 1, &vertex) == BITFRONT_OK && vertex == id);
    CHECK(bitfront_graph_results_run(view, index, 0, &run) == BITFRONT_OK && run.len == 3 && run.op == '=');
}

static void evidence(void) {
    bitfront_graph *g = read_fixture(GRAPH_FIXTURES "/branch.gfa");
    bitfront_options o = prices();
    const bitfront_bytes q[] = {text("GGAC"), text("GTCC"), text("ACT"), text("AAAA"), text("U"), text("ACT")};
    const bitfront_graph_bound b[] = {{0,0,0}, {0,1,0}, {0,1,0}, {0,1,0}, {0,0,0}, {UINT64_MAX,1,0}};
    bitfront_graph_strand_evidence scores[6], s;
    bitfront_graph_walk_evidence w;
    bitfront_graph_report *r = NULL;
    bitfront_graph_hit hit;
    CHECK(bitfront_graph_score_evidence(g, q[1], &o, both, &s) == BITFRONT_OK);
    CHECK(s.winner.status == BITFRONT_OK && s.winner.strand == BITFRONT_REVERSE);
    CHECK(s.forward_score == 4 && s.reverse_score == 0 && s.margin == 4 && s.has_margin && !s.tied);
    CHECK(bitfront_graph_score_many_evidence(g, q, 6, &o, b, both, scores) == BITFRONT_OK);
    CHECK(scores[0].winner.strand == BITFRONT_FORWARD && scores[0].reverse_score == 4);
    CHECK(scores[1].forward_status == BITFRONT_GRAPH_MISS && scores[1].reverse_status == BITFRONT_GRAPH_HIT);
    CHECK(!scores[1].has_margin && !scores[1].tied && !scores[1].margin);
    CHECK(scores[2].tied && scores[2].has_margin && !scores[2].margin);
    CHECK(scores[3].winner.status == BITFRONT_MISS && scores[3].reverse_status == BITFRONT_GRAPH_MISS);
    CHECK(scores[3].tied == BITFRONT_TIE_UNAVAILABLE && !scores[3].winner.strand);
    CHECK(scores[4].winner.status == BITFRONT_INVALID_DNA && scores[5].tied == 1);
    CHECK(bitfront_graph_align_many_report(g, q, 6, &o, b, both, flags, &r) == BITFRONT_OK);
    const bitfront_graph_results *primary = bitfront_graph_report_winners(r);
    const bitfront_graph_results *other = bitfront_graph_report_alternatives(r);
    CHECK(bitfront_graph_results_count(primary) == 6 && bitfront_graph_results_count(other) == 6);
    for (size_t i = 0; i < 6; ++i) {
        bitfront_status status = i == 4 ? BITFRONT_INVALID_DNA : BITFRONT_OK;
        CHECK(bitfront_graph_report_strands(r, i, &s) == status);
        CHECK(bitfront_graph_report_walk(r, i, &w) == status);
        if (status == BITFRONT_OK) {
            CHECK(s.winner.status == scores[i].winner.status && w.winner.status == s.winner.status);
            CHECK(s.winner.score == scores[i].winner.score && w.winner.strand == scores[i].winner.strand);
            CHECK(s.strands == both && w.strands == both && s.tied == scores[i].tied);
            CHECK(s.forward_score == scores[i].forward_score && s.reverse_score == scores[i].reverse_score);
            CHECK(s.has_margin == scores[i].has_margin && s.margin == scores[i].margin);
        }
    }
    CHECK(bitfront_graph_report_walk(r, 1, &w) == BITFRONT_OK);
    CHECK(w.alternative_status == BITFRONT_GRAPH_MISS && !w.has_margin && !w.tied);
    CHECK(bitfront_graph_report_walk(r, 2, &w) == BITFRONT_OK);
    CHECK(w.alternative_status == BITFRONT_GRAPH_HIT && w.alternative_strand == BITFRONT_REVERSE);
    CHECK(w.tied == 1 && w.has_margin && !w.margin && !w.alternative_score);
    CHECK(bitfront_graph_report_walk(r, 3, &w) == BITFRONT_OK);
    CHECK(w.alternative_status == BITFRONT_GRAPH_NO_HIT && w.tied == -1 && !w.has_margin);
    CHECK(bitfront_graph_results_get(primary, 3, &hit) == BITFRONT_MISS);
    CHECK(bitfront_graph_results_get(other, 3, &hit) == BITFRONT_MISS);
    CHECK(bitfront_graph_results_get(other, 4, &hit) == BITFRONT_INVALID_DNA);
    CHECK(bitfront_graph_report_walk(r, 6, &w) == BITFRONT_OUT_OF_RANGE);
    CHECK(bitfront_graph_report_strands(r, SIZE_MAX, &s) == BITFRONT_OUT_OF_RANGE);
    bitfront_graph_free(g);
    branch(primary, 2, BITFRONT_FORWARD, 1);
    branch(other, 2, BITFRONT_REVERSE, 2);
    branch(other, 5, BITFRONT_REVERSE, 2);
    bitfront_graph_report_free(r);
}

static void empty_and_invalid(void) {
    bitfront_graph *g = read_fixture(GRAPH_FIXTURES "/ggac.gfa");
    bitfront_options o = prices();
    o.mode = BITFRONT_GLOBAL;
    o.has_cutoff = 1;
    const bitfront_bytes q = text("AAAA");
    const bitfront_graph_bound b = {0, 1, 0};
    bitfront_graph_report *r;
    bitfront_graph_strand_evidence s;
    bitfront_graph_walk_evidence w;
    CHECK(bitfront_graph_score_evidence(g, q, &o, both, &s) == BITFRONT_OK && s.winner.status == BITFRONT_MISS);
    CHECK(bitfront_graph_align_report(g, q, &o, both, BITFRONT_GRAPH_STRAND_EVIDENCE, &r) == BITFRONT_OK);
    CHECK(bitfront_graph_report_strands(r, 0, &s) == BITFRONT_OK && s.winner.status == BITFRONT_MISS);
    CHECK(bitfront_graph_report_walk(r, 0, &w) == BITFRONT_INVALID_OPTIONS);
    CHECK(!bitfront_graph_report_alternatives(r));
    bitfront_graph_report_free(r);
    CHECK(bitfront_graph_align_many_report(g, &q, 1, &o, &b, both, flags, &r) == BITFRONT_INVALID_OPTIONS && !r);
    CHECK(bitfront_graph_score_evidence(g, text("U"), &o, both, &s) == BITFRONT_INVALID_DNA);
    CHECK(bitfront_graph_align_report(g, text("U"), &o, both, flags, &r) == BITFRONT_INVALID_DNA && !r);
    CHECK(bitfront_graph_align_report(g, q, &o, both, 4, &r) == BITFRONT_INVALID_OPTIONS && !r);
    CHECK(bitfront_graph_align_report(g, q, &o, both, 0, &r) == BITFRONT_INVALID_OPTIONS && !r);
    CHECK(bitfront_graph_align_report(g, q, &o, BITFRONT_STRANDS_AUTO, flags, &r) == BITFRONT_INVALID_OPTIONS && !r);
    CHECK(bitfront_graph_score_many_evidence(g, NULL, 0, NULL, NULL, both, NULL) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many_report(g, NULL, 0, NULL, NULL, both, flags, &r) == BITFRONT_OK);
    CHECK(bitfront_graph_report_winners(r) && !bitfront_graph_results_count(bitfront_graph_report_winners(r)));
    CHECK(bitfront_graph_report_alternatives(r) && !bitfront_graph_results_count(bitfront_graph_report_alternatives(r)));
    bitfront_graph_report_free(r);
    CHECK(bitfront_graph_align_report(g, q, NULL, BITFRONT_STRANDS_FORWARD, BITFRONT_GRAPH_ALTERNATIVE, &r) == BITFRONT_OK);
    CHECK(bitfront_graph_report_walk(r, 0, &w) == BITFRONT_OK && w.alternative_status == BITFRONT_GRAPH_ABSENT);
    CHECK(bitfront_graph_report_strands(r, 0, &s) == BITFRONT_INVALID_OPTIONS);
    CHECK(bitfront_graph_report_walk(r, 0, NULL) == BITFRONT_INVALID_ARGUMENT);
    bitfront_graph_report_free(r);
    CHECK(bitfront_graph_score_evidence(g, q, NULL, BITFRONT_STRANDS_REVERSE, &s) == BITFRONT_OK);
    CHECK(s.forward_status == BITFRONT_GRAPH_NOT_REQUESTED && s.tied == -1 && !s.has_margin);
    CHECK(!bitfront_graph_report_winners(NULL) && !bitfront_graph_report_alternatives(NULL));
    bitfront_graph_report_free(NULL);
    bitfront_graph_free(g);
}

static bitfront_graph_support_summary totals(const bitfront_graph_support *t) {
    bitfront_graph_support_summary s;
    CHECK(bitfront_graph_support_totals(t, &s) == BITFRONT_OK);
    return s;
}

static void support_counts(void) {
    bitfront_graph *g = read_fixture(GRAPH_FIXTURES "/branch.gfa");
    bitfront_graph *same_data = read_fixture(GRAPH_FIXTURES "/branch.gfa");
    bitfront_options o = prices();
    o.has_cutoff = 1;
    const bitfront_bytes q[] = {text("GGAC"), text("GTCC"), text("ACT"), text("AAAA"), text("U"), text("GTCC")};
    bitfront_graph_support *t, *u;
    bitfront_graph_report *r;
    bitfront_graph_progress p;
    bitfront_graph_vertex_counts v;
    bitfront_graph_edge_counts e;
    CHECK(bitfront_graph_support_new(g, BITFRONT_STRANDS_FORWARD, 1, &t) == BITFRONT_INVALID_OPTIONS && !t);
    CHECK(bitfront_graph_support_new(g, both, 4, &t) == BITFRONT_INVALID_OPTIONS && !t);
    CHECK(bitfront_graph_support_new(NULL, both, 0, &t) == BITFRONT_INVALID_ARGUMENT && !t);
    CHECK(bitfront_graph_align_many_report(g, q, 6, &o, NULL, both, flags, &r) == BITFRONT_OK);
    for (uint32_t filter = 0; filter <= 3; ++filter) {
        const int skip = filter != 0;
        CHECK(bitfront_graph_support_new(g, both, filter, &t) == BITFRONT_OK);
        CHECK(bitfront_graph_support_align_many(t, q, 6, &o, NULL, &p) == BITFRONT_OK);
        CHECK(p.processed == 4 && p.status == BITFRONT_INVALID_DNA && p.reserved == 0);
        bitfront_graph_support_summary s = totals(t);
        CHECK(s.reads == 4 && !s.unpaired && s.misses == 1 && s.excluded == (uint64_t)skip);
        CHECK(s.strands == both && s.filter == filter && s.accepted == (skip ? 2u : 3u));
        CHECK(s.visits == (skip ? 8u : 11u) && s.traversals == (skip ? 6u : 8u));
        CHECK(s.has_strand_ties == (filter & 1u) && s.strand_ties == s.has_strand_ties);
        CHECK(s.has_walk_ties == (filter >> 1) && s.walk_ties == s.has_walk_ties);
        CHECK(s.vertex_count == 8 && s.edge_count == 8);
        uint64_t traversals = 0;
        for (size_t i = 0; i < s.vertex_count; ++i) {
            CHECK(bitfront_graph_support_vertex(t, i, &v) == BITFRONT_OK);
            CHECK(v.id == i+1 && !v.deletions && !v.mismatches);
            if (v.id == 1) CHECK(v.matches == s.accepted);
            if (v.id == 2) CHECK(!v.matches);
        }
        size_t prev_from = 0, prev_to = 0;
        for (size_t i = 0; i < s.edge_count; ++i) {
            CHECK(bitfront_graph_support_edge(t, i, &e) == BITFRONT_OK);
            CHECK(prev_from < e.from || (prev_from == e.from && prev_to < e.to));
            prev_from = e.from;
            prev_to = e.to;
            traversals += e.traversals;
        }
        CHECK(traversals == s.traversals);
        CHECK(bitfront_graph_support_vertex(t, s.vertex_count, &v) == BITFRONT_OUT_OF_RANGE);
        CHECK(bitfront_graph_support_edge(t, SIZE_MAX, &e) == BITFRONT_OUT_OF_RANGE);
        CHECK(bitfront_graph_support_clear(t) == BITFRONT_OK && totals(t).reads == 0);
        for (size_t i = 4; i-- > 0;) {
            CHECK(bitfront_graph_support_observe_report(t, q[i], r, i) == BITFRONT_OK);
        }
        CHECK(totals(t).visits == s.visits && totals(t).traversals == s.traversals);
        CHECK(bitfront_graph_support_observe_report(t, text("AAA"), r, 2) == BITFRONT_INVALID_EVIDENCE);
        CHECK(bitfront_graph_support_observe_report(t, q[4], r, 4) == BITFRONT_INVALID_DNA);
        CHECK(bitfront_graph_support_observe_report(t, q[5], r, 6) == BITFRONT_OUT_OF_RANGE);
        CHECK(bitfront_graph_support_merge(t, t) == BITFRONT_INVALID_EVIDENCE);
        CHECK(bitfront_graph_support_new(same_data, both, filter, &u) == BITFRONT_OK);
        CHECK(bitfront_graph_support_merge(t, u) == BITFRONT_INVALID_EVIDENCE);
        bitfront_graph_support_free(u);
        CHECK(totals(t).reads == 4);
        CHECK(bitfront_graph_support_new(g, both, filter, &u) == BITFRONT_OK);
        CHECK(bitfront_graph_support_align(u, q[0], &o) == BITFRONT_OK);
        CHECK(bitfront_graph_support_merge(t, u) == BITFRONT_OK);
        CHECK(totals(t).reads == 5 && totals(u).reads == 1);
        bitfront_graph_support_free(u);
        const bitfront_graph_results *views = bitfront_graph_report_winners(r);
        CHECK(bitfront_graph_support_observe(t, q[1], views, 1) ==
              (skip ? BITFRONT_INVALID_EVIDENCE : BITFRONT_OK));
        CHECK(bitfront_graph_support_observe(t, q[3], NULL, 0) ==
              (skip ? BITFRONT_INVALID_EVIDENCE : BITFRONT_OK));
        CHECK(totals(t).reads == (skip ? 5u : 7u));
        bitfront_graph_support_free(t);
    }
    bitfront_graph_report_free(r);
    CHECK(bitfront_graph_support_new(g, both, BITFRONT_SUPPORT_CANONICAL, &t) == BITFRONT_OK);
    const bitfront_bytes bad[] = {q[0], {NULL, 1}};
    CHECK(bitfront_graph_support_align_many(t, bad, 2, &o, NULL, &p) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_graph_support_align_many(t, q, 4, &o, NULL, NULL) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_graph_support_align_many(t, NULL, 0, &o, NULL, &p) == BITFRONT_OK && !p.processed && !p.status);
    CHECK(totals(t).reads == 0);
    bitfront_graph_support_free(t);
    bitfront_graph_support_free(NULL);
    bitfront_graph_free(g);
    bitfront_graph_free(same_data);
}

int main(void) {
    CHECK(BITFRONT_INVALID_EVIDENCE == -9 && strstr(bitfront_status_message(-9), "evidence"));
    evidence();
    empty_and_invalid();
    support_counts();
    return 0;
}

#include <bitfront.h>
#include <string.h>
#include "check.h"

static const bitfront_bytes empty = {NULL, 0};
static const bitfront_bytes bad = {NULL, 1};
static bitfront_bytes text(const char *s) {
    bitfront_bytes bytes = {(const uint8_t *)s, strlen(s)};
    return bytes;
}

static bitfront_graph *load_fixture(const char *path) {
    uint8_t data[1024];
    FILE *in = fopen(path, "rb");
    bitfront_graph *graph;
    bitfront_bytes file;
    CHECK(in != NULL);
    file.data = data;
    file.len = fread(data, 1, sizeof data, in);
    CHECK(feof(in) && !ferror(in));
    CHECK(fclose(in) == 0);
    CHECK(bitfront_graph_read(file, &graph) == BITFRONT_OK);
    memset(data, 0, sizeof data);
    return graph;
}

static void exact_branch(const bitfront_graph_results *r, size_t i, size_t branch) {
    bitfront_graph_hit h;
    bitfront_graph_run run;
    size_t vertex;
    CHECK(bitfront_graph_results_get(r, i, &h) == BITFRONT_OK);
    CHECK(!h.score && !h.query_start && h.query_end == 3);
    CHECK(h.start_cut == 4 && h.end_cut == 6);
    CHECK(h.walk_len == 3 && h.run_count == 1);
    CHECK(h.cigar_len == 2 && !strcmp(h.cigar, "3="));
    CHECK(bitfront_graph_results_vertex(r, i, 0, &vertex) == BITFRONT_OK && vertex == 5);
    CHECK(bitfront_graph_results_vertex(r, i, 1, &vertex) == BITFRONT_OK && vertex == branch);
    CHECK(bitfront_graph_results_vertex(r, i, 2, &vertex) == BITFRONT_OK && vertex == 6);
    CHECK(bitfront_graph_results_vertex(r, i, 3, &vertex) == BITFRONT_OUT_OF_RANGE);
    CHECK(bitfront_graph_results_run(r, i, 0, &run) == BITFRONT_OK);
    CHECK(run.len == 3 && run.op == '=' && !run.reserved);
    CHECK(bitfront_graph_results_run(r, i, 1, &run) == BITFRONT_OUT_OF_RANGE);
    CHECK(bitfront_graph_results_get(r, i, NULL) == BITFRONT_INVALID_ARGUMENT);
}

static void mapped(void) {
    bitfront_graph *g = load_fixture(GRAPH_FIXTURES "/branch.gfa");
    bitfront_options o;
    bitfront_graph_results *r, *batch;
    bitfront_graph_hit h;
    bitfront_graph_run run;
    size_t vertex;
    bitfront_score_result scores[4];
    uint64_t score;
    bitfront_bytes queries[] = {text("ACT"), text("AGT"), text("ZZZ"), empty};
    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.mode = BITFRONT_INFIX;
    o.scoring = BITFRONT_AFFINE;
    o.mismatch = 2;
    o.gap_open = 5;
    o.gap_extend = 1;
    o.has_cutoff = 1;
    o.cutoff = 0;
    CHECK(bitfront_graph_score(g, queries[2], &o, &score) == BITFRONT_MISS);
    CHECK(bitfront_graph_align(g, queries[2], &o, &r) == BITFRONT_MISS && !r);
    CHECK(bitfront_graph_score(g, queries[0], &o, &score) == BITFRONT_OK && !score);
    CHECK(bitfront_graph_align(g, queries[0], &o, &r) == BITFRONT_OK);
    CHECK(bitfront_graph_results_count(r) == 1);
    CHECK(bitfront_graph_score_many(g, queries, 4, &o, NULL, scores) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many(g, queries, 4, &o, NULL, &batch) == BITFRONT_OK);
    bitfront_graph_free(g);
    exact_branch(r, 0, 1);
    bitfront_graph_results_free(r);
    CHECK(bitfront_graph_results_count(batch) == 4);
    exact_branch(batch, 0, 1);
    exact_branch(batch, 1, 2);
    for (size_t i = 0; i < 4; ++i) {
        CHECK(!scores[i].reserved && !scores[i].score);
        CHECK(scores[i].status == (i == 2 ? BITFRONT_MISS : BITFRONT_OK));
    }
    CHECK(bitfront_graph_results_get(batch, 2, &h) == BITFRONT_MISS);
    CHECK(bitfront_graph_results_vertex(batch, 2, 0, &vertex) == BITFRONT_MISS);
    CHECK(bitfront_graph_results_run(batch, 2, 0, &run) == BITFRONT_MISS);
    CHECK(bitfront_graph_results_get(batch, 3, &h) == BITFRONT_OK);
    CHECK(h.start_cut == h.end_cut && !h.walk_len && !h.run_count);
    CHECK(h.cigar && !h.cigar_len && !*h.cigar);
    CHECK(bitfront_graph_results_get(batch, 4, &h) == BITFRONT_OUT_OF_RANGE);
    CHECK(bitfront_graph_results_vertex(batch, SIZE_MAX, 0, &vertex) == BITFRONT_OUT_OF_RANGE);
    bitfront_graph_results_free(batch);
}

/* A collection crosses the stream limit and owns every walk after free. */
static void complete_collection(void) {
    enum { count = 2051 };
    bitfront_graph *g = load_fixture(GRAPH_FIXTURES "/branch.gfa");
    bitfront_options o;
    bitfront_graph_results *results;
    bitfront_bytes queries[count];
    bitfront_score_result scores[count];
    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.mode = BITFRONT_INFIX;
    for (size_t i = 0; i < count; ++i)
        queries[i] = text(i % 2 ? "AGT" : "ACT");
    CHECK(bitfront_graph_score_many(g, queries, count, &o, NULL, scores) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many(g, queries, count, &o, NULL, &results) == BITFRONT_OK);
    bitfront_graph_free(g);
    memset(queries, 0, sizeof queries);
    CHECK(bitfront_graph_results_count(results) == count);
    for (size_t i = 0; i < count; ++i) {
        CHECK(scores[i].status == BITFRONT_OK && scores[i].score == 0);
        exact_branch(results, i, 1 + i % 2);
    }
    bitfront_graph_results_free(results);
}

/* The snapshot of AC, AGC, AC uses the inserted vertex between IDs 1 and 2. */
static void frozen(void) {
    bitfront_graph *g = load_fixture(GRAPH_FIXTURES "/reads.bfg");
    const bitfront_bytes queries[] = {text("AC"), text("AGC"), text("TT")};
    const size_t walks[][3] = {{1,2,0}, {1,3,2}, {1,2,0}};
    const char *cigars[] = {"2=", "3=", "2X"};
    bitfront_options o;
    bitfront_graph_results *r;
    bitfront_score_result scores[3];
    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.scoring = BITFRONT_AFFINE;
    o.mismatch = 2;
    o.gap_open = 5;
    o.gap_extend = 1;
    CHECK(bitfront_graph_score_many(g, queries, 3, &o, NULL, scores) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many(g, queries, 3, &o, NULL, &r) == BITFRONT_OK);
    bitfront_graph_free(g);
    CHECK(bitfront_graph_results_count(r) == 3);
    for (size_t i = 0; i < 3; ++i) {
        bitfront_graph_hit h;
        CHECK(bitfront_graph_results_get(r, i, &h) == BITFRONT_OK);
        CHECK(scores[i].status == BITFRONT_OK && scores[i].score == h.score);
        CHECK(h.score == (i == 2 ? 4 : 0) && !strcmp(h.cigar, cigars[i]));
        CHECK(h.start_cut == 0 && h.end_cut == 2 && h.walk_len == queries[i].len);
        CHECK(h.query_start == 0 && h.query_end == queries[i].len);
        for (size_t j = 0; j < h.walk_len; ++j) {
            size_t v;
            CHECK(bitfront_graph_results_vertex(r, i, j, &v) == BITFRONT_OK);
            CHECK(v == walks[i][j]);
        }
    }
    bitfront_graph_results_free(r);
}

static void recoverable_slots(void) {
    bitfront_graph *g;
    bitfront_options o;
    bitfront_graph_results *r;
    bitfront_graph_hit h;
    bitfront_score_result scores[5];
    const bitfront_graph_edge only = {BITFRONT_GRAPH_SOURCE, BITFRONT_GRAPH_SINK};
    const bitfront_bytes q[] = {empty, text("Q"), text("QQ"), text("QQ"), empty};
    const bitfront_graph_bound b[] = {{0,0,0}, {UINT64_MAX,1,0}, {0,0,0}, {UINT64_MAX,1,0}, {0,1,0}};
    const bitfront_status status[] = {BITFRONT_OK,BITFRONT_OK,BITFRONT_OVERFLOW,BITFRONT_MISS,BITFRONT_OK};
    CHECK(bitfront_graph_new(NULL, 0, &only, 1, &g) == BITFRONT_OK);
    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.scoring = BITFRONT_AFFINE;
    o.gap_extend = UINT64_MAX;
    CHECK(bitfront_graph_score_many(g, q, 5, &o, b, scores) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many(g, q, 5, &o, b, &r) == BITFRONT_OK);
    CHECK(bitfront_graph_results_count(r) == 5);
    for (size_t i = 0; i < 5; ++i) {
        CHECK(scores[i].status == status[i] && scores[i].score == (i == 1 ? UINT64_MAX : 0));
        CHECK(bitfront_graph_results_get(r, i, &h) == status[i]);
        if (i == 1) CHECK(h.score == UINT64_MAX && !strcmp(h.cigar, "1I"));
    }
    bitfront_graph_results_free(r);
    CHECK(bitfront_graph_align(g, q[2], &o, &r) == BITFRONT_OVERFLOW && !r);
    const bitfront_bytes dna[] = {empty, text("A"), text("AA"), text("AA"), empty};
    bitfront_graph_score_result selected[5];
    CHECK(bitfront_graph_score_many_stranded(g, dna, 5, &o, b, BITFRONT_STRANDS_BOTH, selected) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many_stranded(g, dna, 5, &o, b, BITFRONT_STRANDS_BOTH, &r) == BITFRONT_OK);
    for (size_t i = 0; i < 5; ++i) {
        CHECK(selected[i].status == status[i] && selected[i].score == scores[i].score);
        CHECK(selected[i].strand == (status[i] == BITFRONT_OK ? BITFRONT_FORWARD : 0));
        CHECK(bitfront_graph_results_get(r, i, &h) == status[i]);
    }
    bitfront_graph_results_free(r);
    o.mode = BITFRONT_ENDS_FREE;
    o.gap_extend = 1;
    o.query_prefix = 1;
    CHECK(bitfront_graph_score_many(g, q, 5, &o, NULL, scores) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many(g, q, 5, &o, NULL, &r) == BITFRONT_OK);
    for (size_t i = 0; i < 5; ++i) {
        CHECK(scores[i].status == (q[i].len ? BITFRONT_OK : BITFRONT_INVALID_OPTIONS));
        CHECK(bitfront_graph_results_get(r, i, &h) == scores[i].status);
    }
    bitfront_graph_results_free(r);
    CHECK(bitfront_graph_align(g, q[0], &o, &r) == BITFRONT_INVALID_OPTIONS && !r);
    CHECK(bitfront_graph_align(g, q[1], &o, &r) == BITFRONT_OK);
    bitfront_graph_results_free(r);
    bitfront_graph_free(g);
}

static void malformed(void) {
    bitfront_graph *g;
    bitfront_graph_results *r;
    bitfront_graph_hit hit;
    bitfront_options o;
    bitfront_bytes q[] = {text("A"), bad, text("C")};
    bitfront_graph_bound bounds[] = {{0,0,0}, {0,0,0}, {0,0,1}};
    bitfront_score_result scores[3];
    const bitfront_graph_node node = {7, 'A'};
    const bitfront_graph_edge edges[] = {{0, 7}, {7, 7}, {7, SIZE_MAX}};
    CHECK(bitfront_graph_new(&node, 1, edges, 3, &g) == BITFRONT_INVALID_GRAPH && !g);
    CHECK(bitfront_graph_new(NULL, 1, NULL, 0, &g) == BITFRONT_INVALID_ARGUMENT && !g);
    CHECK(bitfront_graph_new(&node, SIZE_MAX, NULL, 0, &g) == BITFRONT_OVERFLOW && !g);
    CHECK(bitfront_graph_read(text("S\ta\t*\n"), &g) == BITFRONT_INVALID_GRAPH && !g);
    CHECK(bitfront_graph_read(bad, &g) == BITFRONT_INVALID_ARGUMENT && !g);
    CHECK(bitfront_graph_read(empty, NULL) == BITFRONT_INVALID_ARGUMENT);
    g = load_fixture(GRAPH_FIXTURES "/branch.gfa");
    CHECK(bitfront_graph_score_many(g, NULL, 0, NULL, NULL, NULL) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many(g, NULL, 0, NULL, NULL, &r) == BITFRONT_OK);
    CHECK(r && !bitfront_graph_results_count(r));
    CHECK(bitfront_graph_results_get(r, 0, &hit) == BITFRONT_OUT_OF_RANGE);
    bitfront_graph_results_free(r);
    r = (void *)&hit;
    CHECK(bitfront_graph_align_many(g, q, 3, NULL, NULL, &r) == BITFRONT_INVALID_ARGUMENT && !r);
    CHECK(bitfront_graph_score_many(g, q, 3, NULL, NULL, scores) == BITFRONT_INVALID_ARGUMENT);
    q[1] = empty;
    CHECK(bitfront_graph_score_many(g, q, 3, NULL, NULL, NULL) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_graph_align_many(g, q, SIZE_MAX, NULL, NULL, &r) == BITFRONT_OVERFLOW && !r);
    CHECK(bitfront_graph_align_many(g, q, 3, NULL, bounds, &r) == BITFRONT_INVALID_OPTIONS && !r);
    bounds[2].reserved = 0;
    bounds[2].has_cutoff = 2;
    CHECK(bitfront_graph_score_many(g, q, 3, NULL, bounds, scores) == BITFRONT_INVALID_OPTIONS);
    bounds[2].has_cutoff = 1;
    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.has_cutoff = 1;
    CHECK(bitfront_graph_align_many(g, q, 3, &o, bounds, &r) == BITFRONT_INVALID_OPTIONS && !r);
    o.mode = BITFRONT_SUFFIX;
    CHECK(bitfront_graph_align_many(g, NULL, 0, &o, NULL, &r) == BITFRONT_INVALID_OPTIONS && !r);
    o.mode = BITFRONT_ENDS_FREE;
    CHECK(bitfront_graph_align(g, empty, &o, &r) == BITFRONT_INVALID_OPTIONS && !r);
    o.struct_size = 0;
    CHECK(bitfront_graph_align(g, empty, &o, &r) == BITFRONT_INVALID_OPTIONS && !r);
    CHECK(bitfront_graph_align(NULL, empty, NULL, &r) == BITFRONT_INVALID_ARGUMENT && !r);
    CHECK(bitfront_graph_results_get(NULL, 0, &hit) == BITFRONT_INVALID_ARGUMENT);
    CHECK(!bitfront_graph_results_count(NULL));
    bitfront_graph_free(g);
    bitfront_graph_free(NULL);
    bitfront_graph_results_free(NULL);
    CHECK(BITFRONT_INVALID_GRAPH == -7 && *bitfront_status_message(BITFRONT_INVALID_GRAPH));
}

static void strands(void) {
    bitfront_graph *g = load_fixture(GRAPH_FIXTURES "/branch.gfa");
    bitfront_options o;
    bitfront_graph_results *batch, *r;
    bitfront_graph_hit h;
    int32_t strand;
    const uint32_t both = BITFRONT_STRANDS_BOTH;
    const bitfront_bytes q[] = {
        text("GTCC"), text("ACT"), text("AGT"), text("NN"), text("GU"),
        {(const uint8_t *)"G\0C", 3}, empty, text("GGAC")
    };
    const bitfront_graph_bound limits[] = {
        {0,1,0}, {0,0,0}, {0,1,0}, {0,1,0}, {0,0,0}, {0,1,0}, {0,0,0}, {0,1,0}
    };
    const bitfront_status statuses[] = {
        BITFRONT_OK, BITFRONT_OK, BITFRONT_OK, BITFRONT_MISS,
        BITFRONT_INVALID_DNA, BITFRONT_INVALID_DNA, BITFRONT_OK, BITFRONT_OK
    };
    bitfront_graph_score_result scores[8], s, other[8];
    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.mode = BITFRONT_INFIX;
    CHECK(bitfront_graph_score_many_stranded(g, q, 8, &o, limits, both, scores) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many_stranded(g, q, 8, &o, limits, both, &batch) == BITFRONT_OK);
    CHECK(bitfront_graph_align_stranded(g, q[1], &o, BITFRONT_STRANDS_REVERSE, &r) == BITFRONT_OK);
    exact_branch(r, 0, 2);
    CHECK(bitfront_graph_results_strand(r, 0, &strand) == BITFRONT_OK && strand == BITFRONT_REVERSE);
    bitfront_graph_results_free(r);
    CHECK(bitfront_graph_score_stranded(g, q[5], &o, BITFRONT_STRANDS_FORWARD, &s) == BITFRONT_OK);
    CHECK(s.strand == BITFRONT_FORWARD && s.score == 1 && s.status == BITFRONT_OK);
    CHECK(bitfront_graph_score_stranded(g, q[4], &o, both, &s) == BITFRONT_INVALID_DNA);
    CHECK(bitfront_graph_align_stranded(g, q[5], &o, both, &r) == BITFRONT_INVALID_DNA && !r);
    CHECK(bitfront_graph_align_stranded(g, q[0], &o, BITFRONT_STRANDS_AUTO, &r) == BITFRONT_INVALID_OPTIONS && !r);
    CHECK(bitfront_graph_score_stranded(g, empty, &o, UINT32_MAX, &s) == BITFRONT_INVALID_OPTIONS);
    CHECK(bitfront_graph_score_stranded(g, bad, &o, both, &s) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_graph_score_stranded(g, empty, &o, both, NULL) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_graph_score_many_stranded(g, NULL, 0, NULL, NULL, both, NULL) == BITFRONT_OK);
    CHECK(bitfront_graph_align_many_stranded(g, q, 8, &o, NULL, 0, &r) == BITFRONT_INVALID_OPTIONS && !r);
    CHECK(bitfront_graph_align_many_stranded(g, &bad, 1, NULL, NULL, both, &r) == BITFRONT_INVALID_ARGUMENT && !r);
    o.has_cutoff = 1;
    CHECK(bitfront_graph_score_many_stranded(g, q, 8, &o, limits, both, other) == BITFRONT_INVALID_OPTIONS);
    CHECK(bitfront_graph_align_stranded(g, q[3], &o, both, &r) == BITFRONT_MISS && !r);
    bitfront_graph_free(g);

    CHECK(bitfront_graph_results_count(batch) == 8);
    exact_branch(batch, 1, 1);
    exact_branch(batch, 2, 2);
    for (size_t i = 0; i < 8; ++i) {
        CHECK(scores[i].status == statuses[i] && scores[i].score == 0);
        CHECK(bitfront_graph_results_strand(batch, i, &strand) == statuses[i]);
        CHECK(bitfront_graph_results_get(batch, i, &h) == statuses[i]);
        if (statuses[i] == BITFRONT_OK) {
            CHECK(scores[i].strand == strand && h.score == 0);
            CHECK(strand == (i ? BITFRONT_FORWARD : BITFRONT_REVERSE));
            if (i == 0) CHECK(h.query_start == 0 && h.query_end == 4 && !strcmp(h.cigar, "4="));
        } else {
            CHECK(!scores[i].strand);
        }
    }
    CHECK(bitfront_graph_results_strand(batch, 8, &strand) == BITFRONT_OUT_OF_RANGE);
    CHECK(bitfront_graph_results_strand(batch, 0, NULL) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_graph_results_strand(NULL, 0, &strand) == BITFRONT_INVALID_ARGUMENT);
    bitfront_graph_results_free(batch);
    CHECK(BITFRONT_INVALID_DNA == -8 && strstr(bitfront_status_message(BITFRONT_INVALID_DNA), "DNA"));
}

static void reverse_hit(bitfront_graph *g, const char *q, bitfront_options *o,
                        size_t start, size_t end, const char *cigar) {
    bitfront_graph_results *r;
    bitfront_graph_score_result s;
    bitfront_graph_hit h;
    bitfront_graph_run run;
    int32_t strand;
    CHECK(bitfront_graph_score_stranded(g, text(q), o, BITFRONT_STRANDS_BOTH, &s) == BITFRONT_OK);
    CHECK(s.status == BITFRONT_OK && s.score == o->cutoff && s.strand == BITFRONT_REVERSE);
    CHECK(bitfront_graph_align_stranded(g, text(q), o, BITFRONT_STRANDS_BOTH, &r) == BITFRONT_OK);
    CHECK(bitfront_graph_results_strand(r, 0, &strand) == BITFRONT_OK && strand == s.strand);
    CHECK(bitfront_graph_results_get(r, 0, &h) == BITFRONT_OK && h.score == s.score);
    CHECK(h.query_start == start && h.query_end == end && !strcmp(h.cigar, cigar));
    if (h.run_count == 3) {
        CHECK(bitfront_graph_results_run(r, 0, 1, &run) == BITFRONT_OK);
        CHECK(run.op == (strchr(cigar, 'I') ? 'I' : 'D'));
    }
    bitfront_graph_results_free(r);
}

static void clipped_and_gapped(void) {
    bitfront_graph *g = load_fixture(GRAPH_FIXTURES "/ggac.gfa");
    bitfront_options o;
    bitfront_graph_score_result s;
    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.mode = BITFRONT_LOCAL;
    o.has_cutoff = 1;
    o.cutoff = 8;
    reverse_hit(g, "TTTGTCCA", &o, 3, 7, "4=");
    o.cutoff = 9;
    CHECK(bitfront_graph_score_stranded(g, text("TTTGTCCA"), &o, BITFRONT_STRANDS_BOTH, &s) == BITFRONT_MISS);
    o.mode = BITFRONT_ENDS_FREE;
    o.scoring = BITFRONT_AFFINE;
    o.query_suffix = 2;
    o.cutoff = 0;
    reverse_hit(g, "GTCCAA", &o, 0, 4, "4=");
    o.mode = BITFRONT_GLOBAL;
    o.query_suffix = 0;
    o.mismatch = 2;
    o.gap_open = 5;
    o.gap_extend = 1;
    o.cutoff = 6;
    reverse_hit(g, "GATCC", &o, 0, 5, "3=1I1=");
    o.cutoff = 5;
    CHECK(bitfront_graph_score_stranded(g, text("GATCC"), &o, BITFRONT_STRANDS_BOTH, &s) == BITFRONT_MISS);
    o.scoring = BITFRONT_TWO_PIECE;
    o.gap_open = 0;
    o.gap_extend = 3;
    o.second_gap_open = 4;
    o.second_gap_extend = 1;
    o.cutoff = 9;
    reverse_hit(g, "GTAAAAACC", &o, 0, 9, "2=5I2=");
    bitfront_graph_free(g);
    g = load_fixture(GRAPH_FIXTURES "/ggatc.gfa");
    o.scoring = BITFRONT_AFFINE;
    o.gap_open = 5;
    o.gap_extend = 1;
    o.cutoff = 6;
    reverse_hit(g, "GTCC", &o, 0, 4, "3=1D1=");
    bitfront_graph_free(g);
    g = load_fixture(GRAPH_FIXTURES "/acg.gfa");
    o.mode = BITFRONT_ENDS_FREE;
    o.query_prefix = 1;
    o.cutoff = 0;
    reverse_hit(g, "ACGT", &o, 1, 4, "3=");
    bitfront_graph_free(g);
}

int main(void) {
    strands();
    clipped_and_gapped();
    mapped();
    complete_collection();
    frozen();
    recoverable_slots();
    malformed();
    return 0;
}

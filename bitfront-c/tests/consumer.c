#include <bitfront.h>
#include <math.h>
#include <string.h>
#include "check.h"

static const bitfront_bytes empty = { NULL, 0 };
static const bitfront_bytes invalid = { NULL, 1 };
static const size_t oversized_count = PTRDIFF_MAX / sizeof(bitfront_bytes) + 1;

static bitfront_bytes bytes(const void *p, size_t n) {
    bitfront_bytes b = { p, n };
    return b;
}
#define STR(s) bytes(s, sizeof(s) - 1)

static void location(bitfront_location loc, uint64_t score, size_t qs, size_t qe, size_t ts, size_t te) {
    CHECK(loc.score == score);
    CHECK(loc.query_start == qs && loc.query_end == qe);
    CHECK(loc.target_start == ts && loc.target_end == te);
}

static bitfront_hit hit(const bitfront_results *r, size_t index, size_t pattern, size_t text,
                        int32_t strand, const char *cigar) {
    bitfront_hit h;
    CHECK(bitfront_results_get(r, index, &h) == BITFRONT_OK);
    CHECK(h.pattern_index == pattern && h.text_index == text);
    CHECK(h.strand == strand && !h.reserved);
    CHECK(h.cigar && h.cigar_len == strlen(cigar));
    CHECK(!memcmp(h.cigar, cigar, h.cigar_len + 1));
    return h;
}

/* Use examples with unique optimal paths; ties need not agree across calls. */
static void pair(bitfront_bytes q, bitfront_bytes t, const bitfront_options *o,
                 uint64_t score, size_t qs, size_t qe, size_t ts, size_t te, const char *cigar) {
    uint64_t value;
    bitfront_location loc;
    bitfront_results *r;
    CHECK(bitfront_score(q, t, o, &value) == BITFRONT_OK && value == score);
    CHECK(bitfront_locate(q, t, o, &loc) == BITFRONT_OK);
    location(loc, score, qs, qe, ts, te);
    CHECK(bitfront_align(q, t, o, &r) == BITFRONT_OK && bitfront_results_count(r) == 1);
    location(hit(r, 0, 0, 0, BITFRONT_FORWARD, cigar).location, score, qs, qe, ts, te);
    bitfront_results_free(r);
}

static void rejected(bitfront_bytes q, bitfront_bytes t, const bitfront_options *o, bitfront_status status) {
    uint64_t score;
    bitfront_location loc;
    bitfront_results *r = (void *)&score; /* Non-NULL marker, not a live handle. */
    CHECK(bitfront_score(q, t, o, &score) == status);
    CHECK(bitfront_locate(q, t, o, &loc) == status);
    CHECK(bitfront_align(q, t, o, &r) == status && !r);
}

static void alignments(void) {
    uint8_t q[256], t[256];
    size_t i;
    bitfront_options o;
    for (i = 0; i < sizeof q; ++i) q[i] = t[i] = (uint8_t)i;
    t[129] = 0;
    pair(bytes(q, sizeof q), bytes(t, sizeof t), NULL, 1, 0, 256, 0, 256, "129=1X126=");
    pair(empty, empty, NULL, 0, 0, 0, 0, 0, "");
    pair(STR("abc"), empty, NULL, 3, 0, 3, 0, 0, "3I");
    pair(empty, STR("abc"), NULL, 3, 0, 0, 0, 3, "3D");

    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.has_cutoff = 1;
    o.cutoff = 2;
    pair(STR("A\0B"), STR("A\0C"), &o, 1, 0, 3, 0, 3, "2=1X");
    o.cutoff = 1;
    pair(STR("A\0B"), STR("A\0C"), &o, 1, 0, 3, 0, 3, "2=1X");
    o.cutoff = 0;
    rejected(STR("A\0B"), STR("A\0C"), &o, BITFRONT_MISS);
    o.mode = BITFRONT_PREFIX;
    pair(STR("AC"), STR("ACGT"), &o, 0, 0, 2, 0, 2, "2=");
    o.mode = BITFRONT_SUFFIX;
    pair(STR("GT"), STR("ACGT"), &o, 0, 0, 2, 2, 4, "2=");
    o.mode = BITFRONT_INFIX;
    pair(STR("CG"), STR("ACGT"), &o, 0, 0, 2, 1, 3, "2=");

    o.mode = BITFRONT_LOCAL;
    o.cutoff = 6;
    pair(STR("xxABC"), STR("ABCyy"), &o, 6, 2, 5, 0, 3, "3=");
    o.scoring = BITFRONT_AFFINE;
    o.reward = 3;
    o.mismatch = 2;
    o.gap_open = 3;
    o.gap_extend = 2;
    o.cutoff = 7;
    pair(STR("xxABCD"), STR("ABXDyy"), &o, 7, 2, 6, 0, 4, "2=1X1=");
    o.cutoff = 8;
    rejected(STR("xxABCD"), STR("ABXDyy"), &o, BITFRONT_MISS);

    o.has_cutoff = 0;
    o.mode = BITFRONT_ENDS_FREE;
    o.query_prefix = 1;
    o.target_suffix = 2;
    pair(STR("xAC"), STR("ACyy"), &o, 0, 1, 3, 0, 2, "2=");
    o.query_prefix = o.target_suffix = 0;
    o.query_suffix = 2;
    o.target_prefix = 1;
    pair(STR("ACxx"), STR("yAC"), &o, 0, 0, 2, 1, 3, "2=");
    o.query_suffix = o.target_prefix = 0;
    o.mode = BITFRONT_GLOBAL;
    pair(STR("AC"), STR("AxxxxxxC"), &o, 15, 0, 2, 0, 8, "1=6D1=");
    o.scoring = BITFRONT_TWO_PIECE;
    o.second_gap_open = 7;
    o.second_gap_extend = 1;
    pair(STR("AC"), STR("AxxxxxxC"), &o, 13, 0, 2, 0, 8, "1=6D1=");
    pair(STR("AxC"), STR("AC"), &o, 5, 0, 3, 0, 2, "1=1I1=");
}

static void batches(void) {
    uint8_t first[] = "ABqD";
    bitfront_bytes q = STR("ABCD"), targets[] = { STR(first), empty, q };
    bitfront_options o;
    bitfront_results *r;
    bitfront_hit h;
    struct { bitfront_score_result rows[3]; uint64_t guard; } out;
    CHECK(bitfront_score_many(q, NULL, 0, NULL, NULL) == BITFRONT_OK);
    CHECK(bitfront_align_many(q, NULL, 0, NULL, &r) == BITFRONT_OK && r);
    CHECK(bitfront_results_count(r) == 0 && bitfront_results_get(r, 0, &h) == BITFRONT_OUT_OF_RANGE);
    bitfront_results_free(r);

    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.has_cutoff = 1;
    o.cutoff = 1;
    memset(&out, 0xff, sizeof out);
    CHECK(bitfront_score_many(q, targets, 3, &o, out.rows) == BITFRONT_OK);
    CHECK(out.rows[0].status == BITFRONT_OK && out.rows[0].score == 1);
    CHECK(out.rows[1].status == BITFRONT_MISS && out.rows[1].score == 0);
    CHECK(out.rows[2].status == BITFRONT_OK && out.rows[2].score == 0);
    CHECK(!out.rows[0].reserved && !out.rows[1].reserved && !out.rows[2].reserved);
    CHECK(out.guard == UINT64_MAX);
    CHECK(bitfront_align_many(q, targets, 3, &o, &r) == BITFRONT_OK && bitfront_results_count(r) == 3);
    first[2] = 'C';
    location(hit(r, 0, 0, 0, BITFRONT_FORWARD, "2=1X1=").location, 1, 0, 4, 0, 4);
    CHECK(bitfront_results_get(r, 1, &h) == BITFRONT_MISS);
    location(hit(r, 2, 0, 2, BITFRONT_FORWARD, "4=").location, 0, 0, 4, 0, 4);
    CHECK(bitfront_results_get(r, SIZE_MAX, &h) == BITFRONT_OUT_OF_RANGE);
    CHECK(bitfront_results_get(r, 0, NULL) == BITFRONT_INVALID_ARGUMENT);
    bitfront_results_free(r);

    targets[2] = invalid;
    CHECK(bitfront_score_many(q, targets, 3, NULL, out.rows) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_align_many(q, targets, 3, NULL, &r) == BITFRONT_INVALID_ARGUMENT && !r);
    CHECK(bitfront_score_many(q, &q, 1, NULL, NULL) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_align_many(q, NULL, 1, NULL, &r) == BITFRONT_INVALID_ARGUMENT && !r);
    CHECK(bitfront_score_many(q, &q, oversized_count, NULL, out.rows) == BITFRONT_OVERFLOW);
    CHECK(bitfront_align_many(q, &q, SIZE_MAX, NULL, &r) == BITFRONT_OVERFLOW && !r);
}

static void batch_score_limits(void) {
    bitfront_bytes query = STR("AB"), targets[] = { STR("A"), empty, query };
    bitfront_options o;
    bitfront_score_result rows[3];
    bitfront_results *r = (void *)rows; /* Non-NULL marker, not a live handle. */
    CHECK(bitfront_options_init(&o, sizeof o) == BITFRONT_OK);
    o.mode = BITFRONT_LOCAL;
    o.scoring = BITFRONT_AFFINE;
    o.has_cutoff = 1;
    o.cutoff = o.reward = UINT64_MAX;

    /* One match reaches the inclusive minimum exactly, two overflow. */
    pair(query, targets[0], &o, UINT64_MAX, 0, 1, 0, 1, "1=");
    rejected(query, query, &o, BITFRONT_OVERFLOW);
    CHECK(bitfront_score_many(query, targets, 2, &o, rows) == BITFRONT_OK);
    CHECK(rows[0].status == BITFRONT_OK && rows[0].score == UINT64_MAX);
    CHECK(rows[1].status == BITFRONT_MISS && rows[1].score == 0);

    /* A per-target computation error invalidates the entire batch. */
    CHECK(bitfront_score_many(query, targets, 3, &o, rows) == BITFRONT_OVERFLOW);
    CHECK(bitfront_align_many(query, targets, 3, &o, &r) == BITFRONT_OVERFLOW && !r);
}

static void searches(void) {
    uint8_t binary[] = "A\0\xff";
    uint8_t first[] = "bcA\0\xff" "BC";
    bitfront_bytes patterns[] = { STR(binary), STR("BC") };
    bitfront_bytes texts[] = { STR(first), empty, STR("a\0"), STR("\xff"), STR("a\0\xff") };
    bitfront_search_options o;
    bitfront_searcher *s;
    bitfront_results *r, *other;
    uint32_t found;
    const char *borrowed;
    CHECK(bitfront_search_options_init(&o, sizeof o) == BITFRONT_OK);
    o.alphabet = BITFRONT_LITERAL;
    o.mode = BITFRONT_ALL;
    o.ignore_case = 1;
    CHECK(bitfront_searcher_new(patterns, 2, &o, &s) == BITFRONT_OK);
    memset(binary, 0, sizeof binary); /* The panel owns the pattern now. */
    CHECK(bitfront_contains(s, texts[4], &found) == BITFRONT_OK && found == 1);
    CHECK(bitfront_contains(s, empty, &found) == BITFRONT_OK && !found);
    CHECK(bitfront_search(s, texts[2], &other) == BITFRONT_OK && other);
    CHECK(bitfront_results_count(other) == 0);
    bitfront_results_free(other);
    CHECK(bitfront_search_many(s, NULL, 0, &other) == BITFRONT_OK && other);
    CHECK(bitfront_results_count(other) == 0);
    bitfront_results_free(other);

    CHECK(bitfront_search_many(s, texts, 5, &r) == BITFRONT_OK);
    memset(first, 0, sizeof first);
    CHECK(bitfront_results_count(r) == 4); /* The split motif in records 2/3 must not match. */
    borrowed = hit(r, 0, 0, 0, BITFRONT_FORWARD, "3=").cigar;
    CHECK(bitfront_search(s, texts[4], &other) == BITFRONT_OK);
    bitfront_results_free(other);
    CHECK(bitfront_search_many(s, texts, oversized_count, &other) == BITFRONT_OVERFLOW && !other);
    CHECK(bitfront_search(s, invalid, &other) == BITFRONT_INVALID_ARGUMENT && !other);
    CHECK(bitfront_contains(s, texts[0], NULL) == BITFRONT_INVALID_ARGUMENT);
    bitfront_searcher_free(s);
    location(hit(r, 0, 0, 0, BITFRONT_FORWARD, "3=").location, 0, 0, 3, 2, 5);
    location(hit(r, 1, 1, 0, BITFRONT_FORWARD, "2=").location, 0, 0, 2, 0, 2);
    location(hit(r, 2, 1, 0, BITFRONT_FORWARD, "2=").location, 0, 0, 2, 5, 7);
    location(hit(r, 3, 0, 4, BITFRONT_FORWARD, "3=").location, 0, 0, 3, 0, 3);
    CHECK(!strcmp(borrowed, "3="));
    bitfront_results_free(r);

    patterns[0] = STR("AAC");
    CHECK(bitfront_searcher_new(patterns, 1, NULL, &s) == BITFRONT_OK);
    CHECK(bitfront_search(s, STR("ttgttcc"), &r) == BITFRONT_OK && bitfront_results_count(r) == 1);
    location(hit(r, 0, 0, 0, BITFRONT_REVERSE, "3=").location, 0, 0, 3, 2, 5);
    bitfront_results_free(r);
    bitfront_searcher_free(s);

    patterns[0] = STR("ACGA");
    o.alphabet = BITFRONT_DNA;
    o.ignore_case = 0;
    o.mode = BITFRONT_BEST;
    o.strands = BITFRONT_STRANDS_FORWARD;
    o.max_distance = 1;
    CHECK(bitfront_searcher_new(patterns, 1, &o, &s) == BITFRONT_OK);
    CHECK(bitfront_contains(s, STR("TTTT"), &found) == BITFRONT_OK && !found);
    CHECK(bitfront_search(s, STR("atga"), &r) == BITFRONT_OK && bitfront_results_count(r) == 1);
    location(hit(r, 0, 0, 0, BITFRONT_FORWARD, "1=1X2=").location, 1, 0, 4, 0, 4);
    bitfront_searcher_free(s);
    bitfront_results_free(r);
}

static void bad_panel(const bitfront_bytes *p, size_t n, const bitfront_search_options *o, bitfront_status status) {
    bitfront_searcher *s = (void *)&s;
    CHECK(bitfront_searcher_new(p, n, o, &s) == status && !s);
}

static void validation(void) {
    struct { bitfront_options prefix; uint64_t tail; } pair_storage;
    struct { bitfront_search_options prefix; uint64_t tail; } search_storage;
    bitfront_options *o = &pair_storage.prefix;
    bitfront_search_options *s = &search_storage.prefix;
    bitfront_bytes a = STR("A"), n = STR("N");
    bitfront_searcher *panel;
    bitfront_results *r;
    bitfront_hit h;
    uint32_t found;
    CHECK(bitfront_results_count(NULL) == 0);
    CHECK(bitfront_results_get(NULL, 0, &h) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_score(a, a, NULL, NULL) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_locate(a, a, NULL, NULL) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_align(a, a, NULL, NULL) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_searcher_new(&a, 1, NULL, NULL) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_contains(NULL, a, &found) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_search(NULL, a, &r) == BITFRONT_INVALID_ARGUMENT && !r);
    rejected(invalid, a, NULL, BITFRONT_INVALID_ARGUMENT);
    rejected(a, bytes(a.data, SIZE_MAX), NULL, BITFRONT_OVERFLOW);
    CHECK(bitfront_options_init(NULL, sizeof *o) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_options_init(o, 103) == BITFRONT_INVALID_OPTIONS);
    CHECK(bitfront_options_init(o, SIZE_MAX) == BITFRONT_OVERFLOW);
    pair_storage.tail = UINT64_MAX;
    /* A partial extension must never be read, written or advertised. */
    CHECK(bitfront_options_init(o, sizeof *o + 4) == BITFRONT_OK);
    CHECK(o->struct_size == sizeof *o && pair_storage.tail == UINT64_MAX);
    CHECK(bitfront_options_init(o, sizeof pair_storage) == BITFRONT_OK);
    CHECK(o->struct_size == sizeof *o && pair_storage.tail == UINT64_MAX);
    o->struct_size = (uint32_t)sizeof pair_storage; /* Simulate a newer caller. */
    pair(a, a, o, 0, 0, 1, 0, 1, "1=");
    o->struct_size = 103;
    rejected(a, a, o, BITFRONT_INVALID_OPTIONS);
    CHECK(bitfront_options_init(o, sizeof *o) == BITFRONT_OK);
    o->mode = UINT32_MAX;
    rejected(a, a, o, BITFRONT_INVALID_OPTIONS);
    o->mode = BITFRONT_ENDS_FREE;
    rejected(a, a, o, BITFRONT_INVALID_OPTIONS);
    o->scoring = BITFRONT_AFFINE;
    o->mode = UINT32_MAX;
    rejected(a, a, o, BITFRONT_INVALID_OPTIONS);
    o->mode = BITFRONT_ENDS_FREE;
    o->target_suffix = 2;
    rejected(a, a, o, BITFRONT_INVALID_OPTIONS);
    o->mode = BITFRONT_GLOBAL;
    o->target_suffix = 0;
    o->has_cutoff = 2;
    rejected(a, a, o, BITFRONT_INVALID_OPTIONS);
    o->has_cutoff = 0;
    o->scoring = UINT32_MAX;
    rejected(a, a, o, BITFRONT_INVALID_OPTIONS);
    o->scoring = BITFRONT_AFFINE;
    o->mismatch = 0;
    rejected(a, a, o, BITFRONT_INVALID_OPTIONS);
    o->mismatch = 1;
    o->gap_extend = UINT64_MAX / 2 + 1;
    rejected(STR("AA"), empty, o, BITFRONT_OVERFLOW);
    o->has_cutoff = 1;
    o->cutoff = UINT64_MAX;
    rejected(STR("AA"), empty, o, BITFRONT_MISS);
    o->has_cutoff = 0;
    o->gap_extend = 1;
    o->mode = BITFRONT_LOCAL;
    o->reward = 0;
    rejected(a, a, o, BITFRONT_INVALID_OPTIONS);

    CHECK(bitfront_search_options_init(NULL, sizeof *s) == BITFRONT_INVALID_ARGUMENT);
    CHECK(bitfront_search_options_init(s, 31) == BITFRONT_INVALID_OPTIONS);
    CHECK(bitfront_search_options_init(s, SIZE_MAX) == BITFRONT_OVERFLOW);
    search_storage.tail = UINT64_MAX;
    CHECK(bitfront_search_options_init(s, sizeof *s + 4) == BITFRONT_OK);
    CHECK(s->struct_size == sizeof *s && search_storage.tail == UINT64_MAX);
    CHECK(bitfront_search_options_init(s, sizeof search_storage) == BITFRONT_OK);
    CHECK(s->struct_size == sizeof *s && search_storage.tail == UINT64_MAX);
    s->struct_size = (uint32_t)sizeof search_storage;
    CHECK(bitfront_searcher_new(&a, 1, s, &panel) == BITFRONT_OK);
    bitfront_searcher_free(panel);
    s->struct_size = 31;
    bad_panel(&a, 1, s, BITFRONT_INVALID_OPTIONS);
    CHECK(bitfront_search_options_init(s, sizeof *s) == BITFRONT_OK);
    bad_panel(NULL, 1, s, BITFRONT_INVALID_ARGUMENT);
    bad_panel(&invalid, 1, s, BITFRONT_INVALID_ARGUMENT);
    bad_panel(&a, SIZE_MAX, s, BITFRONT_OVERFLOW);
    bad_panel(NULL, 0, s, BITFRONT_INVALID_PATTERN);
    bad_panel(&empty, 1, s, BITFRONT_INVALID_PATTERN);
    s->alphabet = BITFRONT_DNA;
    bad_panel(&n, 1, s, BITFRONT_INVALID_PATTERN);
    s->max_distance = 1;
    bad_panel(&a, 1, s, BITFRONT_INVALID_PATTERN);
    s->max_distance = 0;
    s->alphabet = UINT32_MAX;
    bad_panel(&a, 1, s, BITFRONT_INVALID_OPTIONS);
    s->alphabet = BITFRONT_IUPAC;
    s->mode = UINT32_MAX;
    bad_panel(&a, 1, s, BITFRONT_INVALID_OPTIONS);
    s->mode = BITFRONT_MINIMA;
    s->strands = UINT32_MAX;
    bad_panel(&a, 1, s, BITFRONT_INVALID_OPTIONS);
    s->strands = BITFRONT_STRANDS_AUTO;
    s->ignore_case = 2;
    bad_panel(&a, 1, s, BITFRONT_INVALID_OPTIONS);
    s->ignore_case = 0;
    s->max_n_frac = NAN;
    bad_panel(&a, 1, s, BITFRONT_INVALID_OPTIONS);
}

int main(void) {
    int i;
    CHECK(bitfront_abi_version() == BITFRONT_ABI_VERSION);
    CHECK(*bitfront_version() && !strcmp(bitfront_version(), BITFRONT_SDK_VERSION));
    CHECK(*bitfront_status_message(INT32_MAX));
    for (i = BITFRONT_PANIC; i <= BITFRONT_MISS; ++i) {
        const char *message = bitfront_status_message(i);
        CHECK(*message && strcmp(message, bitfront_status_message(INT32_MAX)) != 0);
    }
    alignments();
    validation();
    batch_score_limits();
    for (i = 0; i < 16; ++i) {
        batches();
        searches();
        bitfront_searcher_free(NULL);
        bitfront_results_free(NULL);
    }
    return 0;
}

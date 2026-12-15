/* An ABI 1 application. Keep independent of the installed bitfront.h, even
 * when newer headers add options, functions or constants. */
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE /* RTLD_NOLOAD under strict C99 */
#elif defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#endif
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif
#include "check.h"

typedef int32_t bitfront_status;
typedef struct bitfront_searcher bitfront_searcher;
typedef struct bitfront_results bitfront_results;
typedef struct bitfront_bytes {
    const uint8_t *data;
    size_t len;
} bitfront_bytes;
typedef struct bitfront_options {
    uint32_t struct_size, mode, scoring, has_cutoff;
    uint64_t cutoff, reward, mismatch, gap_open, gap_extend, second_gap_open, second_gap_extend;
    size_t query_prefix, query_suffix, target_prefix, target_suffix;
} bitfront_options;
typedef struct bitfront_search_options {
    uint32_t struct_size, alphabet, mode, strands, ignore_case;
    float max_n_frac;
    uint64_t max_distance;
} bitfront_search_options;
typedef struct bitfront_location {
    uint64_t score;
    size_t query_start, query_end, target_start, target_end;
} bitfront_location;
typedef struct bitfront_score_result {
    uint64_t score;
    bitfront_status status;
    uint32_t reserved;
} bitfront_score_result;
typedef struct bitfront_hit {
    bitfront_location location;
    size_t pattern_index, text_index;
    int32_t strand;
    uint32_t reserved;
    const char *cigar;
    size_t cigar_len;
} bitfront_hit;
#define V1(result, name, args) result name args;
#include "v1.inc"
#undef V1

/* Resolve every original spelling from the already loaded image. Don't load
 * a second copy, which could hide a reference to a different installation. */
static void exports(const char *path) {
#ifdef _WIN32
    HMODULE image = GetModuleHandleA("bitfront_1.dll");
    (void)path;
#define V1(result, name, args) CHECK(GetProcAddress(image, #name) != NULL);
#else
    void *image = dlopen(path, RTLD_NOW | RTLD_NOLOAD);
#define V1(result, name, args) CHECK(dlsym(image, #name) != NULL);
#endif
    CHECK(image != NULL);
#include "v1.inc"
#undef V1
#ifndef _WIN32
    CHECK(dlclose(image) == 0);
#endif
}

int main(int argc, char **argv) {
    const bitfront_bytes query = { (const uint8_t *)"AAC", 3 };
    const bitfront_bytes targets[] = { { (const uint8_t *)"AGC", 3 }, query };
    struct { bitfront_options value; uint64_t guard; } pair;
    struct { bitfront_search_options value; uint64_t guard; } search;
    bitfront_options *o = &pair.value;
    bitfront_search_options *s = &search.value;
    bitfront_results *r;
    bitfront_searcher *panel;
    bitfront_score_result batch[2];
    bitfront_location loc;
    bitfront_hit hit;
    uint64_t score;
    uint32_t found;

    CHECK(argc == 2);
    exports(argv[1]);
    CHECK(bitfront_abi_version() == 1 && *bitfront_version());
    CHECK(*bitfront_status_message(-1));
    pair.guard = search.guard = UINT64_MAX;
    CHECK(bitfront_options_init(o, sizeof *o) == 0);
    CHECK(o->struct_size == 104 && pair.guard == UINT64_MAX);
    CHECK(!o->mode && !o->scoring && !o->has_cutoff && !o->cutoff);
    CHECK(o->reward == 2 && o->mismatch == 1 && !o->gap_open && o->gap_extend == 2);
    CHECK(!o->second_gap_open && o->second_gap_extend == 1);
    CHECK(!o->query_prefix && !o->query_suffix && !o->target_prefix && !o->target_suffix);
    CHECK(bitfront_score(query, targets[0], o, &score) == 0 && score == 1);
    CHECK(bitfront_locate(query, targets[0], o, &loc) == 0 && loc.score == 1);
    CHECK(!loc.query_start && loc.query_end == 3 && !loc.target_start && loc.target_end == 3);
    CHECK(bitfront_align(query, targets[0], o, &r) == 0 && bitfront_results_count(r) == 1);
    CHECK(bitfront_results_get(r, 0, &hit) == 0 && hit.location.score == 1);
    CHECK(hit.cigar_len == 6 && !strcmp(hit.cigar, "1=1X1="));
    bitfront_results_free(r);

    o->has_cutoff = 1;
    CHECK(bitfront_score_many(query, targets, 2, o, batch) == 0);
    CHECK(batch[0].status == 1 && !batch[0].score && !batch[0].reserved);
    CHECK(batch[1].status == 0 && !batch[1].score && !batch[1].reserved);
    CHECK(bitfront_align_many(query, targets, 2, o, &r) == 0 && bitfront_results_count(r) == 2);
    CHECK(bitfront_results_get(r, 0, &hit) == 1);
    CHECK(bitfront_results_get(r, 1, &hit) == 0 && hit.text_index == 1);
    bitfront_results_free(r);

    CHECK(bitfront_search_options_init(s, sizeof *s) == 0);
    CHECK(s->struct_size == 32 && search.guard == UINT64_MAX);
    CHECK(!s->alphabet && !s->mode && !s->strands && !s->ignore_case);
    CHECK(s->max_n_frac == 0.2f && !s->max_distance);
    CHECK(bitfront_searcher_new(&query, 1, s, &panel) == 0);
    CHECK(bitfront_contains(panel, targets[0], &found) == 0 && !found);
    CHECK(bitfront_search(panel, query, &r) == 0 && bitfront_results_count(r) == 1);
    bitfront_results_free(r);
    CHECK(bitfront_search_many(panel, targets, 2, &r) == 0 && bitfront_results_count(r) == 1);
    bitfront_searcher_free(panel);
    CHECK(bitfront_results_get(r, 0, &hit) == 0 && !hit.location.score);
    CHECK(!hit.pattern_index && hit.text_index == 1 && hit.strand == 1 && !hit.reserved);
    CHECK(hit.cigar_len == 2 && !strcmp(hit.cigar, "3="));
    bitfront_results_free(r);
    return 0;
}

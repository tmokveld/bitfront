#ifndef MINIMAP_CAPTURE_H
#define MINIMAP_CAPTURE_H

#include <time.h>
#include "minimap.h"
#include "ksw2.h"

/* Only for minimap2 -t1: one writer, in call order. */
enum bench_kind {
    BENCH_FILL, BENCH_RETRY, BENCH_LEFT, BENCH_RIGHT, BENCH_INVERSION,
    BENCH_LL_ZDROP, BENCH_LL_SEED, BENCH_LL_INVERSION,
    BENCH_SPLICE, BENCH_SPLICE_SR, BENCH_KINDS
};

static inline uint64_t bench_now(void)
{
#ifdef __APPLE__
    /* Darwin's CLOCK_MONOTONIC rounds to microseconds, longer than some SR calls. */
    return clock_gettime_nsec_np(CLOCK_MONOTONIC_RAW);
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000 + ts.tv_nsec;
#endif
}

extern uint64_t bench_skipped, bench_ungapped;
void bench_open(void);
void bench_close(uint64_t map_ns);
void bench_count(enum bench_kind kind, uint64_t ns);
void bench_local(enum bench_kind kind, uint64_t ns, const mm_mapopt_t *opt,
                 int qlen, const uint8_t *query, int tlen, const uint8_t *target,
                 const int8_t *mat, int score, int qe, int te);
void bench_pair(enum bench_kind kind, uint64_t ns, const mm_mapopt_t *opt,
                int qlen, const uint8_t *query, int tlen, const uint8_t *target,
                const int8_t *mat, int w, int zdrop, int bonus, int flag, const ksw_extz_t *ez);

#endif

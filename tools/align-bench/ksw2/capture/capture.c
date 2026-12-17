#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "capture.h"

static const char *const names[BENCH_KINDS] = {
    "fill", "retry", "left", "right", "inversion",
    "ll_zdrop", "ll_seed", "ll_inversion", "splice", "splice_sr"
};
static struct metric { uint64_t calls, ns; } metrics[BENCH_KINDS], canonical;
static uint64_t serial, pairs, extz2, dropped;
uint64_t bench_skipped, bench_ungapped;
static FILE *trace;

void bench_open(void)
{
    const char *path = getenv("MM_BENCH_TSV");
    if (!path) return;
    trace = fopen(path, "w");
    if (!trace) {
        perror(path);
        exit(EXIT_FAILURE);
    }
    fputs("id\tkind\tqlen\ttlen\ta\tb\tq\te\tq2\te2\tamb\tw\tzdrop\tbonus\tflag\t"
          "score\tdropped\tmax\tmax_q\tmax_t\tmqe\tmqe_t\treach\tcigar\tquery\ttarget\n", trace);
}

void bench_count(enum bench_kind kind, uint64_t ns)
{
    ++metrics[kind].calls;
    metrics[kind].ns += ns;
}

static void sequences(int qlen, const uint8_t *query, int tlen, const uint8_t *target)
{
    fputc('\t', trace);
    for (int i = 0; i < qlen; ++i) fputc("ACGTN"[query[i]], trace);
    fputc('\t', trace);
    for (int i = 0; i < tlen; ++i) fputc("ACGTN"[target[i]], trace);
    fputc('\n', trace);
}

void bench_local(enum bench_kind kind, uint64_t ns, const mm_mapopt_t *opt,
                 int qlen, const uint8_t *query, int tlen, const uint8_t *target,
                 const int8_t *mat, int score, int qe, int te)
{
    bench_count(kind, ns);
    if (!trace) return;
    fprintf(trace, "%" PRIu64 "\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t-1\t-1\t-1\t0\t"
            "%d\t0\t%d\t%d\t%d\t0\t-1\t0\t*",
            ++serial, names[kind], qlen, tlen, mat[0], -mat[1], opt->q, opt->e,
            opt->q, opt->e, -mat[24], score, score, qe, te);
    sequences(qlen, query, tlen, target);
}

void bench_pair(enum bench_kind kind, uint64_t ns, const mm_mapopt_t *opt,
                int qlen, const uint8_t *query, int tlen, const uint8_t *target,
                const int8_t *mat, int w, int zdrop, int bonus, int flag, const ksw_extz_t *ez)
{
    bench_count(kind, ns);
    ++pairs;
    extz2 += opt->q == opt->q2 && opt->e == opt->e2;
    dropped += ez->zdropped;
    /* Candidate fixed endpoints, not a claim of optimality. Do the alphabet
       check after the kernel clock stops; the map-only control omits it. */
    if (kind == BENCH_FILL && flag == KSW_EZ_APPROX_MAX && !ez->zdropped &&
        ez->score != KSW_NEG_INF && ez->n_cigar > 0 &&
        !memchr(query, 4, qlen) && !memchr(target, 4, tlen)) {
        ++canonical.calls;
        canonical.ns += ns;
    }
    if (!trace) return;
    fprintf(trace, "%" PRIu64 "\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t"
            "%d\t%d\t%u\t%d\t%d\t%d\t%d\t%d\t",
            ++serial, names[kind], qlen, tlen, mat[0], -mat[1], opt->q, opt->e,
            opt->q2, opt->e2, -mat[24], w, zdrop, bonus, flag, ez->score,
            (int)ez->zdropped, (unsigned)ez->max, ez->max_q, ez->max_t,
            ez->mqe, ez->mqe_t, ez->reach_end);
    if (!ez->n_cigar) fputc('*', trace);
    for (int i = 0; i < ez->n_cigar; ++i)
        fprintf(trace, "%u%c", ez->cigar[i] >> 4, MM_CIGAR_STR[ez->cigar[i] & 15]);
    sequences(qlen, query, tlen, target);
}

static void report(const char *name, struct metric m)
{
    fprintf(stderr, " %s_calls=%" PRIu64 " %s_ns=%" PRIu64, name, m.calls, name, m.ns);
}

void bench_close(uint64_t map_ns)
{
    if (trace && (ferror(trace) || fclose(trace))) {
        perror("writing MM_BENCH_TSV");
        exit(EXIT_FAILURE);
    }
    uint64_t ksw_ns = 0, pair_ns = 0;
    fprintf(stderr, "KSW_TIMES map_ns=%" PRIu64, map_ns);
    for (int k = 0; k < BENCH_KINDS; ++k) {
        report(names[k], metrics[k]);
        ksw_ns += metrics[k].ns;
        if (k <= BENCH_INVERSION) pair_ns += metrics[k].ns;
    }
    report("canonical_fill", canonical);
    fprintf(stderr, " ksw_ns=%" PRIu64 " pair_ns=%" PRIu64 " extd2_calls=%" PRIu64
            " extz2_calls=%" PRIu64 " dropped=%" PRIu64 " ungapped=%" PRIu64 " skipped=%" PRIu64 "\n",
            ksw_ns, pair_ns, pairs - extz2, extz2, dropped, bench_ungapped, bench_skipped);
}

/* Replace only first-pass gap fills. End extensions, Z-drop retries, spliced,
 * ambiguous and banded calls stay with KSW2. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "fill.h"

int32_t bf_fill(const int32_t *scheme, int32_t qlen, const uint8_t *query, int32_t tlen, const uint8_t *target,
                int32_t *score, const uint32_t **cigar);

static const char *const names[] = {"ksw", "equal", "bitfront", "check"};
enum {KSW, EQUAL, BITFRONT, CHECK};
static int mode, stats;
static const char *next;
static struct {
	uint64_t fills, taken, retries, ns, ties, wrong;
} seen;

static uint64_t now(void)
{
#ifdef __APPLE__
	return clock_gettime_nsec_np(CLOCK_MONOTONIC_RAW);
#else
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return (uint64_t)ts.tv_sec * 1000000000 + ts.tv_nsec;
#endif
}

static void report(void)
{
	fprintf(stderr, "FILL_STATS fills=%llu taken=%llu retries=%llu ns=%llu ties=%llu wrong=%llu\n",
	        (unsigned long long)seen.fills, (unsigned long long)seen.taken, (unsigned long long)seen.retries,
	        (unsigned long long)seen.ns, (unsigned long long)seen.ties, (unsigned long long)seen.wrong);
}

void mm_fill_next(void)
{
	static int started;
	if (!started) {
		started = 1;
		next = getenv("MM_FILL");
		stats = getenv("MM_FILL_STATS") != 0;
		if (stats) atexit(report);
	}
	if (!next || !*next) return;
	size_t n = strcspn(next, ",");
	for (mode = 0; mode <= CHECK; ++mode)
		if (strlen(names[mode]) == n && !strncmp(names[mode], next, n)) break;
	if (mode > CHECK || (mode == CHECK && !stats)) {
		fprintf(stderr, "bad MM_FILL at '%s' (check needs MM_FILL_STATS)\n", next);
		exit(1);
	}
	next += n + (next[n] == ',');
}

static void ksw(void *km, const mm_mapopt_t *o, int n, const uint8_t *q, int m, const uint8_t *t,
                const int8_t *mat, int w, int z, int bonus, int flag, ksw_extz_t *ez)
{
	if (o->q == o->q2 && o->e == o->e2)
		ksw_extz2_sse(km, n, q, m, t, 5, mat, o->q, o->e, w, z, bonus, flag, ez);
	else
		ksw_extd2_sse(km, n, q, m, t, 5, mat, o->q, o->e, o->q2, o->e2, w, z, bonus, flag, ez);
}

/* All matches is the only optimum when every other path loses a match. */
static int equal(void *km, const mm_mapopt_t *o, int n, const uint8_t *q, int m, const uint8_t *t, ksw_extz_t *ez)
{
	int i;
	if (n != m || memcmp(q, t, n)) return 0;
	for (i = 0; i < n; ++i)
		if (q[i] > 3) return 0;
	ksw_reset_extz(ez);
	ez->score = n * o->a;
	ez->cigar = ksw_push_cigar(km, &ez->n_cigar, &ez->m_cigar, ez->cigar, KSW_CIGAR_MATCH, n);
	return 1;
}

static int bitfront(void *km, const mm_mapopt_t *o, int n, const uint8_t *q, int m, const uint8_t *t, ksw_extz_t *ez)
{
	const int32_t scheme[6] = {o->a, o->b, o->q, o->e, o->q2, o->e2};
	const uint32_t *cigar;
	int32_t score;
	int words = bf_fill(scheme, n, q, m, t, &score, &cigar);
	if (!words) return 0;
	ksw_reset_extz(ez);
	if (words > ez->m_cigar) {
		ez->m_cigar = words;
		ez->cigar = (uint32_t*)krealloc(km, ez->cigar, (size_t)words << 2);
	}
	memcpy(ez->cigar, cigar, (size_t)words << 2);
	ez->n_cigar = words;
	ez->score = score;
	return 1;
}

/* Independent of both solvers: price the path against the mapper's matrix. */
static int replay(const mm_mapopt_t *o, int n, const uint8_t *q, int m, const uint8_t *t, const int8_t *mat, const ksw_extz_t *ez)
{
	int i = 0, j = 0, k, l, score = 0;
	for (k = 0; k < ez->n_cigar; ++k) {
		int op = ez->cigar[k] & 15, len = ez->cigar[k] >> 4;
		int a = o->q + o->e * len, b = o->q2 + o->e2 * len;
		if (op != KSW_CIGAR_DEL && len > n - i) return KSW_NEG_INF;
		if (op != KSW_CIGAR_INS && len > m - j) return KSW_NEG_INF;
		if (op == KSW_CIGAR_MATCH)
			for (l = 0; l < len; ++l) score += mat[t[j++] * 5 + q[i++]];
		else if (op == KSW_CIGAR_INS) i += len, score -= a < b? a : b;
		else if (op == KSW_CIGAR_DEL) j += len, score -= a < b? a : b;
		else return KSW_NEG_INF;
	}
	return i == n && j == m? score : KSW_NEG_INF;
}

int mm_fill(void *km, const mm_mapopt_t *o, int n, const uint8_t *q, int m, const uint8_t *t,
            const int8_t *mat, int w, int z, int bonus, int flag, ksw_extz_t *ez)
{
	uint64_t start = 0;
	int done = 0;
	if (mode == KSW && !stats) return 0;
	if (flag != KSW_EZ_APPROX_MAX) {
		seen.retries += stats && flag == 0;
		return 0;
	}
	if (stats) start = now();
	if (n > 0 && m > 0 && (w < 0 || w >= (n > m? n : m)))
		done = mode == EQUAL? equal(km, o, n, q, m, t, ez) : mode >= BITFRONT? bitfront(km, o, n, q, m, t, ez) : 0;
	if (!stats) return done;
	if (!done) ksw(km, o, n, q, m, t, mat, w, z, bonus, flag, ez);
	seen.ns += now() - start;
	++seen.fills, seen.taken += done;
	if (mode == CHECK && done) {
		ksw_extz_t ref;
		memset(&ref, 0, sizeof(ref));
		ksw(km, o, n, q, m, t, mat, w, z, bonus, flag, &ref);
		if (ref.score != ez->score || replay(o, n, q, m, t, mat, ez) != ez->score) {
			++seen.wrong;
			fprintf(stderr, "FILL_WRONG qlen=%d tlen=%d ksw=%d bitfront=%d\n", n, m, ref.score, ez->score);
		}
		seen.ties += ref.n_cigar != ez->n_cigar || memcmp(ref.cigar, ez->cigar, (size_t)ref.n_cigar << 2);
		kfree(km, ref.cigar);
	}
	return 1;
}

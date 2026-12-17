// Keep ksw_extz_t (including its C bitfields) and the arena on the C side.
#include <stdlib.h>
#include "ksw2.h"

typedef struct {
    void *km;
    ksw_extz_t ez;
    int8_t mat[25], q, e, q2, e2;
} workspace;

workspace *bf_ksw_new(int pooled, const int *s) {
    workspace *ws = calloc(1, sizeof(*ws));
    if (!ws) abort();
    if (pooled) ws->km = km_init();
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            ws->mat[5*i+j] = i == 4 || j == 4 ? -s[6] : i == j ? s[0] : -s[1];
    ws->q = s[2]; ws->e = s[3]; ws->q2 = s[4]; ws->e2 = s[5];
    return ws;
}

void bf_ksw_free(workspace *ws) {
    kfree(ws->km, ws->ez.cigar);
    km_destroy(ws->km);
    free(ws);
}

int bf_ksw_run(workspace *ws, int n, const uint8_t *query, int m, const uint8_t *target,
               int w, int z, int bonus, int flags) {
    if (ws->q == ws->q2 && ws->e == ws->e2)
        ksw_extz2_sse(ws->km, n, query, m, target, 5, ws->mat, ws->q, ws->e,
                      w, z, bonus, flags, &ws->ez);
    else
        ksw_extd2_sse(ws->km, n, query, m, target, 5, ws->mat, ws->q, ws->e,
                      ws->q2, ws->e2, w, z, bonus, flags, &ws->ez);
    return ws->ez.score;
}

// mm_test_zdrop constructs a fresh profile per reverse-complement test.
int bf_ksw_local(workspace *ws, int n, const uint8_t *query, int m, const uint8_t *target) {
    void *profile = ksw_ll_qinit(ws->km, 2, n, query, 5, ws->mat);
    ws->ez.score = ksw_ll_i16(profile, m, target, ws->q, ws->e, &ws->ez.max_q, &ws->ez.max_t);
    kfree(ws->km, profile);
    return ws->ez.score;
}

// Validation only. CIGAR is valid until the next call or workspace destruction.
const uint32_t *bf_ksw_result(const workspace *ws, int *out) {
    const ksw_extz_t *ez = &ws->ez;
    out[0] = ez->score; out[1] = ez->zdropped; out[2] = ez->max;
    out[3] = ez->max_q; out[4] = ez->max_t; out[5] = ez->mqe;
    out[6] = ez->mqe_t; out[7] = ez->reach_end; out[8] = ez->n_cigar;
    return ez->cigar;
}

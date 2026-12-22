#ifndef MINIMAP_FILL_H
#define MINIMAP_FILL_H

#include "minimap.h"
#include "ksw2.h"

/* MM_FILL lists the solver for each query file: ksw, equal, bitfront or check.
 * The last one repeats. MM_FILL_STATS=1 clocks and counts fills, for -t1 only. */
void mm_fill_next(void);
int mm_fill(void *km, const mm_mapopt_t *opt, int qlen, const uint8_t *query, int tlen, const uint8_t *target,
            const int8_t *mat, int w, int zdrop, int end_bonus, int flag, ksw_extz_t *ez);

#endif

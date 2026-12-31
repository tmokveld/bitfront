#include <bitfront.h>
#include <inttypes.h>
#include <stdio.h>

int main(void) {
    static const uint8_t gfa[] =
        "S\tleft\tGGA\nS\tright\tCTAA\nL\tleft\t+\tright\t+\t0M\n";
    const bitfront_bytes data = {gfa, sizeof gfa - 1};
    const bitfront_bytes queries[] = {
        {(const uint8_t *)"ACT", 3}, {(const uint8_t *)"ZZZ", 3}
    };
    bitfront_graph *graph = NULL;
    bitfront_graph_results *results = NULL;
    bitfront_options o;
    bitfront_status s = bitfront_options_init(&o, sizeof o);
    if (s == BITFRONT_OK) s = bitfront_graph_read(data, &graph);
    if (s == BITFRONT_OK) {
        o.mode = BITFRONT_INFIX;
        o.scoring = BITFRONT_AFFINE;
        o.mismatch = 2;
        o.gap_open = 5;
        o.gap_extend = 1;
        o.has_cutoff = 1;
        o.cutoff = 0;
        s = bitfront_graph_align_many(graph, queries, 2, &o, NULL, &results);
    }
    bitfront_graph_free(graph);
    if (s == BITFRONT_OK) {
        for (size_t i = 0; i < bitfront_graph_results_count(results); ++i) {
            bitfront_graph_hit hit;
            s = bitfront_graph_results_get(results, i, &hit);
            if (s == BITFRONT_MISS) {
                printf("%zu miss\n", i);
                s = BITFRONT_OK;
            } else if (s == BITFRONT_OK) {
                printf("%zu score=%" PRIu64 " cuts=%zu,%zu cigar=%s\n",
                       i, hit.score, hit.start_cut, hit.end_cut, hit.cigar);
            } else {
                break;
            }
        }
    }
    if (s != BITFRONT_OK) fprintf(stderr, "%s\n", bitfront_status_message(s));
    bitfront_graph_results_free(results);
    return s != BITFRONT_OK;
}

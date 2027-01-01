#include <bitfront.h>
#include <inttypes.h>
#include <stdio.h>

int main(void) {
    static const uint8_t gfa[] = "S\tref\tGGAC\n";
    const bitfront_bytes data = {gfa, sizeof gfa - 1};
    const bitfront_bytes reads[] = {
        {(const uint8_t *)"GTCC", 4}, {(const uint8_t *)"GGAC", 4},
        {(const uint8_t *)"AAAA", 4}
    };
    const bitfront_graph_bound limits[] = {{0, 1, 0}, {0, 0, 0}, {0, 1, 0}};
    bitfront_graph *graph = NULL;
    bitfront_graph_score_result scores[3];
    bitfront_status s = bitfront_graph_read(data, &graph);
    if (s == BITFRONT_OK) {
        /* NULL options select unit costs. No paths are built. */
        s = bitfront_graph_score_many_stranded(
            graph, reads, 3, NULL, limits, BITFRONT_STRANDS_BOTH, scores);
    }
    bitfront_graph_free(graph);
    if (s != BITFRONT_OK) {
        fprintf(stderr, "%s\n", bitfront_status_message(s));
        return 1;
    }
    for (size_t i = 0; i < 3; ++i) {
        if (scores[i].status == BITFRONT_OK) {
            printf("%zu %c %" PRIu64 "\n", i,
                   scores[i].strand == BITFRONT_REVERSE ? '-' : '+', scores[i].score);
        } else {
            printf("%zu %s\n", i, bitfront_status_message(scores[i].status));
        }
    }
    return 0;
}

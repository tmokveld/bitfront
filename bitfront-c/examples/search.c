#include <bitfront.h>
#include <inttypes.h>
#include <stdio.h>

int main(void) {
    const bitfront_bytes patterns[] = {
        {(const uint8_t *)"ACGTAC", 6}, {(const uint8_t *)"CATG", 4}
    };
    const bitfront_bytes texts[] = {
        {(const uint8_t *)"TTACGATACGG", 11}, {(const uint8_t *)"CATG", 4}
    };
    bitfront_search_options options;
    bitfront_searcher *panel = NULL;
    bitfront_results *results = NULL;
    bitfront_status s = bitfront_search_options_init(&options, sizeof options);
    if (s == BITFRONT_OK) {
        options.alphabet = BITFRONT_LITERAL;
        options.mode = BITFRONT_BEST;
        options.max_distance = 1;
        s = bitfront_searcher_new(patterns, 2, &options, &panel);
    }
    if (s == BITFRONT_OK) {
        s = bitfront_search_many(panel, texts, 2, &results);
        /* Reuse panel for more batches here. The results own their paths. */
    }
    bitfront_searcher_free(panel);
    for (size_t i = 0; i < bitfront_results_count(results); ++i) {
        bitfront_hit hit;
        s = bitfront_results_get(results, i, &hit);
        if (s != BITFRONT_OK) break;
        printf("record=%zu pattern=%zu score=%" PRIu64 " target=[%zu,%zu) cigar=%s\n",
               hit.text_index, hit.pattern_index, hit.location.score,
               hit.location.target_start, hit.location.target_end, hit.cigar);
    }
    bitfront_results_free(results);
    if (s != BITFRONT_OK) {
        fprintf(stderr, "%s\n", bitfront_status_message(s));
        return 1;
    }
    return 0;
}

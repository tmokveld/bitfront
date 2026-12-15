#include <bitfront.h>
#include <inttypes.h>
#include <stdio.h>

int main(void) {
    const bitfront_bytes read = {(const uint8_t *)"ACGTAC", 6};
    const bitfront_bytes reference = {(const uint8_t *)"TTACGATACGG", 11};
    bitfront_options options;
    bitfront_results *results = NULL;
    bitfront_hit hit;

    bitfront_status s = bitfront_options_init(&options, sizeof options);
    if (s == BITFRONT_OK) {
        options.mode = BITFRONT_INFIX;
        s = bitfront_align(read, reference, &options, &results);
    }
    if (s == BITFRONT_OK) {
        s = bitfront_results_get(results, 0, &hit);
    }
    if (s == BITFRONT_OK) {
        printf("score=%" PRIu64 " target=[%zu,%zu) cigar=%s\n",
               hit.location.score, hit.location.target_start,
               hit.location.target_end, hit.cigar);
    } else {
        fprintf(stderr, "%s\n", bitfront_status_message(s));
    }
    bitfront_results_free(results); /* also releases hit.cigar */
    return s != BITFRONT_OK;
}

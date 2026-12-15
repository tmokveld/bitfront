#include <bitfront.h>
#include <inttypes.h>
#include <stdio.h>

int main(void) {
    const uint8_t a[] = {'A', 0, 0xff};
    const uint8_t b[] = {'A', 0, 'T'};
    bitfront_bytes query = {a, sizeof a};
    bitfront_bytes target = {b, sizeof b};
    bitfront_options options;
    uint64_t distance;

    bitfront_status s = bitfront_options_init(&options, sizeof options);
    if (s == BITFRONT_OK) {
        options.has_cutoff = 1;
        options.cutoff = 1;
        s = bitfront_score(query, target, &options, &distance);
    }
    if (s == BITFRONT_MISS) {
        puts("distance exceeds cutoff");
    } else if (s == BITFRONT_OK) {
        printf("distance=%" PRIu64 "\n", distance);
    } else {
        fprintf(stderr, "%s\n", bitfront_status_message(s));
        return 1;
    }
    return 0;
}

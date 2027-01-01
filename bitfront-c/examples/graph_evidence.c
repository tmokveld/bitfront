/* Compare strands without traceback, then count paired reads on a fixed DAG. */
#include <bitfront.h>
#include <inttypes.h>
#include <stdio.h>
#include <string.h>

static bitfront_bytes text(const char *s) {
    bitfront_bytes b = {(const uint8_t *)s, strlen(s)};
    return b;
}

int main(void) {
    bitfront_graph *graph = NULL;
    bitfront_graph_support *counts = NULL;
    bitfront_graph_strand_evidence score;
    bitfront_graph_support_summary summary;
    bitfront_graph_progress progress;
    bitfront_options options;
    const bitfront_bytes reads[] = {text("GGAC"), text("GTCC"), text("ACT"), text("AAAA")};
    const uint32_t both = BITFRONT_STRANDS_BOTH;
    int result = 1;
    if (bitfront_options_init(&options, sizeof options) != BITFRONT_OK) return 1;
    options.mode = BITFRONT_INFIX;
    options.scoring = BITFRONT_AFFINE;
    options.mismatch = 2;
    options.gap_open = 5;
    options.gap_extend = 1;
    if (bitfront_graph_read(text("S\tref\tGGAC\n"), &graph) != BITFRONT_OK) return 1;
    if (bitfront_graph_score_evidence(graph, reads[1], &options, both, &score) != BITFRONT_OK ||
        score.winner.status != BITFRONT_OK || !score.has_margin) goto done;
    printf("Reverse won by %" PRIu64 "\n", score.margin);
    options.has_cutoff = 1;
    options.cutoff = 0;
    if (bitfront_graph_support_new(graph, both, BITFRONT_SUPPORT_EXCLUDE_STRAND_TIES,
                                   &counts) != BITFRONT_OK) goto done;
    if (bitfront_graph_support_align_many(counts, reads, 4, &options, NULL, &progress) != BITFRONT_OK ||
        progress.status != BITFRONT_OK || progress.processed != 4) goto done;
    if (bitfront_graph_support_totals(counts, &summary) != BITFRONT_OK) goto done;
    printf("%" PRIu64 " accepted reads, %" PRIu64 " traversals\n", summary.accepted, summary.traversals);
    result = (score.winner.strand == BITFRONT_REVERSE && summary.accepted == 2 &&
              summary.traversals == 6) ? 0 : 1;
done:
    bitfront_graph_support_free(counts);
    bitfront_graph_free(graph);
    return result;
}

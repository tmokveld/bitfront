#include <bitfront.h>
#include <iostream>
#include <memory>

int main() {
    const uint8_t gfa[] = "S\tref\tGGAC\n";
    const uint8_t query[] = "TTTGTCCA";
    bitfront_graph *raw;
    if (bitfront_graph_read({gfa, sizeof gfa - 1}, &raw) != BITFRONT_OK) return 1;
    std::unique_ptr<bitfront_graph, decltype(&bitfront_graph_free)> graph(raw, bitfront_graph_free);
    bitfront_options options;
    if (bitfront_options_init(&options, sizeof options) != BITFRONT_OK) return 1;
    options.mode = BITFRONT_LOCAL;
    bitfront_graph_results *owned;
    auto status = bitfront_graph_align_stranded(
        graph.get(), {query, sizeof query - 1}, &options, BITFRONT_STRANDS_BOTH, &owned);
    if (status != BITFRONT_OK) {
        std::cerr << bitfront_status_message(status) << '\n';
        return 1;
    }
    std::unique_ptr<bitfront_graph_results, decltype(&bitfront_graph_results_free)>
        results(owned, bitfront_graph_results_free);
    graph.reset(); // The result owns the edits and walk.
    bitfront_graph_hit hit;
    int32_t strand;
    if (bitfront_graph_results_get(results.get(), 0, &hit) != BITFRONT_OK ||
        bitfront_graph_results_strand(results.get(), 0, &strand) != BITFRONT_OK) return 1;
    // Original query [3,7), reverse strand, forward graph CIGAR 4=.
    std::cout << hit.query_start << ' ' << hit.query_end << ' '
              << (strand == BITFRONT_REVERSE ? '-' : '+') << ' ' << hit.cigar << '\n';
}

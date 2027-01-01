// One winning strand but two exact walks. Keep the report alive for both views.
#include <bitfront.h>
#include <iostream>
#include <memory>

int main() {
    const uint8_t gfa[] =
        "S\ta\tA\nS\tc\tC\nS\td\tC\nS\tt\tT\n"
        "L\ta\t+\tc\t+\t0M\nL\ta\t+\td\t+\t0M\n"
        "L\tc\t+\tt\t+\t0M\nL\td\t+\tt\t+\t0M\n";
    const uint8_t read[] = "ACT";
    bitfront_graph *raw;
    if (bitfront_graph_read({gfa, sizeof gfa - 1}, &raw) != BITFRONT_OK) return 1;
    std::unique_ptr<bitfront_graph, decltype(&bitfront_graph_free)> graph(raw, bitfront_graph_free);
    bitfront_graph_report *owned;
    auto flags = BITFRONT_GRAPH_STRAND_EVIDENCE | BITFRONT_GRAPH_ALTERNATIVE;
    if (bitfront_graph_align_report(graph.get(), {read, 3}, nullptr, BITFRONT_STRANDS_BOTH,
                                    flags, &owned) != BITFRONT_OK) return 1;
    std::unique_ptr<bitfront_graph_report, decltype(&bitfront_graph_report_free)>
        report(owned, bitfront_graph_report_free);
    graph.reset();
    bitfront_graph_strand_evidence strands;
    bitfront_graph_walk_evidence walk;
    if (bitfront_graph_report_strands(owned, 0, &strands) != BITFRONT_OK ||
        bitfront_graph_report_walk(owned, 0, &walk) != BITFRONT_OK ||
        strands.winner.status != BITFRONT_OK || strands.tied != 0 || walk.tied != 1) return 1;
    for (const auto *view : {bitfront_graph_report_winners(owned),
                             bitfront_graph_report_alternatives(owned)}) {
        bitfront_graph_hit h;
        size_t id;
        if (bitfront_graph_results_get(view, 0, &h) != BITFRONT_OK ||
            bitfront_graph_results_vertex(view, 0, 1, &id) != BITFRONT_OK) return 1;
        std::cout << "Through vertex " << id << " with " << h.cigar << '\n';
    }
}

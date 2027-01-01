#ifndef BITFRONT_H
#define BITFRONT_H

/* Bitfront C ABI 1. C99 or C++, default platform C calling convention and
 * natural alignment (do not pack). All lengths and offsets count bytes.
 *
 * Quick start: pass NULL options for global edit distance with no cutoff.
 *   bitfront_bytes q = { (const uint8_t *)"ACGT", 4 };
 *   bitfront_bytes t = { (const uint8_t *)"ACT", 3 };
 *   uint64_t distance;
 *   bitfront_status s = bitfront_score(q, t, NULL, &distance);
 *   // s == BITFRONT_OK, distance == 1
 */
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define BITFRONT_ABI_VERSION 1u

typedef int32_t bitfront_status;
#define BITFRONT_OK                 0
#define BITFRONT_MISS               1  /* optimum outside the inclusive cutoff */
#define BITFRONT_INVALID_ARGUMENT (-1) /* null, misaligned or invalid argument */
#define BITFRONT_INVALID_OPTIONS  (-2) /* size, mode, flags, scoring or free ends */
#define BITFRONT_OVERFLOW         (-3) /* length, dimensions, storage or score */
#define BITFRONT_INVALID_PATTERN  (-4) /* empty panel, alphabet or edit limit */
#define BITFRONT_OUT_OF_RANGE     (-5) /* result index out of bounds */
#define BITFRONT_PANIC            (-6) /* internal failure */
#define BITFRONT_INVALID_GRAPH    (-7) /* graph data, topology or ID */
#define BITFRONT_INVALID_DNA      (-8) /* query byte outside DNA IUPAC */
#define BITFRONT_INVALID_EVIDENCE (-9) /* missing or incompatible graph evidence or placement */

/* The ABI major is independent of the package version. Existing ABI 1
 * binaries can load newer ABI 1 libraries on the same platform. Version and
 * status strings are static, NUL-terminated UTF-8; do not modify or free. */
uint32_t bitfront_abi_version(void);
const char *bitfront_version(void);
const char *bitfront_status_message(bitfront_status status);

/* Use any bytes, including NUL. Inputs are borrowed only for the call.
 * A pointer may be NULL only for length/count zero or where noted. Each
 * nonempty buffer must be readable, initialized, immutable during the call
 * and within one allocation. Arrays use element counts, not byte sizes.
 * Provide aligned, writable, non-overlapping output storage disjoint from
 * inputs. Out handles are set to NULL on error or MISS; other outputs are
 * valid only on OK. Pass a fresh slot, not a still-owned handle.
 *
 * All functions are thread-safe under the access rules below. Handles
 * other than graph support tables are immutable and shareable. Free
 * each owned handle exactly once, after all users (including readers of
 * borrowed CIGARs) finish. All free functions accept NULL. Never mix handles
 * or deallocators from different copies of the library.
 *
 * Keep the shared library loaded until process exit once parallel work has
 * started. Batch calls and even single-record bitfront_search and
 * bitfront_contains can start persistent workers. Freeing the last handle
 * does not make dlclose or FreeLibrary safe. */
typedef struct bitfront_bytes {
    const uint8_t *data;
    size_t len;
} bitfront_bytes;

typedef struct bitfront_results bitfront_results;
typedef struct bitfront_searcher bitfront_searcher;

/* For pairwise calls, the four edit modes consume the entire query. Free target ends: neither,
 * suffix, prefix, both. LOCAL can clip both inputs. ENDS_FREE is affine only. */
#define BITFRONT_GLOBAL    0u
#define BITFRONT_PREFIX    1u
#define BITFRONT_SUFFIX    2u
#define BITFRONT_INFIX     3u
#define BITFRONT_LOCAL     4u
#define BITFRONT_ENDS_FREE 5u

#define BITFRONT_UNIT      0u /* edit distance; LOCAL: +2 match, -1 mismatch, -2/gap byte */
#define BITFRONT_AFFINE    1u /* gap cost = open + n * extend, including first byte */
#define BITFRONT_TWO_PIECE 2u /* cheaper of the two costs per whole gap */

/* Initialize with bitfront_options_init(&options, sizeof options) before
 * changing fields. The same rule applies to search options below. ABI 1
 * keeps each existing prefix and its defaults. Initializers write only the
 * known prefix that fits, setting struct_size to its size. Never change it.
 * Larger input tails are ignored; undersized v1 prefixes are rejected.
 * Extensions start at or beyond the previous sizeof, never reuse padding
 * and always increase sizeof without changing alignment. Check struct_size
 * before using fields added after v1.
 * NULL instead of an options pointer selects defaults. */
typedef struct bitfront_options {
    uint32_t struct_size;
    uint32_t mode;          /* GLOBAL */
    uint32_t scoring;       /* UNIT */
    uint32_t has_cutoff;    /* 0 = unbounded, 1 = apply cutoff */
    uint64_t cutoff;        /* inclusive maximum cost, or minimum LOCAL similarity */
    /* AFFINE and TWO_PIECE only. Positive mismatch and extensions; opening
     * costs may be zero. Only LOCAL rewards matches; otherwise they cost 0. */
    uint64_t reward;        /* 2; must be positive for LOCAL affine scoring */
    uint64_t mismatch;      /* 1 */
    uint64_t gap_open;      /* 0 */
    uint64_t gap_extend;    /* 2 */
    uint64_t second_gap_open;   /* 0; TWO_PIECE only */
    uint64_t second_gap_extend; /* 1; TWO_PIECE only */
    /* ENDS_FREE only: maximum free bytes per end, each <= input length.
     * At least one input must start at 0 and at least one must reach its end. */
    size_t query_prefix;
    size_t query_suffix;
    size_t target_prefix;
    size_t target_suffix;
} bitfront_options;

bitfront_status bitfront_options_init(bitfront_options *options, size_t size);

/* Fixed layouts, never extended. Ranges are zero-based [start,end) in the
 * original inputs. Empty ranges are legal. Tied optimal paths and ranges
 * are not canonical and can differ between operations or releases. */
typedef struct bitfront_location {
    uint64_t score;
    size_t query_start;
    size_t query_end;
    size_t target_start;
    size_t target_end;
} bitfront_location;

/* Score and locate do not build a traceback. Align returns one owned results
 * handle: read index 0 with bitfront_results_get, then bitfront_results_free.
 * All three return MISS (not an error) when a cutoff excludes the optimum. */
bitfront_status bitfront_score(bitfront_bytes query, bitfront_bytes target,
                               const bitfront_options *options, uint64_t *out);
bitfront_status bitfront_locate(bitfront_bytes query, bitfront_bytes target,
                                const bitfront_options *options, bitfront_location *out);
bitfront_status bitfront_align(bitfront_bytes query, bitfront_bytes target,
                               const bitfront_options *options, bitfront_results **out);

typedef struct bitfront_score_result {
    uint64_t score;         /* 0 on MISS or per-query error */
    bitfront_status status; /* OK or MISS for pairs. See bitfront_graph_score_many below. */
    uint32_t reserved;      /* 0 */
} bitfront_score_result;

/* Independent targets, parallel in input order. An empty batch succeeds.
 * score_many writes count entries into caller storage. align_many returns
 * count slots: results_get reports MISS individually. A batch with misses
 * still returns OK. Discard all outputs if the batch returns an error. */
bitfront_status bitfront_score_many(bitfront_bytes query, const bitfront_bytes *targets,
                                    size_t count, const bitfront_options *options,
                                    bitfront_score_result *out);
bitfront_status bitfront_align_many(bitfront_bytes query, const bitfront_bytes *targets,
                                    size_t count, const bitfront_options *options,
                                    bitfront_results **out);

#define BITFRONT_IUPAC   0u /* case-insensitive DNA ambiguity codes, U = T */
#define BITFRONT_DNA     1u /* case-insensitive, A/C/G/T patterns only */
#define BITFRONT_LITERAL 2u /* arbitrary bytes */

#define BITFRONT_MINIMA     0u /* rightmost end of each local minimum per strand */
#define BITFRONT_BEST       1u /* one best hit per pattern per record */
#define BITFRONT_ALL        2u /* one optimal path per qualifying end */
#define BITFRONT_ALIGNMENTS 3u /* distinct paths, potentially exponential */

#define BITFRONT_STRANDS_AUTO    0u /* both for DNA/IUPAC, forward for literal */
#define BITFRONT_STRANDS_FORWARD 1u
#define BITFRONT_STRANDS_BOTH    2u /* also reverse-complement non-palindromes */

typedef struct bitfront_search_options {
    uint32_t struct_size;
    uint32_t alphabet;       /* IUPAC */
    uint32_t mode;           /* MINIMA */
    uint32_t strands;        /* STRANDS_AUTO */
    uint32_t ignore_case;    /* literal ASCII case folding: 0 (default) or 1 */
    float max_n_frac;        /* IUPAC: maximum N fraction per target span, 0..1 (0.2) */
    uint64_t max_distance;   /* inclusive edit limit (0), less than every pattern length */
} bitfront_search_options;

bitfront_status bitfront_search_options_init(bitfront_search_options *options, size_t size);

/* Compile one or more patterns. The returned searcher owns its patterns;
 * release or change the original buffers immediately after this call. */
bitfront_status bitfront_searcher_new(const bitfront_bytes *patterns, size_t count,
                                      const bitfront_search_options *options,
                                      bitfront_searcher **out);
void bitfront_searcher_free(bitfront_searcher *searcher);

/* contains writes 0 or 1 without collecting paths. Searches return owned
 * results independent of the searcher, even for no hits (OK, count zero).
 * Records never join. Order: record, pattern, forward before reverse, end. */
bitfront_status bitfront_contains(const bitfront_searcher *searcher, bitfront_bytes text,
                                  uint32_t *out);
bitfront_status bitfront_search(const bitfront_searcher *searcher, bitfront_bytes text,
                                bitfront_results **out);
bitfront_status bitfront_search_many(const bitfront_searcher *searcher,
                                     const bitfront_bytes *texts, size_t count,
                                     bitfront_results **out);

#define BITFRONT_FORWARD  1
#define BITFRONT_REVERSE (-1)

typedef struct bitfront_hit {
    bitfront_location location;
    size_t pattern_index; /* zero-based, 0 for pairwise alignment */
    size_t text_index;    /* zero-based target or record index */
    int32_t strand;       /* FORWARD for pairwise alignment */
    uint32_t reserved;    /* 0 */
    /* Borrowed until results_free. NUL-terminated extended CIGAR in forward
     * target order: = match, X mismatch, I query only, D target only.
     * Excludes clipped bytes. Empty path: non-NULL empty string. */
    const char *cigar;
    size_t cigar_len;     /* excludes the terminator */
} bitfront_hit;

size_t bitfront_results_count(const bitfront_results *results); /* NULL gives 0 */
bitfront_status bitfront_results_get(const bitfront_results *results, size_t index,
                                     bitfront_hit *out);
void bitfront_results_free(bitfront_results *results);

/* Immutable graph alignment. All input and output rules above also apply.
 * Prepare once, call concurrently, then free after the last call and
 * after releasing any dependent support tables. Neither
 * construction method borrows any memory beyond its return. */
typedef struct bitfront_graph bitfront_graph;
typedef struct bitfront_graph_results bitfront_graph_results;
#define BITFRONT_GRAPH_SOURCE ((size_t)0)
#define BITFRONT_GRAPH_SINK   SIZE_MAX

typedef struct bitfront_graph_node {
    size_t id;    /* unique, excluding SOURCE and SINK */
    uint8_t byte; /* literal, including 0 and 255 */
} bitfront_graph_node;

typedef struct bitfront_graph_edge {
    size_t from;
    size_t to;
} bitfront_graph_edge;

/* Supply all directed edges, including start/stop and any empty path.
 * Each byte vertex must lie on a source-to-sink path. No duplicates or
 * cycles. Alternatively read a complete forward GFA1 or BFG snapshot
 * from uncompressed bytes. Graph calls report stable byte IDs. */
bitfront_status bitfront_graph_new(const bitfront_graph_node *nodes, size_t node_count,
                                   const bitfront_graph_edge *edges, size_t edge_count,
                                   bitfront_graph **out);
bitfront_status bitfront_graph_read(bitfront_bytes data, bitfront_graph **out);
void bitfront_graph_free(bitfront_graph *graph);

/* NULL options select global unit cost. Use AFFINE, 2,5,1 for the default
 * graph CLI costs. GLOBAL, PREFIX, INFIX, LOCAL and affine ENDS_FREE are
 * supported. For ENDS_FREE each query allowance must fit the query. The
 * target allowances bound graph bytes, with no upper bound. SUFFIX is
 * invalid. Single calls return MISS for an excluded optimum. */
bitfront_status bitfront_graph_score(const bitfront_graph *graph, bitfront_bytes query,
                                     const bitfront_options *options, uint64_t *out);
bitfront_status bitfront_graph_align(const bitfront_graph *graph, bitfront_bytes query,
                                     const bitfront_options *options, bitfront_graph_results **out);

typedef struct bitfront_graph_bound {
    uint64_t cutoff;
    uint32_t has_cutoff; /* 0 = unbounded, 1 = inclusive cutoff */
    uint32_t reserved;   /* set to 0 */
} bitfront_graph_bound;

/* Borrow count queries for one bounded batch. NULL bounds use the common
 * options. Otherwise supply count bounds and clear options.has_cutoff.
 * Invalid descriptors, flags or common options fail the call. On OK,
 * inspect each score_result.status or graph_results_get return value:
 * OK, MISS, INVALID_OPTIONS (query allowance) or OVERFLOW. A failed slot
 * keeps its index and later slots. A non-OK score slot has score 0.
 * Empty batches succeed. Parallel calls can start persistent workers. */
bitfront_status bitfront_graph_score_many(const bitfront_graph *graph, const bitfront_bytes *queries,
                                          size_t count, const bitfront_options *options,
                                          const bitfront_graph_bound *bounds, bitfront_score_result *out);
bitfront_status bitfront_graph_align_many(const bitfront_graph *graph, const bitfront_bytes *queries,
                                          size_t count, const bitfront_options *options,
                                          const bitfront_graph_bound *bounds, bitfront_graph_results **out);

/* Query orientation on the same forward graph. Pass STRANDS_FORWARD
 * (all literal bytes), STRANDS_REVERSE (graph only), or STRANDS_BOTH.
 * STRANDS_AUTO is invalid here. Reverse and both validate the entire
 * query as DNA IUPAC letters, upper or lower case, excluding U. The
 * reverse complement preserves case. Bytes still compare literally.
 * BOTH minimizes cost or maximizes local similarity, preferring forward
 * on ties. A failure on either strand fails that query. Free query
 * prefix and suffix limits always refer to the original input. */
#define BITFRONT_STRANDS_REVERSE 3u

typedef struct bitfront_graph_score_result {
    uint64_t score;
    bitfront_status status;
    int32_t strand; /* BITFRONT_FORWARD or BITFRONT_REVERSE on OK */
} bitfront_graph_score_result;

/* A single call returns the status directly. The score output is valid
 * only on OK and then also carries OK. The two batch calls use the same
 * descriptor and bound rules as graph_score_many and graph_align_many.
 * Check the call status first. On success each query has its own status,
 * including MISS, INVALID_DNA, INVALID_OPTIONS or OVERFLOW. Non-OK score
 * slots have both score and strand zero. Path results use the existing
 * accessors and graph_results_free. No second free is needed. */
bitfront_status bitfront_graph_score_stranded(
    const bitfront_graph *graph, bitfront_bytes query, const bitfront_options *options,
    uint32_t strands, bitfront_graph_score_result *out);
bitfront_status bitfront_graph_align_stranded(
    const bitfront_graph *graph, bitfront_bytes query, const bitfront_options *options,
    uint32_t strands, bitfront_graph_results **out);
bitfront_status bitfront_graph_score_many_stranded(
    const bitfront_graph *graph, const bitfront_bytes *queries, size_t count,
    const bitfront_options *options, const bitfront_graph_bound *bounds,
    uint32_t strands, bitfront_graph_score_result *out);
bitfront_status bitfront_graph_align_many_stranded(
    const bitfront_graph *graph, const bitfront_bytes *queries, size_t count,
    const bitfront_options *options, const bitfront_graph_bound *bounds,
    uint32_t strands, bitfront_graph_results **out);

/* A graph hit owns no memory. Its extended CIGAR is borrowed until
 * graph_results_free, even after graph_free. An empty CIGAR still points
 * to a NUL. Cuts are stable IDs immediately before and after the walk.
 * Query offsets are half-open byte coordinates in the original query.
 * On BITFRONT_REVERSE replay the reverse complement of that slice.
 * Walk, runs and CIGAR always follow the forward graph. */
typedef struct bitfront_graph_hit {
    uint64_t score;
    size_t query_start;
    size_t query_end;
    size_t start_cut;
    size_t end_cut;
    size_t walk_len;
    size_t run_count;
    const char *cigar;
    size_t cigar_len; /* excluding the terminator */
} bitfront_graph_hit;

typedef struct bitfront_graph_run {
    size_t len;
    uint32_t op;       /* ASCII '=', 'X', 'I' (query only) or 'D' (graph only) */
    uint32_t reserved; /* 0 */
} bitfront_graph_run;

/* All indices are zero-based. Single alignments use slot 0. Accessors
 * check the slot, then its status, then the requested vertex or run.
 * Deletions contribute vertices to the walk. Results are immutable,
 * independent of the graph and shared safely until their last use. */
size_t bitfront_graph_results_count(const bitfront_graph_results *results); /* NULL gives 0 */
bitfront_status bitfront_graph_results_get(const bitfront_graph_results *results,
                                           size_t index, bitfront_graph_hit *out);
/* Same row status as graph_results_get. On OK write BITFRONT_FORWARD
 * (also for legacy alignment calls) or BITFRONT_REVERSE. */
bitfront_status bitfront_graph_results_strand(const bitfront_graph_results *results,
                                              size_t index, int32_t *out);
bitfront_status bitfront_graph_results_vertex(const bitfront_graph_results *results,
                                              size_t index, size_t position, size_t *out);
bitfront_status bitfront_graph_results_run(const bitfront_graph_results *results,
                                           size_t index, size_t position, bitfront_graph_run *out);
void bitfront_graph_results_free(bitfront_graph_results *results);

/* Explicit graph evidence. Each requested orientation gives GRAPH_HIT
 * (an exact score) or GRAPH_MISS (outside the bound). An unrequested
 * orientation gives GRAPH_NOT_REQUESTED. For a different walk, NO_HIT
 * means the primary missed, MISS means the bound excluded every other
 * walk, and ABSENT proves there is no other legal walk without a bound.
 * These are field values, NOT function statuses. */
#define BITFRONT_GRAPH_NOT_REQUESTED 0u
#define BITFRONT_GRAPH_HIT           1u
#define BITFRONT_GRAPH_MISS          2u
#define BITFRONT_GRAPH_NO_HIT        3u
#define BITFRONT_GRAPH_ABSENT        4u

/* tied is 1 for a tie, 0 for an outright win, -1 without a comparison.
 * A hit beats a cutoff miss. Only two exact scores give has_margin=1.
 * The margin is the extra cost or lost local similarity. A numeric field
 * without its availability flag or hit status is zero. No probability
 * is implied. strands gives the requested orientation policy. */
#define BITFRONT_TIE_UNAVAILABLE (-1)

typedef struct bitfront_graph_strand_evidence {
    bitfront_graph_score_result winner;
    uint64_t forward_score;
    uint64_t reverse_score;
    uint64_t margin;
    uint32_t strands;
    uint32_t forward_status;
    uint32_t reverse_status;
    int32_t tied;
    uint32_t has_margin;
    uint32_t reserved; /* 0 */
} bitfront_graph_strand_evidence;

typedef struct bitfront_graph_walk_evidence {
    bitfront_graph_score_result winner;
    uint64_t alternative_score;
    uint64_t margin;
    uint32_t strands;
    uint32_t alternative_status;
    int32_t alternative_strand; /* FORWARD or REVERSE on GRAPH_HIT */
    int32_t tied;
    uint32_t has_margin;
    uint32_t reserved; /* 0 */
} bitfront_graph_walk_evidence;

/* Score only, no traceback. On a completed query the function returns
 * OK, including a double miss. Inspect winner.status for OK or MISS.
 * A single query error fails the function. Batches use the common graph
 * descriptor rules. On call success, check winner.status in EACH slot.
 * On a negative slot status only that status is meaningful. */
bitfront_status bitfront_graph_score_evidence(
    const bitfront_graph *graph, bitfront_bytes query, const bitfront_options *options,
    uint32_t strands, bitfront_graph_strand_evidence *out);
bitfront_status bitfront_graph_score_many_evidence(
    const bitfront_graph *graph, const bitfront_bytes *queries, size_t count,
    const bitfront_options *options, const bitfront_graph_bound *bounds,
    uint32_t strands, bitfront_graph_strand_evidence *out);

/* Request either or both flags. STRAND_EVIDENCE keeps the existing
 * comparison. ALTERNATIVE runs an additional exact search for a different
 * ordered list of charged vertex IDs on any requested strand. Deletions
 * count. A change of strand, edits or flanks alone leaves the walk equal.
 * All empty walks are equal. Local competitors require positive similarity.
 * A single miss returns OK and a report. A single error fails the call.
 * After a successful batch every query keeps its own slot, even on error. */
#define BITFRONT_GRAPH_STRAND_EVIDENCE 1u
#define BITFRONT_GRAPH_ALTERNATIVE     2u
typedef struct bitfront_graph_report bitfront_graph_report;

bitfront_status bitfront_graph_align_report(
    const bitfront_graph *graph, bitfront_bytes query, const bitfront_options *options,
    uint32_t strands, uint32_t flags, bitfront_graph_report **out);
bitfront_status bitfront_graph_align_many_report(
    const bitfront_graph *graph, const bitfront_bytes *queries, size_t count,
    const bitfront_options *options, const bitfront_graph_bound *bounds,
    uint32_t strands, uint32_t flags, bitfront_graph_report **out);

/* Borrow immutable results, including their CIGARs, until report_free.
 * NEVER pass these views to graph_results_free. The report owns both and
 * is independent of the graph. NULL report gives NULL. alternatives also
 * returns NULL without the flag. Use graph_results_count/get/strand/vertex/run.
 * A missing witness returns MISS. The walk evidence distinguishes reasons.
 * Negative query errors propagate through all requested accessors. */
const bitfront_graph_results *bitfront_graph_report_winners(const bitfront_graph_report *report);
const bitfront_graph_results *bitfront_graph_report_alternatives(const bitfront_graph_report *report);

/* INVALID_OPTIONS if the comparison was not requested, OUT_OF_RANGE for
 * a bad index, or the query error. On OK read winner.status even for MISS. */
bitfront_status bitfront_graph_report_strands(const bitfront_graph_report *report, size_t index,
                                              bitfront_graph_strand_evidence *out);
bitfront_status bitfront_graph_report_walk(const bitfront_graph_report *report, size_t index,
                                           bitfront_graph_walk_evidence *out);
void bitfront_graph_report_free(bitfront_graph_report *report);

/* A support table borrows the immutable graph. Free the table before
 * graph_free. Only the table is mutable. Provide exclusive access for
 * each update, merge destination, clear and free. Concurrent read-only
 * access is safe while there is no writer. Independent tables can share
 * one graph. Canonical tie-breaking can bias counts. Both filters testing
 * strand ties require STRANDS_BOTH. Only walk filters need a second search. */
typedef struct bitfront_graph_support bitfront_graph_support;
#define BITFRONT_SUPPORT_CANONICAL           0u
#define BITFRONT_SUPPORT_EXCLUDE_STRAND_TIES 1u
#define BITFRONT_SUPPORT_EXCLUDE_WALK_TIES   2u
#define BITFRONT_SUPPORT_EXCLUDE_TIES        3u

typedef struct bitfront_graph_support_summary {
    uint64_t reads; /* accepted + misses + unpaired + excluded */
    uint64_t accepted;
    uint64_t misses;
    uint64_t unpaired; /* no match or mismatch, before filtering */
    uint64_t excluded; /* each excluded paired hit counts once */
    uint64_t visits;
    uint64_t traversals;
    uint64_t strand_ties; /* diagnostics can overlap and include unpaired */
    uint64_t walk_ties;
    size_t vertex_count;
    size_t edge_count;
    uint32_t strands;
    uint32_t filter;
    uint32_t has_strand_ties; /* 1 when the filter tests strand ties */
    uint32_t has_walk_ties;   /* 1 when the filter tests walk ties */
} bitfront_graph_support_summary;

typedef struct bitfront_graph_vertex_counts {
    size_t id;
    uint64_t matches;
    uint64_t mismatches;
    uint64_t deletions;
} bitfront_graph_vertex_counts;

typedef struct bitfront_graph_edge_counts {
    size_t from;
    size_t to;
    uint64_t traversals;
} bitfront_graph_edge_counts;

typedef struct bitfront_graph_progress {
    size_t processed;
    bitfront_status status;
    uint32_t reserved; /* 0 */
} bitfront_graph_progress;

bitfront_status bitfront_graph_support_new(const bitfront_graph *graph, uint32_t strands,
                                           uint32_t filter, bitfront_graph_support **out);

/* Supply each original query and its placement exactly once. Checked
 * replay validates structure and labels, not optimality or provenance.
 * Ordinary results require the canonical filter and the caller must use
 * the same policy. For an ordinary scalar MISS use NULL and index 0.
 * Filters require matching report evidence, including for misses.
 * Missing or incompatible evidence gives INVALID_EVIDENCE. A failed
 * update never changes the table. No result or query is retained. */
bitfront_status bitfront_graph_support_observe(
    bitfront_graph_support *table, bitfront_bytes query,
    const bitfront_graph_results *results, size_t index);
bitfront_status bitfront_graph_support_observe_report(
    bitfront_graph_support *table, bitfront_bytes query,
    const bitfront_graph_report *report, size_t index);

/* Align directly without replay or saved output. A counted miss returns
 * OK. Stream by passing successive bounded batches. Common option or
 * descriptor failures reject the entire batch. On OK inspect out->status:
 * OK means all count inputs processed. Otherwise processed is the index
 * of the first failed query. Only its predecessors updated the table. */
bitfront_status bitfront_graph_support_align(
    bitfront_graph_support *table, bitfront_bytes query, const bitfront_options *options);
bitfront_status bitfront_graph_support_align_many(
    bitfront_graph_support *table, const bitfront_bytes *queries, size_t count,
    const bitfront_options *options, const bitfront_graph_bound *bounds,
    bitfront_graph_progress *out);

/* Stable ID and (from,to) order, including zeros, excluding SOURCE and
 * SINK. Consecutive charged IDs count an edge even across an insertion.
 * A deletion traverses a vertex without observing a query byte. */
bitfront_status bitfront_graph_support_totals(const bitfront_graph_support *table,
                                              bitfront_graph_support_summary *out);
bitfront_status bitfront_graph_support_vertex(const bitfront_graph_support *table, size_t index,
                                              bitfront_graph_vertex_counts *out);
bitfront_status bitfront_graph_support_edge(const bitfront_graph_support *table, size_t index,
                                            bitfront_graph_edge_counts *out);
/* Merge disjoint reads only, on the same graph object and policies.
 * Identical table pointers, incompatibility or overflow leave both intact. */
bitfront_status bitfront_graph_support_merge(bitfront_graph_support *table,
                                             const bitfront_graph_support *other);
bitfront_status bitfront_graph_support_clear(bitfront_graph_support *table);
void bitfront_graph_support_free(bitfront_graph_support *table);

#ifdef __cplusplus
} /* extern "C" */
#endif
#endif /* BITFRONT_H */

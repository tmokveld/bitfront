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
 * All functions are thread-safe. Handles are immutable and shareable; free
 * each owned handle exactly once, after all users (including readers of
 * borrowed CIGARs) finish. Both free functions accept NULL. Never mix handles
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

/* The four edit modes consume the entire query. Free target ends: neither,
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
    uint64_t score;         /* 0 on MISS */
    bitfront_status status; /* OK or MISS */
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

#ifdef __cplusplus
} /* extern "C" */
#endif
#endif /* BITFRONT_H */

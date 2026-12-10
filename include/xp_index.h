#ifndef XP_INDEX_H
#define XP_INDEX_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

enum {
    XP_OK = 0,
    XP_EINVAL = -1,
    XP_ENOMEM = -2,
    XP_ECERT = -3,
    XP_ERANGE = -4
};

typedef struct xp_index xp_index;

typedef struct {
    uint32_t arg;
    float score;
    uint64_t pages_pruned;
    uint64_t chunks_pruned;
    uint64_t chunks_open;
    uint64_t states_scanned;
    double query_ms;
    int certified;
} xp_query_result;

/* Build an immutable index over n row-major int8 vectors of dimension d.
 * page and chunk must be powers of two, chunk must divide page, and page must
 * divide n. The input vectors are copied, so callers may free them afterwards.
 */
int xp_index_build(xp_index **out, const int8_t *vectors, uint32_t n,
                   uint32_t d, uint32_t page, uint32_t chunk);

void xp_index_free(xp_index *index);

/* Query the maximum dot product <q, K>. With finite, representable q and
 * non-negative dp/dc, the result is certified by outward-rounded admissible
 * bounds. topk controls the number of pages used to seed the incumbent
 * (topk=0 is invalid). XP_ERANGE rejects a finite q whose possible int8 dot
 * product cannot be represented by the float result type.
 */
int xp_index_query(const xp_index *index, const float *q,
                   float dp, float dc, uint32_t topk,
                   xp_query_result *result);

/* Logical bytes owned by the index (payload plus metadata; allocator overhead
 * and the temporary per-query top-k array are not included). */
size_t xp_index_memory_bytes(const xp_index *index);
uint32_t xp_index_count(const xp_index *index);
uint32_t xp_index_dimension(const xp_index *index);

#ifdef __cplusplus
}
#endif

#endif

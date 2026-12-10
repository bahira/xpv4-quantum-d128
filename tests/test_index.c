#include "xp_index.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static int fail(const char *message) {
    fprintf(stderr, "index contract: %s\n", message);
    return 1;
}

static float score(const int8_t *row, const float *q, uint32_t d) {
    float s = 0.0f;
    for (uint32_t k = 0; k < d; k++) s += q[k] * (float)row[k];
    return s;
}

int main(void) {
    enum { n = 16, d = 3 };
    int8_t vectors[n * d];
    for (uint32_t i = 0; i < n; i++) {
        vectors[i * d + 0] = (int8_t)((int)i - 8);
        vectors[i * d + 1] = (int8_t)(8 - (int)i);
        vectors[i * d + 2] = (int8_t)((i & 1u) ? 7 : -7);
    }
    const float q[d] = { 1.25f, -0.5f, 0.75f };
    uint32_t expected_arg = 0;
    float expected_score = -INFINITY;
    for (uint32_t i = 0; i < n; i++) {
        const float s = score(vectors + i * d, q, d);
        if (s > expected_score) { expected_score = s; expected_arg = i; }
    }

    xp_index *index = NULL;
    if (xp_index_build(&index, vectors, n, d, 4, 2) != XP_OK || !index)
        return fail("valid build failed");
    if (xp_index_count(index) != n || xp_index_dimension(index) != d ||
        xp_index_memory_bytes(index) == 0)
        return fail("metadata is incomplete");

    /* The index owns a copy, so changing the caller's buffer must not change
     * a later query. topk>number-of-pages is deliberately accepted/clamped. */
    vectors[0] = 127;
    xp_query_result result;
    if (xp_index_query(index, q, 0.0f, 0.0f, 99, &result) != XP_OK)
        return fail("valid query failed");
    if (result.arg != expected_arg || result.score != expected_score ||
        result.certified != 1 || result.states_scanned == 0)
        return fail("query result is not exact/certified");

    float bad_q[d] = { NAN, 0.0f, 0.0f };
    if (xp_index_query(index, bad_q, 0.0f, 0.0f, 1, &result) != XP_EINVAL)
        return fail("NaN query was accepted");
    if (xp_index_query(index, q, -1.0f, 0.0f, 1, &result) != XP_EINVAL)
        return fail("negative page margin was accepted");
    if (xp_index_query(index, q, 0.0f, 0.0f, 0, &result) != XP_EINVAL)
        return fail("zero topk was accepted");
    float too_large[d] = { FLT_MAX, FLT_MAX, FLT_MAX };
    if (xp_index_query(index, too_large, 0.0f, 0.0f, 1, &result) != XP_ERANGE)
        return fail("unrepresentable query was accepted");

    xp_index_free(index);
    xp_index_free(NULL);

    if (xp_index_build(NULL, vectors, n, d, 4, 2) != XP_EINVAL ||
        xp_index_build(&index, vectors, 0, d, 4, 2) != XP_EINVAL ||
        xp_index_build(&index, vectors, n, d, 3, 1) != XP_EINVAL ||
        xp_index_build(&index, vectors, n, d, 4, 8) != XP_EINVAL ||
        xp_index_build(&index, vectors, n, d, 8, 4) != XP_OK)
        return fail("invalid-build contract failed");
    xp_index_free(index);

    puts("index contract: PASS");
    return 0;
}

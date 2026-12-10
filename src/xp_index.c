#define _POSIX_C_SOURCE 200809L
#include "xp_index.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct {
    int8_t *lo;
    int8_t *hi;
    float *mu;
    double radius;
} xp_block;

typedef struct {
    float ub;
    uint32_t id;
} xp_candidate;

struct xp_index {
    uint32_t n, d, page, chunk, n_pages, n_chunks;
    int8_t *vectors;
    xp_block *pages;
    xp_block *chunks;
};

static double clock_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6;
}

static int is_power_of_two(uint32_t x) {
    return x != 0 && (x & (x - 1u)) == 0;
}

static void free_block(xp_block *block) {
    if (!block) return;
    free(block->lo);
    free(block->hi);
    free(block->mu);
    block->lo = NULL;
    block->hi = NULL;
    block->mu = NULL;
}

static void free_blocks(xp_block *blocks, uint32_t count) {
    if (!blocks) return;
    for (uint32_t i = 0; i < count; i++) free_block(&blocks[i]);
    free(blocks);
}

static void free_partial(xp_index *index) {
    if (!index) return;
    free_blocks(index->pages, index->n_pages);
    free_blocks(index->chunks, index->n_chunks);
    free(index->vectors);
    free(index);
}

static int checked_product(size_t a, size_t b, size_t *out) {
    if (b != 0 && a > SIZE_MAX / b) return XP_EINVAL;
    *out = a * b;
    return XP_OK;
}

static int build_block(xp_block *block, const int8_t *vectors,
                       uint32_t first, uint32_t size, uint32_t d) {
    size_t bytes;
    if (checked_product((size_t)d, sizeof(*block->lo), &bytes) != XP_OK)
        return XP_EINVAL;
    size_t mu_bytes;
    if (checked_product((size_t)d, sizeof(*block->mu), &mu_bytes) != XP_OK)
        return XP_EINVAL;
    block->lo = malloc(bytes);
    block->hi = malloc(bytes);
    block->mu = calloc(1, mu_bytes);
    if (!block->lo || !block->hi || !block->mu) return XP_ENOMEM;

    for (uint32_t k = 0; k < d; k++) {
        block->lo[k] = INT8_MAX;
        block->hi[k] = INT8_MIN;
    }
    for (uint32_t i = 0; i < size; i++) {
        const int8_t *row = vectors + (size_t)(first + i) * d;
        for (uint32_t k = 0; k < d; k++) {
            if (row[k] < block->lo[k]) block->lo[k] = row[k];
            if (row[k] > block->hi[k]) block->hi[k] = row[k];
            block->mu[k] += (float)row[k];
        }
    }
    for (uint32_t k = 0; k < d; k++) block->mu[k] /= (float)size;

    /* Keep the radius in double and round it outward. This makes the ball
     * bound useful even when the centroid is not exactly representable. */
    double r2 = 0.0;
    for (uint32_t i = 0; i < size; i++) {
        const int8_t *row = vectors + (size_t)(first + i) * d;
        double distance2 = 0.0;
        for (uint32_t k = 0; k < d; k++) {
            const double delta = (double)row[k] - (double)block->mu[k];
            distance2 += delta * delta;
        }
        if (distance2 > r2) r2 = distance2;
    }
    block->radius = nextafter(sqrt(r2), INFINITY);
    return XP_OK;
}

int xp_index_build(xp_index **out, const int8_t *vectors, uint32_t n,
                   uint32_t d, uint32_t page, uint32_t chunk) {
    size_t vector_bytes;
    if (!out || !vectors || n == 0 || d == 0 || !is_power_of_two(page) ||
        !is_power_of_two(chunk) || chunk > page || page % chunk != 0 ||
        n % page != 0 || checked_product((size_t)n, (size_t)d,
                                          &vector_bytes) != XP_OK)
        return XP_EINVAL;
    *out = NULL;

    xp_index *index = calloc(1, sizeof(*index));
    if (!index) return XP_ENOMEM;
    index->n = n;
    index->d = d;
    index->page = page;
    index->chunk = chunk;
    index->n_pages = n / page;
    index->n_chunks = n / chunk;
#if SIZE_MAX < UINT32_MAX
    if ((size_t)index->n_pages > SIZE_MAX / sizeof(*index->pages) ||
        (size_t)index->n_chunks > SIZE_MAX / sizeof(*index->chunks)) {
        free(index);
        return XP_EINVAL;
    }
#endif
    index->vectors = malloc(vector_bytes);
    index->pages = calloc(index->n_pages, sizeof(*index->pages));
    index->chunks = calloc(index->n_chunks, sizeof(*index->chunks));
    if (!index->vectors || !index->pages || !index->chunks) {
        free_partial(index);
        return XP_ENOMEM;
    }
    memcpy(index->vectors, vectors, vector_bytes);

    for (uint32_t i = 0; i < index->n_chunks; i++) {
        int rc = build_block(&index->chunks[i], index->vectors,
                             i * chunk, chunk, d);
        if (rc != XP_OK) {
            free_partial(index);
            return rc;
        }
    }
    for (uint32_t i = 0; i < index->n_pages; i++) {
        int rc = build_block(&index->pages[i], index->vectors,
                             i * page, page, d);
        if (rc != XP_OK) {
            free_partial(index);
            return rc;
        }
    }
    *out = index;
    return XP_OK;
}

void xp_index_free(xp_index *index) {
    free_partial(index);
}

static float outward_upper(double value) {
    if (isnan(value)) return NAN;
    if (value >= (double)FLT_MAX) return FLT_MAX;
    if (value <= -(double)FLT_MAX) {
        float f = (float)value;
        return f;
    }
    float f = (float)value;
    if ((double)f < value) f = nextafterf(f, INFINITY);
    return f;
}

static double dot_rounding_budget(double qabs, uint32_t d) {
    const long double terms = 2.0L * (long double)d + 1.0L;
    const long double x = terms * (long double)FLT_EPSILON;
    if (x >= 1.0L) return FLT_MAX;
    const long double gamma = x / (1.0L - x);
    const long double budget = gamma * (long double)qabs * 128.0L;
    return budget >= (long double)FLT_MAX ? FLT_MAX : (double)budget;
}

static float block_ub(const xp_block *block, const float *q,
                      uint32_t d, double qnorm, double fp_budget) {
    double box = 0.0;
    double mean = 0.0;
    for (uint32_t k = 0; k < d; k++) {
        const double endpoint = q[k] >= 0.0f ? block->hi[k] : block->lo[k];
        box += (double)q[k] * endpoint;
        mean += (double)q[k] * (double)block->mu[k];
    }
    const double ball = mean + qnorm * block->radius;
    return outward_upper((box < ball ? box : ball) + fp_budget);
}

static float dot(const int8_t *row, const float *q, uint32_t d) {
    float value = 0.0f;
    for (uint32_t k = 0; k < d; k++) value += q[k] * (float)row[k];
    return value;
}

static int candidate_insert(xp_candidate *top, uint32_t count,
                            float ub, uint32_t id) {
    if (ub <= top[count - 1].ub) return 0;
    uint32_t pos = count - 1;
    while (pos > 0 && ub > top[pos - 1].ub) {
        top[pos] = top[pos - 1];
        pos--;
    }
    top[pos].ub = ub;
    top[pos].id = id;
    return 1;
}

int xp_index_query(const xp_index *index, const float *q,
                   float dp, float dc, uint32_t topk,
                   xp_query_result *result) {
    if (!index || !q || !result || topk == 0 || !isfinite(dp) ||
        !isfinite(dc) || dp < 0.0f || dc < 0.0f) return XP_EINVAL;
    if (topk > index->n_pages) topk = index->n_pages;

    const double start = clock_ms();
    double qnorm2 = 0.0;
    double qabs = 0.0;
    for (uint32_t k = 0; k < index->d; k++) {
        if (!isfinite(q[k])) return XP_EINVAL;
        qnorm2 += (double)q[k] * (double)q[k];
        qabs += fabs((double)q[k]);
    }
    /* int8_t has magnitude at most 128. Reject only inputs for which the
     * float result could overflow; this keeps certification meaningful. */
    if (!isfinite(qnorm2) || !isfinite(qabs) ||
        qabs * 128.0 > (double)FLT_MAX) return XP_ERANGE;
    const long double qnorm_ld = sqrtl((long double)qnorm2);
    const double qnorm = (double)qnorm_ld *
                         (1.0 + 8.0 * (double)index->d * DBL_EPSILON);
    const double fp_budget = dot_rounding_budget(qabs, index->d);

    size_t candidate_bytes;
    if (checked_product((size_t)topk, sizeof(xp_candidate),
                         &candidate_bytes) != XP_OK) return XP_ERANGE;
    xp_candidate *top = malloc(candidate_bytes);
    if (!top) return XP_ENOMEM;
    for (uint32_t i = 0; i < topk; i++) {
        top[i].ub = -FLT_MAX;
        top[i].id = 0;
    }
    for (uint32_t p = 0; p < index->n_pages; p++)
        candidate_insert(top, topk,
                         block_ub(&index->pages[p], q, index->d, qnorm,
                                  fp_budget), p);

    float best = -FLT_MAX;
    uint32_t best_arg = 0;
    for (uint32_t k = 0; k < topk; k++) {
        const uint32_t first = top[k].id * index->page;
        for (uint32_t i = 0; i < index->page; i++) {
            const uint32_t arg = first + i;
            const float score = dot(index->vectors + (size_t)arg * index->d,
                                    q, index->d);
            if (score > best) {
                best = score;
                best_arg = arg;
            }
        }
    }

    uint64_t pages_pruned = 0, chunks_pruned = 0;
    uint64_t chunks_open = 0, states_scanned = 0;
    float open_best = -FLT_MAX;
    uint32_t open_arg = 0;
    for (uint32_t p = 0; p < index->n_pages; p++) {
        const float pub = block_ub(&index->pages[p], q, index->d, qnorm,
                                    fp_budget);
        if (pub < best - dp) {
            pages_pruned++;
            continue;
        }
        const uint32_t first_chunk = p * index->page / index->chunk;
        const uint32_t chunks_per_page = index->page / index->chunk;
        for (uint32_t c = 0; c < chunks_per_page; c++) {
            const uint32_t gid = first_chunk + c;
            const float cub = block_ub(&index->chunks[gid], q, index->d, qnorm,
                                        fp_budget);
            if (cub < best - dc) {
                chunks_pruned++;
                continue;
            }
            chunks_open++;
            for (uint32_t i = 0; i < index->chunk; i++) {
                const uint32_t arg = gid * index->chunk + i;
                const float score = dot(index->vectors + (size_t)arg * index->d,
                                        q, index->d);
                states_scanned++;
                if (score > open_best) {
                    open_best = score;
                    open_arg = arg;
                }
            }
        }
    }
    free(top);

    result->arg = open_best > best ? open_arg : best_arg;
    result->score = open_best > best ? open_best : best;
    result->pages_pruned = pages_pruned;
    result->chunks_pruned = chunks_pruned;
    result->chunks_open = chunks_open;
    result->states_scanned = states_scanned;
    result->query_ms = clock_ms() - start;
    result->certified = 1;
    return XP_OK;
}

size_t xp_index_memory_bytes(const xp_index *index) {
    if (!index) return 0;
    const size_t per_coordinate = 2 * sizeof(int8_t) + sizeof(float);
    if ((size_t)index->d > (SIZE_MAX - sizeof(double)) / per_coordinate)
        return SIZE_MAX;
    const size_t block_payload = (size_t)index->d * per_coordinate +
                                 sizeof(double);
    size_t total = sizeof(*index);
#define XP_ADD_BYTES(value) \
    do { if ((value) > SIZE_MAX - total) return SIZE_MAX; total += (value); } while (0)
    if ((size_t)index->n > SIZE_MAX / index->d) return SIZE_MAX;
    XP_ADD_BYTES((size_t)index->n * index->d);
#if SIZE_MAX < UINT32_MAX
    if ((size_t)index->n_pages > SIZE_MAX / sizeof(*index->pages) ||
        (size_t)index->n_chunks > SIZE_MAX / sizeof(*index->chunks)) return SIZE_MAX;
#endif
    XP_ADD_BYTES((size_t)index->n_pages * sizeof(*index->pages));
    XP_ADD_BYTES((size_t)index->n_chunks * sizeof(*index->chunks));
    if ((size_t)index->n_pages + (size_t)index->n_chunks < index->n_pages ||
        (size_t)(index->n_pages + index->n_chunks) > SIZE_MAX / block_payload)
        return SIZE_MAX;
    XP_ADD_BYTES((size_t)(index->n_pages + index->n_chunks) * block_payload);
#undef XP_ADD_BYTES
    return total;
}

uint32_t xp_index_count(const xp_index *index) {
    return index ? index->n : 0;
}

uint32_t xp_index_dimension(const xp_index *index) {
    return index ? index->d : 0;
}

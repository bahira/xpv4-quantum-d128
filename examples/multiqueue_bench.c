#define _POSIX_C_SOURCE 200809L
#include "xp_index.h"

#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NQ 20
#define D 20
#define N (1u << NQ)
#define PAGE 256
#define CHUNK 16
#define DEFAULT_QUERIES 64
#define DEFAULT_TOPK 8

static uint64_t rng = 0x243F6A8885A308D3ULL;

static uint64_t splitmix(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return (z ^ (z >> 31));
}

static float urand(void) {
    return (float)((splitmix() >> 40) * (1.0 / 16777216.0));
}

static float nrand(void) {
    float u = urand();
    if (u < 1e-7f) u = 1e-7f;
    return sqrtf(-2.0f * logf(u)) * cosf(6.283185307f * urand());
}

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6;
}

static uint32_t analytic_arg(const float *q) {
    uint32_t arg = 0;
    for (uint32_t i = 0; i < NQ; i++)
        if (q[i] < 0.0f) arg |= 1u << i;
    return arg;
}

static uint32_t brute_arg(const int8_t *vectors, const float *q) {
    float best = -INFINITY;
    uint32_t arg = 0;
    for (uint32_t t = 0; t < N; t++) {
        float score = 0.0f;
        for (uint32_t d = 0; d < D; d++)
            score += q[d] * (float)vectors[(size_t)t * D + d];
        if (score > best) {
            best = score;
            arg = t;
        }
    }
    return arg;
}

static int compare_double(const void *a, const void *b) {
    const double x = *(const double *)a, y = *(const double *)b;
    return x < y ? -1 : x > y;
}

int main(int argc, char **argv) {
    uint32_t queries = argc > 1 ? (uint32_t)strtoul(argv[1], NULL, 10)
                                : DEFAULT_QUERIES;
    uint32_t topk = argc > 2 ? (uint32_t)strtoul(argv[2], NULL, 10)
                             : DEFAULT_TOPK;
    if (queries == 0 || topk == 0) {
        fprintf(stderr, "usage: %s [queries>0] [topk>0]\n", argv[0]);
        return 2;
    }

    int8_t *vectors = malloc((size_t)N * D);
    float *all_q = malloc((size_t)queries * D * sizeof(*all_q));
    double *query_ms = malloc((size_t)queries * sizeof(*query_ms));
    if (!vectors || !all_q || !query_ms) {
        fprintf(stderr, "allocation failed\n");
        free(vectors); free(all_q); free(query_ms);
        return 3;
    }
    for (uint32_t t = 0; t < N; t++) {
        for (uint32_t d = 0; d < D; d++)
            vectors[(size_t)t * D + d] = (t >> d) & 1u ? -1 : 1;
    }
    for (uint32_t i = 0; i < queries * D; i++) all_q[i] = nrand();

    const double build_start = now_ms();
    xp_index *index = NULL;
    const int build_rc = xp_index_build(&index, vectors, N, D, PAGE, CHUNK);
    const double build_ms = now_ms() - build_start;
    if (build_rc != XP_OK) {
        fprintf(stderr, "xp_index_build failed: %d\n", build_rc);
        free(vectors); free(all_q); free(query_ms);
        return 4;
    }

    uint32_t hits = 0, certified = 0;
    uint64_t chunks_open = 0, states_scanned = 0;
    const double query_start = now_ms();
    for (uint32_t i = 0; i < queries; i++) {
        xp_query_result result;
        const int rc = xp_index_query(index, all_q + (size_t)i * D,
                                      2.0f, 1.0f, topk, &result);
        if (rc != XP_OK) {
            fprintf(stderr, "xp_index_query failed: %d\n", rc);
            xp_index_free(index); free(vectors); free(all_q); free(query_ms);
            return 5;
        }
        query_ms[i] = result.query_ms;
        chunks_open += result.chunks_open;
        states_scanned += result.states_scanned;
        certified += result.certified != 0;
        hits += result.arg == analytic_arg(all_q + (size_t)i * D);
    }
    const double query_total_ms = now_ms() - query_start;
    qsort(query_ms, queries, sizeof(*query_ms), compare_double);
    double query_sum = 0.0;
    for (uint32_t i = 0; i < queries; i++) query_sum += query_ms[i];
    const double query_median = query_ms[queries / 2];
    const double query_mean = query_sum / queries;

    const uint32_t brute_count = queries < 4 ? queries : 4;
    const double brute_start = now_ms();
    uint32_t brute_hits = 0;
    for (uint32_t i = 0; i < brute_count; i++)
        brute_hits += brute_arg(vectors, all_q + (size_t)i * D) ==
                      analytic_arg(all_q + (size_t)i * D);
    const double brute_ms = now_ms() - brute_start;

    const double brute_mean = brute_ms / brute_count;
    const double amortized_mean = query_mean + build_ms / queries;
    const double break_even = brute_mean > query_mean
        ? build_ms / (brute_mean - query_mean) : 0.0;
    const size_t memory_bytes = xp_index_memory_bytes(index);
    printf("{\"n\":%u,\"d\":%u,\"page\":%u,\"chunk\":%u,"
           "\"queries\":%u,\"topk\":%u,\"build_ms\":%.6f,"
           "\"query_total_ms\":%.6f,\"query_mean_ms\":%.6f,"
           "\"query_median_ms\":%.6f,\"amortized_mean_ms\":%.6f,"
           "\"brute_queries\":%u,\"brute_ms\":%.6f,"
           "\"brute_mean_ms\":%.6f,\"break_even_queries\":%.6f,"
           "\"brute_hits\":%u,\"hits\":%u,\"certified\":%u,"
           "\"chunks_open\":%" PRIu64 ",\"states_scanned\":%" PRIu64 ","
           "\"memory_bytes\":%zu,\"memory_mib\":%.6f}\n",
           N, D, PAGE, CHUNK, queries, topk, build_ms, query_total_ms,
           query_mean, query_median, amortized_mean, brute_count, brute_ms,
           brute_mean, break_even, brute_hits, hits, certified, chunks_open,
           states_scanned, memory_bytes,
           (double)memory_bytes / (1024.0 * 1024.0));

    xp_index_free(index);
    free(vectors); free(all_q); free(query_ms);
    return (hits == queries && certified == queries && brute_hits == brute_count) ? 0 : 1;
}

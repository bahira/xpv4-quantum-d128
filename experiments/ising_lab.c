/*
 * Non-separable Ising benchmark for XPv4.
 *
 * E(z) = sum_i h_i z_i + sum_{i<j} J_ij z_i z_j,
 * z_i = (-1)^bit_i, and score(z) = -E(z).
 *
 * Unlike the diagonal one-body demo, pair couplings make the optimum
 * non-factorisable. Blocks still get an admissible interval bound: a term
 * involving a free bit contributes +/-|coefficient|, while a term whose bits
 * are fixed contributes its exact value. The bound is intentionally generic
 * and loose; this is the experiment that tests whether XPv4 remains useful
 * when the easy closed-form oracle disappears.
 *
 * Build: gcc -O3 -march=native -std=c11 experiments/ising_lab.c -o build/ising_lab -lm
 * Run:   ./build/ising_lab
 * Knobs: NQ at compile time; SEED, BETA, DP, DC, HMODE, HSCALE, JSCALE,
 *        VERIFY at runtime.
 */
#define _POSIX_C_SOURCE 200809L
#include <ctype.h>
#include <errno.h>
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef NQ
#define NQ 18
#endif
#ifndef PAGE
#define PAGE 256
#endif
#ifndef CHUNK
#define CHUNK 16
#endif
#ifndef TOPK
#define TOPK 8
#endif

#define N_STATES (1u << NQ)
#define N_PAGES (N_STATES / PAGE)
#define N_CHUNKS (N_STATES / CHUNK)
#define CPB (PAGE / CHUNK)

#if NQ < 4 || NQ > 24
#error "NQ must be in [4,24]"
#endif
#if (N_STATES % PAGE) != 0 || (PAGE % CHUNK) != 0
#error "PAGE and CHUNK must divide the state space"
#endif
#if (PAGE & (PAGE - 1)) != 0 || (CHUNK & (CHUNK - 1)) != 0
#error "PAGE and CHUNK must be powers of two"
#endif

static uint64_t rng = 0x243F6A8885A308D3ULL;
static float h[NQ];
static float coupling[NQ][NQ];
static float beta = 2.0f;
static float dp = 2.0f, dc = 1.0f;
static float hscale = 1.0f, jscale = 0.75f;

typedef struct {
    double mean;
    float ub;
} BoundBlock;

static uint64_t splitmix(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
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

static int only_space(const char *p) {
    while (*p && isspace((unsigned char)*p)) p++;
    return *p == '\0';
}

static int env_float(const char *name, float fallback, float *out) {
    const char *raw = getenv(name);
    if (!raw) {
        *out = fallback;
        return 0;
    }
    errno = 0;
    char *end = NULL;
    double value = strtod(raw, &end);
    if (errno == ERANGE || end == raw || !only_space(end) || !isfinite(value))
        return -1;
    *out = (float)value;
    return isfinite(*out) ? 0 : -1;
}

static int env_seed(uint64_t *out) {
    const char *raw = getenv("SEED");
    if (!raw) {
        *out = 0x243F6A8885A308D3ULL;
        return 0;
    }
    errno = 0;
    char *end = NULL;
    unsigned long long value = strtoull(raw, &end, 0);
    if (*raw == '-' || errno == ERANGE || end == raw || !only_space(end)) return -1;
    *out = (uint64_t)value;
    return 0;
}

static const char *model_mode(void) {
    const char *mode = getenv("HMODE");
    if (!mode || !*mode) return "random";
    if (!strcmp(mode, "random") || !strcmp(mode, "decoupled") ||
        !strcmp(mode, "ferro") || !strcmp(mode, "zero")) return mode;
    return NULL;
}

static void make_model(uint64_t seed, const char *mode) {
    rng = seed;
    for (int i = 0; i < NQ; i++) h[i] = 0.0f;
    for (int i = 0; i < NQ; i++)
        for (int j = 0; j < NQ; j++) coupling[i][j] = 0.0f;

    if (mode && !strcmp(mode, "zero")) return;
    if (mode && !strcmp(mode, "ferro")) {
        for (int i = 0; i < NQ; i++) h[i] = 0.05f * hscale;
        for (int i = 0; i < NQ; i++)
            for (int j = i + 1; j < NQ; j++)
                coupling[i][j] = jscale / sqrtf((float)NQ);
        return;
    }
    if (mode && !strcmp(mode, "decoupled")) {
        for (int i = 0; i < NQ; i++) h[i] = hscale * nrand();
        return;
    }
    for (int i = 0; i < NQ; i++) h[i] = hscale * nrand();
    for (int i = 0; i < NQ; i++)
        for (int j = i + 1; j < NQ; j++)
            coupling[i][j] = jscale * nrand() / sqrtf((float)NQ);
}

static inline float score_state(uint32_t state) {
    int z[NQ];
    float score = 0.0f;
    for (int i = 0; i < NQ; i++) {
        z[i] = (state >> i) & 1u ? -1 : 1;
        score -= h[i] * (float)z[i];
    }
    for (int i = 0; i < NQ; i++)
        for (int j = i + 1; j < NQ; j++)
            score -= coupling[i][j] * (float)(z[i] * z[j]);
    return score;
}

static inline int is_free(int bit, int free_bits) {
    return bit < free_bits;
}

static inline int fixed_z(uint32_t block_id, int bit, int free_bits) {
    return ((block_id >> (bit - free_bits)) & 1u) ? -1 : 1;
}

static long double model_abs_sum(void) {
    long double total = 0.0L;
    for (int i = 0; i < NQ; i++) total += fabsl((long double)h[i]);
    for (int i = 0; i < NQ; i++)
        for (int j = i + 1; j < NQ; j++)
            total += fabsl((long double)coupling[i][j]);
    return total;
}

/* score_state performs at most one rounded float addition per one-body or
 * pair term. This conservative gamma bound lets the mean and upper interval
 * remain admissible for the float score, rather than only for ideal reals. */
static long double rounding_budget(void) {
    const long double terms = (long double)NQ +
                              (long double)NQ * (NQ - 1) / 2.0L;
    const long double x = terms * (long double)FLT_EPSILON;
    const long double gamma = x < 1.0L ? x / (1.0L - x) : 1.0L;
    return gamma * model_abs_sum();
}

static float outward_upper(long double value) {
    if (!isfinite((double)value)) return FLT_MAX;
    if (value >= (long double)FLT_MAX) return FLT_MAX;
    if (value <= -(long double)FLT_MAX) return -FLT_MAX;
    float result = (float)value;
    if ((long double)result < value) result = nextafterf(result, INFINITY);
    return result;
}

/* Mean score over the block: any term with at least one free distinct bit
 * averages to zero. The rounding budget makes this a lower bound for the
 * float scores used by the exhaustive oracle. */
static double block_mean(uint32_t block_id, int free_bits,
                         long double budget) {
    long double mean = 0.0L;
    for (int i = free_bits; i < NQ; i++)
        mean -= (long double)h[i] * (long double)fixed_z(block_id, i, free_bits);
    for (int i = free_bits; i < NQ; i++)
        for (int j = i + 1; j < NQ; j++)
            mean -= (long double)coupling[i][j] *
                    (long double)(fixed_z(block_id, i, free_bits) *
                                  fixed_z(block_id, j, free_bits));
    return nextafter((double)(mean - budget), -INFINITY);
}

/* Interval upper bound on max score in the block. */
static float block_ub(uint32_t block_id, int free_bits,
                      long double budget) {
    long double ub = 0.0L;
    for (int i = 0; i < NQ; i++) {
        if (is_free(i, free_bits)) ub += fabsl((long double)h[i]);
        else ub -= (long double)h[i] *
                   (long double)fixed_z(block_id, i, free_bits);
    }
    for (int i = 0; i < NQ; i++) {
        for (int j = i + 1; j < NQ; j++) {
            if (is_free(i, free_bits) || is_free(j, free_bits)) {
                ub += fabsl((long double)coupling[i][j]);
            } else {
                ub -= (long double)coupling[i][j] *
                      (long double)(fixed_z(block_id, i, free_bits) *
                                    fixed_z(block_id, j, free_bits));
            }
        }
    }
    return outward_upper(ub + budget);
}

static void build_bounds(BoundBlock *pages, BoundBlock *chunks,
                         long double budget) {
    const int page_bits = __builtin_ctz(PAGE);
    const int chunk_bits = __builtin_ctz(CHUNK);
    for (uint32_t i = 0; i < N_PAGES; i++) {
        pages[i].mean = block_mean(i, page_bits, budget);
        pages[i].ub = block_ub(i, page_bits, budget);
    }
    for (uint32_t i = 0; i < N_CHUNKS; i++) {
        chunks[i].mean = block_mean(i, chunk_bits, budget);
        chunks[i].ub = block_ub(i, chunk_bits, budget);
    }
}

typedef struct { float ub; uint32_t id; } Candidate;

static void insert_candidate(Candidate *top, uint32_t count,
                             float ub, uint32_t id) {
    if (ub <= top[count - 1].ub) return;
    uint32_t pos = count - 1;
    while (pos > 0 && ub > top[pos - 1].ub) {
        top[pos] = top[pos - 1];
        pos--;
    }
    top[pos].ub = ub;
    top[pos].id = id;
}

static double log_add_exp(double a, double b) {
    if (isinf(a) && a < 0.0) return b;
    if (isinf(b) && b < 0.0) return a;
    if (a < b) { double t = a; a = b; b = t; }
    if (isinf(a)) return a;
    return a + log1p(exp(b - a));
}

int main(void) {
    uint64_t seed;
    if (env_seed(&seed) != 0 || env_float("BETA", 2.0f, &beta) != 0 ||
        env_float("DP", 2.0f, &dp) != 0 || env_float("DC", 1.0f, &dc) != 0 ||
        env_float("HSCALE", 1.0f, &hscale) != 0 ||
        env_float("JSCALE", 0.75f, &jscale) != 0 || beta <= 0 || dp < 0 || dc < 0) {
        fprintf(stderr, "invalid finite parameters (beta>0, DP/DC>=0)\n");
        return 2;
    }
    const char *mode = model_mode();
    if (!mode) {
        fprintf(stderr, "HMODE must be random, decoupled, ferro, or zero\n");
        return 2;
    }
    const int verify = getenv("VERIFY") ? atoi(getenv("VERIFY")) != 0 : 1;
    make_model(seed, mode);
    for (int i = 0; i < NQ; i++) {
        if (!isfinite(h[i])) {
            fprintf(stderr, "model coefficient overflow\n");
            return 2;
        }
        for (int j = i + 1; j < NQ; j++)
            if (!isfinite(coupling[i][j])) {
                fprintf(stderr, "model coefficient overflow\n");
                return 2;
            }
    }
    if (!isfinite(model_abs_sum()) || model_abs_sum() > (long double)FLT_MAX) {
        fprintf(stderr, "model score range is not representable\n");
        return 2;
    }

    BoundBlock *pages = calloc(N_PAGES, sizeof(*pages));
    BoundBlock *chunks = calloc(N_CHUNKS, sizeof(*chunks));
    if (!pages || !chunks) {
        fprintf(stderr, "allocation failed\n");
        free(pages); free(chunks);
        return 3;
    }
    const long double budget = rounding_budget();
    const double build_start = now_ms();
    build_bounds(pages, chunks, budget);
    const double build_ms = now_ms() - build_start;

    uint64_t bound_viol = 0;
    float max_bound_gap = 0.0f;
    if (verify) {
        for (uint32_t p = 0; p < N_PAGES; p++) {
            for (uint32_t i = 0; i < PAGE; i++) {
                float gap = score_state(p * PAGE + i) - pages[p].ub;
                if (gap > 1e-4f) bound_viol++;
                if (gap > max_bound_gap) max_bound_gap = gap;
            }
        }
        for (uint32_t g = 0; g < N_CHUNKS; g++) {
            for (uint32_t i = 0; i < CHUNK; i++) {
                float gap = score_state(g * CHUNK + i) - chunks[g].ub;
                if (gap > 1e-4f) bound_viol++;
                if (gap > max_bound_gap) max_bound_gap = gap;
            }
        }
    }

    const double brute_start = now_ms();
    float exact_max = -FLT_MAX;
    uint32_t exact_arg = 0;
    for (uint32_t state = 0; state < N_STATES; state++) {
        const float score = score_state(state);
        if (score > exact_max) {
            exact_max = score;
            exact_arg = state;
        }
    }
    double z_brute = 0.0, e_brute = 0.0;
    for (uint32_t state = 0; state < N_STATES; state++) {
        const float score = score_state(state);
        const double weight = exp((double)beta * (double)(score - exact_max));
        z_brute += weight;
        e_brute += weight * (double)(-score);
    }
    const double f_exact = -exact_max - log(z_brute) / (double)beta;
    const double e_exact = e_brute / z_brute;
    const double s_exact = (double)beta * (e_exact - f_exact);
    const double brute_ms = now_ms() - brute_start;

    const double xp_start = now_ms();
    Candidate top[TOPK];
    for (int i = 0; i < TOPK; i++) { top[i].ub = -FLT_MAX; top[i].id = 0; }
    for (uint32_t p = 0; p < N_PAGES; p++) insert_candidate(top, TOPK, pages[p].ub, p);

    float best = -FLT_MAX;
    uint32_t best_arg = 0;
    for (int k = 0; k < TOPK; k++) {
        const uint32_t first = top[k].id * PAGE;
        for (uint32_t i = 0; i < PAGE; i++) {
            const uint32_t state = first + i;
            const float score = score_state(state);
            if (score > best) { best = score; best_arg = state; }
        }
    }

    /* Accumulate in log space: a finite positive beta must not make an
     * admissible upper tail overflow before it becomes a free-energy bound. */
    double log_z_lo = -INFINITY, log_z_hi = -INFINITY;
    uint64_t pages_pruned = 0, chunks_pruned = 0;
    uint64_t chunks_open = 0, states_scanned = 0;
    float open_best = -FLT_MAX;
    uint32_t open_arg = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) {
        if (pages[p].ub < best - dp) {
            pages_pruned++;
            log_z_lo = log_add_exp(log_z_lo,
                log((double)PAGE) + (double)beta * (pages[p].mean - best));
            log_z_hi = log_add_exp(log_z_hi,
                log((double)PAGE) + (double)beta *
                ((double)pages[p].ub - best));
            continue;
        }
        for (uint32_t c = 0; c < CPB; c++) {
            const uint32_t g = p * CPB + c;
            if (chunks[g].ub < best - dc) {
                chunks_pruned++;
                log_z_lo = log_add_exp(log_z_lo,
                    log((double)CHUNK) + (double)beta *
                    (chunks[g].mean - best));
                log_z_hi = log_add_exp(log_z_hi,
                    log((double)CHUNK) + (double)beta *
                    ((double)chunks[g].ub - best));
                continue;
            }
            chunks_open++;
            for (uint32_t i = 0; i < CHUNK; i++) {
                const uint32_t state = g * CHUNK + i;
                const float score = score_state(state);
                const double log_weight = (double)beta *
                                          (double)(score - best);
                log_z_lo = log_add_exp(log_z_lo, log_weight);
                log_z_hi = log_add_exp(log_z_hi, log_weight);
                states_scanned++;
                if (score > open_best) { open_best = score; open_arg = state; }
            }
        }
    }
    const uint32_t xp_arg = open_best > best ? open_arg : best_arg;
    const double f_lo = -best - log_z_hi / (double)beta;
    const double f_hi = -best - log_z_lo / (double)beta;
    const double xp_ms = now_ms() - xp_start;
    const double end_to_end_ms = build_ms + xp_ms;
    const double query_speedup = xp_ms > 0.0 ? brute_ms / xp_ms : 0.0;
    const double end_to_end_speedup = end_to_end_ms > 0.0
        ? brute_ms / end_to_end_ms : 0.0;
    const double chunk_fraction = (double)chunks_open / (double)N_CHUNKS;
    const int bracket_ok = f_lo <= f_exact + 1e-7 && f_exact <= f_hi + 1e-7;

    printf("{\"model\":\"ising\",\"nq\":%d,\"n\":%u,\"page\":%d,"
           "\"chunk\":%d,\"seed\":%" PRIu64 ",\"beta\":%.9g,"
           "\"hmode\":\"%s\",\"hscale\":%.9g,\"jscale\":%.9g,"
           "\"exact_arg\":%u,\"xp_arg\":%u,\"hit\":%d,"
           "\"ground_certified\":%d,\"bounds_verified\":%d,"
           "\"exact_score\":%.9g,\"F_exact\":%.12g,"
           "\"E_exact\":%.12g,\"S_exact\":%.12g,"
           "\"F_lo\":%.12g,\"F_hi\":%.12g,"
           "\"bracket_width\":%.12g,\"bracket_ok\":%d,"
           "\"thermo_certified\":%d,\"bound_viol\":%" PRIu64 ","
           "\"max_bound_gap\":%.9g,\"rounding_budget\":%.9g,"
           "\"pages_pruned\":%" PRIu64 ",\"chunks_pruned\":%" PRIu64 ","
           "\"chunks_open\":%" PRIu64 ",\"chunk_fraction\":%.9g,"
           "\"states_scanned\":%" PRIu64 ","
           "\"build_ms\":%.6f,\"brute_ms\":%.6f,\"xp_ms\":%.6f,"
           "\"end_to_end_ms\":%.6f,\"query_speedup\":%.6f,"
           "\"end_to_end_speedup\":%.6f}\n",
           NQ, N_STATES, PAGE, CHUNK, seed, (double)beta,
           mode, (double)hscale, (double)jscale, exact_arg, xp_arg,
           xp_arg == exact_arg, verify && xp_arg == exact_arg, verify,
           (double)exact_max, f_exact, e_exact, s_exact, f_lo, f_hi,
           f_hi - f_lo, bracket_ok, verify && bracket_ok, (uint64_t)bound_viol,
           (double)max_bound_gap, (double)budget, pages_pruned, chunks_pruned,
           chunks_open, chunk_fraction, states_scanned, build_ms, brute_ms,
           xp_ms, end_to_end_ms, query_speedup, end_to_end_speedup);

    free(pages);
    free(chunks);
    return (xp_arg == exact_arg && bound_viol == 0 && bracket_ok) ? 0 : 1;
}

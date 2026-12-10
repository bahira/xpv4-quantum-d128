/* XPv4 D=128 on the 20-qubit hypercube lifting.
 *
 * The default `ALGORITHM=xpv4` path preserves the original benchmark: it builds
 * the K table, page/chunk metadata, checks the bounds, runs a brute-force
 * FP32 reference, then runs XPv4 pruning.
 *
 * `ALGORITHM=exact` (or `--exact`) is the production fast path for this
 * particular diagonal, separable Hamiltonian. It computes the ground state and
 * the complete Gibbs thermodynamics in O(NQ), without building K or allocating
 * the ~180 MiB XPv4 index. This is exact for the current model, not a generic
 * quantum simulator.
 *
 * The input parser is deliberately strict: beta must be finite and positive,
 * DP/DC must be finite and non-negative, and SEED must be an unsigned integer.
 */
#define _GNU_SOURCE
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define XP_VERSION "0.3.0"
#define D 128
#define NQ 20
#define N_TOK (1u << NQ)
#define PAGE 256
#define CHUNK 16
#define N_PAGES (N_TOK / PAGE)
#define N_CHUNKS (N_TOK / CHUNK)

static uint64_t rng = 0x243F6A8885A308D3ULL;

static uint64_t xs(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static float urand(void) {
    return (float)((xs() >> 40) * (1.0 / 16777216.0));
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

static int parse_float_env(const char *name, float fallback, float *out) {
    const char *raw = getenv(name);
    if (!raw) {
        *out = fallback;
        return 0;
    }
    errno = 0;
    char *end = NULL;
    double value = strtod(raw, &end);
    if (errno == ERANGE || end == raw || !only_space(end) || !isfinite(value)) {
        fprintf(stderr, "error: %s must be a finite number, got '%s'\n", name, raw);
        return -1;
    }
    *out = (float)value;
    if (!isfinite(*out)) {
        fprintf(stderr, "error: %s is outside the FP32 range\n", name);
        return -1;
    }
    return 0;
}

static int parse_seed_env(uint64_t fallback, uint64_t *out) {
    const char *raw = getenv("SEED");
    if (!raw) {
        *out = fallback;
        return 0;
    }
    if (*raw == '-') {
        fprintf(stderr, "error: SEED must be an unsigned integer, got '%s'\n", raw);
        return -1;
    }
    errno = 0;
    char *end = NULL;
    unsigned long long value = strtoull(raw, &end, 0);
    if (errno == ERANGE || end == raw || !only_space(end)) {
        fprintf(stderr, "error: SEED must be an unsigned integer, got '%s'\n", raw);
        return -1;
    }
    *out = (uint64_t)value;
    return 0;
}

static double log2cosh(double x) {
    double ax = fabs(x);
    return ax + log1p(exp(-2.0 * ax));
}

/* Stable entropy contribution: log(2 cosh x) - x tanh(x). */
static double entropy_term(double x) {
    const double ax = fabs(x);
    const double y = exp(-2.0 * ax);
    return log1p(y) + (2.0 * ax * y) / (1.0 + y);
}

static void make_instance(float h[NQ], float q[D], uint64_t seed, float *qn) {
    rng = seed;
    for (int i = 0; i < NQ; i++) h[i] = nrand();
    for (int d = 0; d < D; d++) q[d] = 0.0f;
    for (int i = 0; i < NQ; i++) q[i] = -h[i];

    float norm2 = 0.0f;
    for (int d = 0; d < D; d++) norm2 += q[d] * q[d];
    *qn = sqrtf(norm2);
}

static int run_exact(const float h[NQ], float beta, uint64_t seed) {
    const double t0 = now_ms();
    uint32_t arg = 0;
    double sum_abs = 0.0;
    double logz = 0.0;
    double energy = 0.0;
    double entropy = 0.0;

    for (int i = 0; i < NQ; i++) {
        const double hi = (double)h[i];
        const double x = (double)beta * hi;
        if (hi > 0.0) arg |= (1u << i);
        sum_abs += fabs(hi);
        logz += log2cosh(x);
        energy -= hi * tanh(x);
        entropy += entropy_term(x);
    }

    const double free_energy = -logz / (double)beta;
    printf("Algorithm: analytic-exact (O(NQ), no index; beta=%.9g)\n", (double)beta);
    printf("Exact: arg=%u E_gs=%.9f | F=%.9f <E>=%.9f S=%.9f | "
           "exact_ms=%.3f | seed=0x%016llX\n",
           arg, -sum_abs, free_energy, energy, entropy, now_ms() - t0,
           (unsigned long long)seed);
    return 0;
}

static int8_t *K;
static float Q[D], Qn, beta = 2.0f;

typedef struct {
    int8_t L[D], U[D];
    float mu[D];
    float radius;
} Block;

static Block *pages;
static Block *chunks;

static inline float dot128(const float *a, const float *b) {
    float s = 0.0f;
    for (int d = 0; d < D; d++) s += a[d] * b[d];
    return s;
}

static inline float exact_score(uint32_t t) {
    const int8_t *k = K + (size_t)t * D;
    float s = 0.0f;
    for (int d = 0; d < D; d++) s += Q[d] * (float)k[d];
    return s;
}

static inline float block_mean(const Block *b) {
    return dot128(Q, b->mu);
}

static inline float block_ub(const Block *b) {
    float box = 0.0f, m = 0.0f;
    for (int d = 0; d < D; d++) {
        const float v = (Q[d] >= 0.0f) ? Q[d] * b->U[d] : Q[d] * b->L[d];
        box += v;
        m += Q[d] * b->mu[d];
    }
    const float ball = m + Qn * b->radius;
    return box < ball ? box : ball;
}

static void build_block(Block *b, uint32_t first, uint32_t size) {
    for (int d = 0; d < D; d++) {
        b->L[d] = 127;
        b->U[d] = -127;
        b->mu[d] = 0.0f;
    }
    for (uint32_t i = 0; i < size; i++) {
        const int8_t *k = K + (size_t)(first + i) * D;
        for (int d = 0; d < D; d++) {
            if (k[d] < b->L[d]) b->L[d] = k[d];
            if (k[d] > b->U[d]) b->U[d] = k[d];
            b->mu[d] += k[d];
        }
    }
    for (int d = 0; d < D; d++) b->mu[d] /= (float)size;

    float r2 = 0.0f;
    for (uint32_t i = 0; i < size; i++) {
        const int8_t *k = K + (size_t)(first + i) * D;
        float r = 0.0f;
        for (int d = 0; d < D; d++) {
            const float df = (float)k[d] - b->mu[d];
            r += df * df;
        }
        if (r > r2) r2 = r;
    }
    b->radius = sqrtf(r2) * (1.0f + 1e-6f);
}

static void free_index(void) {
    free(K);
    free(pages);
    free(chunks);
    K = NULL;
    pages = NULL;
    chunks = NULL;
}

static int run_xpv4(float dp, float dc, uint64_t seed) {
    K = malloc((size_t)N_TOK * D);
    pages = malloc((size_t)N_PAGES * sizeof(Block));
    chunks = malloc((size_t)N_CHUNKS * sizeof(Block));
    if (!K || !pages || !chunks) {
        fprintf(stderr, "error: unable to allocate XPv4 index (need about 180 MiB)\n");
        free_index();
        return 3;
    }

    double tb = now_ms();
    float h[NQ];
    make_instance(h, Q, seed, &Qn);
    for (uint32_t t = 0; t < N_TOK; t++) {
        int8_t *k = K + (size_t)t * D;
        memset(k, 0, D);
        for (int i = 0; i < NQ; i++) k[i] = ((t >> i) & 1u) ? -1 : 1;
    }
    for (uint32_t g = 0; g < N_CHUNKS; g++) build_block(&chunks[g], g * CHUNK, CHUNK);
    for (uint32_t p = 0; p < N_PAGES; p++) build_block(&pages[p], p * PAGE, PAGE);
    const double dtb = now_ms() - tb;

    long viol = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) {
        const float ub = block_ub(&pages[p]);
        for (uint32_t i = 0; i < PAGE; i++)
            if (exact_score(p * PAGE + i) > ub + 1e-3f) viol++;
    }
    for (uint32_t g = 0; g < N_CHUNKS; g++) {
        const float ub = block_ub(&chunks[g]);
        for (uint32_t i = 0; i < CHUNK; i++)
            if (exact_score(g * CHUNK + i) > ub + 1e-3f) viol++;
    }

    /* Brute-force FP32 reference. */
    double t0 = now_ms();
    float mx = -1e30f;
    uint32_t barg = 0;
    for (uint32_t t = 0; t < N_TOK; t++) {
        const float s = exact_score(t);
        if (s > mx) {
            mx = s;
            barg = t;
        }
    }
    double sum = 0.0, esum = 0.0;
    for (uint32_t t = 0; t < N_TOK; t++) {
        const float s = exact_score(t);
        const double w = exp((double)beta * (double)(s - mx));
        sum += w;
        esum += w * (double)(-s);
    }
    const float bf_F = -mx - (float)log(sum) / beta;
    const float bf_E = (float)(esum / sum);
    const float bf_S = beta * (bf_E - bf_F);
    const double dtbf = now_ms() - t0;

    /* XPv4 search. */
    t0 = now_ms();
    typedef struct { float s; uint32_t p; } Cand;
    Cand top[8];
    for (int k = 0; k < 8; k++) {
        top[k].s = -1e30f;
        top[k].p = 0;
    }
    for (uint32_t p = 0; p < N_PAGES; p++) {
        const float ub = block_ub(&pages[p]);
        if (ub > top[7].s) {
            int pos = 7;
            while (pos > 0 && ub > top[pos - 1].s) {
                top[pos] = top[pos - 1];
                pos--;
            }
            top[pos].s = ub;
            top[pos].p = p;
        }
    }

    float m_best = -1e30f;
    uint32_t arg_best = 0;
    for (int k = 0; k < 8; k++) {
        const uint32_t p = top[k].p;
        for (uint32_t i = 0; i < PAGE; i++) {
            const uint32_t t = p * PAGE + i;
            const float s = exact_score(t);
            if (s > m_best) {
                m_best = s;
                arg_best = t;
            }
        }
    }

    sum = 0.0;
    esum = 0.0;
    uint64_t ck = 0;
    float l0max = -1e30f;
    uint32_t l0arg = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) {
        const Block *b = &pages[p];
        const float ub = block_ub(b);
        if (ub < m_best - dp) {
            const float ms = block_mean(b);
            const double w = PAGE * exp((double)beta * (double)(ms - m_best));
            sum += w;
            esum += w * (double)(-ms);
            continue;
        }
        for (uint32_t c = 0; c < PAGE / CHUNK; c++) {
            const uint32_t g = p * (PAGE / CHUNK) + c;
            const Block *cb = &chunks[g];
            const float cub = block_ub(cb);
            if (cub < m_best - dc) {
                const float ms = block_mean(cb);
                const double w = CHUNK * exp((double)beta * (double)(ms - m_best));
                sum += w;
                esum += w * (double)(-ms);
                continue;
            }
            ck++;
            for (uint32_t i = 0; i < CHUNK; i++) {
                const uint32_t t = g * CHUNK + i;
                const float s = exact_score(t);
                if (s > l0max) {
                    l0max = s;
                    l0arg = t;
                }
                const double w = exp((double)beta * (double)(s - m_best));
                sum += w;
                esum += w * (double)(-s);
            }
        }
    }
    const float xp_F = -m_best - (float)log(sum) / beta;
    const float xp_E = (float)(esum / sum);
    const float xp_S = beta * (xp_E - xp_F);
    const uint32_t xp_arg = (l0max > m_best) ? l0arg : arg_best;
    const double dtxp = now_ms() - t0;

    printf("Build+index: %.1f ms (D=%d, n=%d qubits, N=%u, beta=%.2f)\n",
           dtb, D, NQ, N_TOK, beta);
    printf("Brute force FP32: %.1f ms  arg=%u E_gs=%.5f | F=%.5f <E>=%.5f S=%.5f\n",
           dtbf, barg, -mx, bf_F, bf_E, bf_S);
    printf("XPv4: %.1f ms | hits=%d/1 (arg=%u) | dF=%.6f dE=%.6f dS=%.6f | "
           "chunks %llu/%d (%.3f%%) | bounds %ld viol\n",
           dtxp, xp_arg == barg ? 1 : 0, xp_arg,
           fabsf(xp_F - bf_F), fabsf(xp_E - bf_E), fabsf(xp_S - bf_S),
           (unsigned long long)ck, N_CHUNKS,
           100.0 * (double)ck / N_CHUNKS, viol);

    const int rc = (viol == 0 && xp_arg == barg) ? 0 : 1;
    free_index();
    return rc;
}

static void usage(const char *argv0) {
    printf("XPv4 D=128 hypercube solver %s\n\n", XP_VERSION);
    printf("Usage: %s [--exact] [--help] [--version]\n\n", argv0);
    printf("Default algorithm: XPv4 benchmark (builds the 180 MiB index).\n");
    printf("Exact algorithm:   ALGORITHM=exact %s --exact\n\n", argv0);
    printf("Environment:\n");
    printf("  ALGORITHM=xpv4|exact   default xpv4\n");
    printf("  SEED=<uint64>          decimal or 0x-prefixed, default 0x%016llX\n",
           (unsigned long long)0x243F6A8885A308D3ULL);
    printf("  BETA=<float>            finite and > 0, default 2\n");
    printf("  DP=<float>              finite and >= 0, default 2\n");
    printf("  DC=<float>              finite and >= 0, default 1\n");
}

int main(int argc, char **argv) {
    int force_exact = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--help") || !strcmp(argv[i], "-h")) {
            usage(argv[0]);
            return 0;
        }
        if (!strcmp(argv[i], "--version")) {
            printf("%s\n", XP_VERSION);
            return 0;
        }
        if (!strcmp(argv[i], "--exact")) {
            force_exact = 1;
            continue;
        }
        fprintf(stderr, "error: unknown argument '%s' (try --help)\n", argv[i]);
        return 2;
    }

    const char *algorithm = getenv("ALGORITHM");
    if (!algorithm || !*algorithm) algorithm = "xpv4";
    if (force_exact) algorithm = "exact";
    if (strcmp(algorithm, "xpv4") && strcmp(algorithm, "exact") && strcmp(algorithm, "analytic")) {
        fprintf(stderr, "error: ALGORITHM must be xpv4 or exact, got '%s'\n", algorithm);
        return 2;
    }

    uint64_t seed = 0;
    if (parse_seed_env(0x243F6A8885A308D3ULL, &seed) != 0) return 2;
    if (parse_float_env("BETA", 2.0f, &beta) != 0 || beta <= 0.0f) {
        fprintf(stderr, "error: BETA must be finite and > 0\n");
        return 2;
    }

    float dp = 2.0f, dc = 1.0f;
    if (parse_float_env("DP", 2.0f, &dp) != 0 || dp < 0.0f) {
        fprintf(stderr, "error: DP must be finite and >= 0\n");
        return 2;
    }
    if (parse_float_env("DC", 1.0f, &dc) != 0 || dc < 0.0f) {
        fprintf(stderr, "error: DC must be finite and >= 0\n");
        return 2;
    }

    float h[NQ];
    if (!strcmp(algorithm, "exact") || !strcmp(algorithm, "analytic")) {
        float unused_q[D], unused_qn;
        make_instance(h, unused_q, seed, &unused_qn);
        return run_exact(h, beta, seed);
    }
    return run_xpv4(dp, dc, seed);
}

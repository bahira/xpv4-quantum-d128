/* XPv4 D=128 on the 20-qubit hypercube lifting.
   Basis state k in [0,2^20) maps to the Pauli-Z signs z_i = (-1)^{k_i} for
   i<20 (padded to D=128 with zeros), so K_k is a +-1 hypercube vertex. For a
   diagonal Hamiltonian H = sum_i h_i Z_i the energy is E_k = sum_i h_i z_i, and
   maximizing <Q,K_k> with Q_i = -h_i is minimizing E_k (ground state).
   The XPv4 page/chunk hierarchy prunes with the exact dual bound
       UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
   both provably >= max_k <Q,K_k>. The Gibbs average at beta is also compared
   (F, <E>, S). Checked against a brute-force FP32 oracle. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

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
static float urand(void) { return (float)((xs() >> 40) * (1.0 / 16777216.0)); }
static float nrand(void) { float u = urand(); if (u < 1e-7f) u = 1e-7f; return sqrtf(-2.0f * logf(u)) * cosf(6.283185307f * urand()); }
static double now_ms(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6; }

static int8_t *K;
static float   Q[D], Qn, beta = 2.0f;

typedef struct { int8_t L[D], U[D]; float mu[D]; float radius; } Block;
static Block *pages, *chunks;

static inline float dot128(const float *a, const float *b) { float s = 0; for (int d = 0; d < D; d++) s += a[d] * b[d]; return s; }
static inline float exact_score(uint32_t t) { const int8_t *k = K + (size_t)t * D; float s = 0; for (int d = 0; d < D; d++) s += Q[d] * (float)k[d]; return s; }
static inline float block_mean(const Block *b) { return dot128(Q, b->mu); }
static inline float block_ub(const Block *b) {
    float box = 0, m = 0;
    for (int d = 0; d < D; d++) { float v = (Q[d] >= 0) ? Q[d] * b->U[d] : Q[d] * b->L[d]; box += v; m += Q[d] * b->mu[d]; }
    float ball = m + Qn * b->radius;
    return (box < ball ? box : ball);
}

int main(void) {
    if (getenv("BETA")) beta = (float)atof(getenv("BETA"));
    float dp = 2.0f, dc = 1.0f;
    if (getenv("DP")) dp = (float)atof(getenv("DP"));
    if (getenv("DC")) dc = (float)atof(getenv("DC"));

    K = malloc((size_t)N_TOK * D);
    pages = malloc((size_t)N_PAGES * sizeof(Block));
    chunks = malloc((size_t)N_CHUNKS * sizeof(Block));
    if (!K || !pages || !chunks) { fprintf(stderr, "OOM\n"); return 1; }

    double tb = now_ms();
    float h[NQ];
    for (int i = 0; i < NQ; i++) h[i] = nrand();
    for (int d = 0; d < D; d++) Q[d] = 0;
    for (int i = 0; i < NQ; i++) Q[i] = -h[i];
    Qn = sqrtf(dot128(Q, Q));
    for (uint32_t t = 0; t < N_TOK; t++) {
        int8_t *k = K + (size_t)t * D;
        memset(k, 0, D);
        for (int i = 0; i < NQ; i++) k[i] = ((t >> i) & 1u) ? -1 : 1;
    }

    for (uint32_t g = 0; g < N_CHUNKS; g++) {
        Block *b = &chunks[g]; uint32_t first = g * CHUNK;
        for (int d = 0; d < D; d++) { b->L[d] = 127; b->U[d] = -127; b->mu[d] = 0; }
        for (uint32_t i = 0; i < CHUNK; i++) { const int8_t *k = K + (size_t)(first + i) * D; for (int d = 0; d < D; d++) { if (k[d] < b->L[d]) b->L[d] = k[d]; if (k[d] > b->U[d]) b->U[d] = k[d]; b->mu[d] += k[d]; } }
        for (int d = 0; d < D; d++) b->mu[d] /= CHUNK;
        float r2 = 0;
        for (uint32_t i = 0; i < CHUNK; i++) { const int8_t *k = K + (size_t)(first + i) * D; float r = 0; for (int d = 0; d < D; d++) { float df = (float)k[d] - b->mu[d]; r += df * df; } if (r > r2) r2 = r; }
        b->radius = sqrtf(r2) * (1.0f + 1e-6f);
    }
    for (uint32_t p = 0; p < N_PAGES; p++) {
        Block *b = &pages[p]; uint32_t first = p * PAGE;
        for (int d = 0; d < D; d++) { b->L[d] = 127; b->U[d] = -127; b->mu[d] = 0; }
        for (uint32_t i = 0; i < PAGE; i++) { const int8_t *k = K + (size_t)(first + i) * D; for (int d = 0; d < D; d++) { if (k[d] < b->L[d]) b->L[d] = k[d]; if (k[d] > b->U[d]) b->U[d] = k[d]; b->mu[d] += k[d]; } }
        for (int d = 0; d < D; d++) b->mu[d] /= PAGE;
        float r2 = 0;
        for (uint32_t i = 0; i < PAGE; i++) { const int8_t *k = K + (size_t)(first + i) * D; float r = 0; for (int d = 0; d < D; d++) { float df = (float)k[d] - b->mu[d]; r += df * df; } if (r > r2) r2 = r; }
        b->radius = sqrtf(r2) * (1.0f + 1e-6f);
    }
    double dtb = now_ms() - tb;

    long viol = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) { float ub = block_ub(&pages[p]); for (uint32_t i = 0; i < PAGE; i++) if (exact_score(p * PAGE + i) > ub + 1e-3f) viol++; }
    for (uint32_t g = 0; g < N_CHUNKS; g++) { float ub = block_ub(&chunks[g]); for (uint32_t i = 0; i < CHUNK; i++) if (exact_score(g * CHUNK + i) > ub + 1e-3f) viol++; }

    /* brute-force oracle */
    double t0 = now_ms();
    float mx = -1e30f; uint32_t barg = 0;
    for (uint32_t t = 0; t < N_TOK; t++) { float s = exact_score(t); if (s > mx) { mx = s; barg = t; } }
    double sum = 0.0, esum = 0.0;
    for (uint32_t t = 0; t < N_TOK; t++) { float s = exact_score(t); double w = exp((double)beta * (double)(s - mx)); sum += w; esum += w * (double)(-s); }
    float bf_F = -mx - (float)log(sum) / beta, bf_E = (float)(esum / sum), bf_S = beta * (bf_E - bf_F);
    double dtbf = now_ms() - t0;

    /* XPv4 */
    t0 = now_ms();
    typedef struct { float s; uint32_t p; } Cand;
    Cand top[8]; for (int k = 0; k < 8; k++) { top[k].s = -1e30f; top[k].p = 0; }
    for (uint32_t p = 0; p < N_PAGES; p++) { float ub = block_ub(&pages[p]); if (ub > top[7].s) { int pos = 7; while (pos > 0 && ub > top[pos - 1].s) { top[pos] = top[pos - 1]; pos--; } top[pos].s = ub; top[pos].p = p; } }
    float m_best = -1e30f; uint32_t arg_best = 0;
    for (int k = 0; k < 8; k++) { uint32_t p = top[k].p; for (uint32_t i = 0; i < PAGE; i++) { uint32_t t = p * PAGE + i; float s = exact_score(t); if (s > m_best) { m_best = s; arg_best = t; } } }
    sum = 0.0; esum = 0.0;
    uint64_t ck = 0; float l0max = -1e30f; uint32_t l0arg = 0;
    for (uint32_t p = 0; p < N_PAGES; p++) {
        const Block *b = &pages[p]; float ub = block_ub(b);
        if (ub < m_best - dp) {
            float ms = block_mean(b); double w = PAGE * exp((double)beta * (double)(ms - m_best)); sum += w; esum += w * (double)(-ms);
            continue;
        }
        for (uint32_t c = 0; c < PAGE / CHUNK; c++) {
            uint32_t g = p * (PAGE / CHUNK) + c; const Block *cb = &chunks[g]; float cub = block_ub(cb);
            if (cub < m_best - dc) {
                float ms = block_mean(cb); double w = CHUNK * exp((double)beta * (double)(ms - m_best)); sum += w; esum += w * (double)(-ms);
                continue;
            }
            ck++;
            for (uint32_t i = 0; i < CHUNK; i++) {
                uint32_t t = g * CHUNK + i; float s = exact_score(t); if (s > l0max) { l0max = s; l0arg = t; }
                double w = exp((double)beta * (double)(s - m_best)); sum += w; esum += w * (double)(-s);
            }
        }
    }
    float xp_F = -m_best - (float)log(sum) / beta, xp_E = (float)(esum / sum), xp_S = beta * (xp_E - xp_F);
    uint32_t xp_arg = (l0max > m_best) ? l0arg : arg_best;
    double dt_xp = now_ms() - t0;

    printf("Build+index: %.1f ms (D=%d, n=%d qubits, N=%u, beta=%.2f)\n", dtb, D, NQ, N_TOK, beta);
    printf("Brute force FP32: %.1f ms  arg=%u E_gs=%.5f | F=%.5f <E>=%.5f S=%.5f\n", dtbf, barg, -mx, bf_F, bf_E, bf_S);
    printf("XPv4: %.1f ms | hits=%d/1 (arg=%u) | dF=%.6f dE=%.6f dS=%.6f | chunks %llu/%d (%.3f%%) | bounds %ld viol\n",
           dt_xp, xp_arg == barg ? 1 : 0, xp_arg, fabsf(xp_F - bf_F), fabsf(xp_E - bf_E), fabsf(xp_S - bf_S),
           (unsigned long long)ck, N_CHUNKS, 100.0 * (double)ck / N_CHUNKS, viol);
    return (viol == 0 && xp_arg == barg) ? 0 : 1;
}

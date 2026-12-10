/* xp_lab.c -- instrumented / parameterised research build of xp_quantum_d128.
 *
 * Same algorithm and data layout as the original, plus:
 *   - compile-time knobs: NQ, DDIM, PAGE, CHUNK, TOPK (-D...)
 *   - runtime knobs (env): SEED, BETA, DP, DC, HSCALE, HMODE, ZEROBITS,
 *                          VERIFY, NOBRUTE, DUMPH
 *   - an independent CLOSED-FORM oracle (the Hamiltonian is diagonal, so the
 *     ground state and the whole partition function factorise);
 *   - three Gibbs reweightings of pruned blocks:
 *       REWEIGHT=mf     original centroid / mean-field estimate
 *       REWEIGHT=exact  exact block sum via prod_i 2cosh(beta Q_i)
 *       REWEIGHT=ignore drop pruned blocks entirely (ablation)
 *   - a certified bracket F_lo <= F_exact <= F_hi (Jensen / block UB);
 *   - bound diagnostics (FP32 vs FP64, box vs ball, box == block maximum);
 *   - timing per phase, peak RSS, machine-readable JSON on stdout.
 *
 * Build:
 *   gcc -O3 -march=native -std=gnu11 -Wall -Wextra \
 *       experiments/xp_lab.c -o build/xp_lab -lm
 *   SEED=1 BETA=3 ./build/xp_lab
 */
#define _GNU_SOURCE
#include <errno.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <sys/resource.h>

#ifndef NQ
#define NQ 20
#endif
#ifndef DDIM
#define DDIM 128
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

#define N_TOK   (1u << NQ)
#define N_PAGES (N_TOK / PAGE)
#define N_CHUNKS (N_TOK / CHUNK)
#define CPB     (PAGE / CHUNK)

#if (NQ < 6) || (NQ > 24)
#error "NQ must be in [6,24]"
#endif
#if (DDIM < NQ)
#error "DDIM must be >= NQ (extra dims are zero-padded)"
#endif
_Static_assert((N_TOK % PAGE) == 0, "PAGE must divide N_TOK");
_Static_assert((PAGE % CHUNK) == 0, "CHUNK must divide PAGE");
_Static_assert((CHUNK > 0) && (TOPK > 0), "bad CHUNK/TOPK");
_Static_assert((PAGE & (PAGE - 1)) == 0, "PAGE must be a power of two");
_Static_assert((CHUNK & (CHUNK - 1)) == 0, "CHUNK must be a power of two");

#define FBITS_CHUNK (31 - __builtin_clz(CHUNK))
#define FBITS_PAGE  (31 - __builtin_clz(PAGE))

typedef struct { int8_t L[DDIM], U[DDIM]; float mu[DDIM]; float radius; } Block;

static uint64_t rng = 0x243F6A8885A308D3ULL;
static uint64_t xs(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static float urand(void) { return (float)((xs() >> 40) * (1.0 / 16777216.0)); }
static float nrand(void) {
    float u = urand(); if (u < 1e-7f) u = 1e-7f;
    return sqrtf(-2.0f * logf(u)) * cosf(6.283185307f * urand());
}
static double now_ms(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6;
}
static long rss_kb(void) {
    struct rusage r; getrusage(RUSAGE_SELF, &r); return r.ru_maxrss;
}
static double log2cosh(double x) {
    double ax = fabs(x);
    return ax + log1p(exp(-2.0 * ax));
}
static double entropy_term(double x) {
    double ax = fabs(x), y = exp(-2.0 * ax);
    return log1p(y) + (2.0 * ax * y) / (1.0 + y);
}
static void jnum(double x) { if (isfinite(x)) printf("%.12g", x); else printf("null"); }

static const char *getstr(const char *k, const char *def) {
    const char *v = getenv(k); return v ? v : def;
}
static double getdbl(const char *k, double def) {
    const char *v = getenv(k);
    if (!v) return def;
    errno = 0;
    char *end = NULL;
    double x = strtod(v, &end);
    if (errno == ERANGE || end == v || *end != '\0' || !isfinite(x)) return NAN;
    return x;
}

static int8_t *K;
static Block *pages, *chunks;
static float Q[DDIM], Qn, beta = 2.0f;
static long ball_lt_box = 0;

static inline float dot128(const float *a, const float *b) {
    float s = 0; for (int d = 0; d < DDIM; d++) s += a[d] * b[d]; return s;
}
static inline float exact_score(uint32_t t) {
    const int8_t *k = K + (size_t)t * DDIM;
    float s = 0; for (int d = 0; d < DDIM; d++) s += Q[d] * (float)k[d];
    return s;
}
static inline float block_mean(const Block *b) { return dot128(Q, b->mu); }
static inline double block_ub_f64(const Block *b) {
    double box = 0, m = 0;
    for (int d = 0; d < DDIM; d++) {
        box += (double)Q[d] * ((Q[d] >= 0) ? (double)b->U[d] : (double)b->L[d]);
        m   += (double)Q[d] * (double)b->mu[d];
    }
    double ball = m + (double)Qn * (double)b->radius;
    return box < ball ? box : ball;
}
static inline float block_ub(const Block *b) {
    float box = 0, m = 0;
    for (int d = 0; d < DDIM; d++) {
        float v = (Q[d] >= 0) ? Q[d] * b->U[d] : Q[d] * b->L[d];
        box += v; m += Q[d] * b->mu[d];
    }
    float ball = m + Qn * b->radius;
    if (ball < box) ball_lt_box++;
    return (box < ball ? box : ball);
}

/* exact contribution of a pruned block whose low `fbits` bits are free */
typedef struct { double logA, B; } FreeBits;
static FreeBits freebits(int fbits) {
    FreeBits f = {0.0, 0.0};
    for (int i = 0; i < fbits && i < NQ; i++) {
        double x = (double)beta * (double)Q[i];
        f.logA += log2cosh(x);           /* = log prod_i 2cosh(beta Q_i) */
        f.B    += (double)Q[i] * tanh(x); /* d logA / d beta             */
    }
    return f;
}
static double fixed_part(uint32_t g, int fbits) {
    double c = 0;
    for (int i = fbits; i < NQ; i++) {
        int bit = (int)((g >> (i - fbits)) & 1u);
        c += (double)Q[i] * (bit ? -1.0 : 1.0);
    }
    return c;
}

int main(void) {
    const char *hmode = getstr("HMODE", "gauss");
    uint64_t seed0 = strtoull(getstr("SEED", "0x243F6A8885A308D3"), NULL, 0);
    rng    = seed0;
    beta   = (float)getdbl("BETA", 2.0);
    double dp = getdbl("DP", 2.0), dc = getdbl("DC", 1.0);
    float  hscale = (float)getdbl("HSCALE", 1.0);
    int    zerobits = (int)getdbl("ZEROBITS", 0);
    int    verify = (int)getdbl("VERIFY", 1);
    int    nobrute = (int)getdbl("NOBRUTE", 0);
    int    dumph = (int)getdbl("DUMPH", 0);

    K = malloc((size_t)N_TOK * DDIM);
    pages = malloc((size_t)N_PAGES * sizeof(Block));
    chunks = malloc((size_t)N_CHUNKS * sizeof(Block));
    if (!K || !pages || !chunks) { fprintf(stderr, "OOM\n"); return 2; }

    /* ---------- instance ---------- */
    float h[NQ];
    for (int i = 0; i < NQ; i++) {
        float v;
        if      (!strcmp(hmode, "zero"))     v = 0.0f;
        else if (!strcmp(hmode, "const"))    v = 1.0f;
        else if (!strcmp(hmode, "onehot"))   v = (i == 0) ? 1.0f : 1e-4f;
        else if (!strcmp(hmode, "expdecay")) v = ldexpf(urand() + 0.5f, -i);
        else if (!strcmp(hmode, "bimodal"))  v = (i & 1) ? 1.0f : -1.0f;
        else                                 v = nrand();
        h[i] = v * hscale;
    }
    for (int i = NQ - zerobits; i < NQ; i++) if (i >= 0) h[i] = 0.0f;
    for (int d = 0; d < DDIM; d++) Q[d] = 0;
    for (int i = 0; i < NQ; i++) Q[i] = -h[i];
    Qn = sqrtf(dot128(Q, Q));

    /* ---------- build + index ---------- */
    double tb = now_ms();
    for (uint32_t t = 0; t < N_TOK; t++) {
        int8_t *k = K + (size_t)t * DDIM;
        memset(k, 0, DDIM);
        for (int i = 0; i < NQ; i++) k[i] = ((t >> i) & 1u) ? -1 : 1;
    }
#define BUILD_BLOCKS(ARR, NB, SZ)                                                   \
    for (uint32_t g = 0; g < (NB); g++) {                                           \
        Block *b = &(ARR)[g]; uint32_t first = g * (SZ);                            \
        for (int d = 0; d < DDIM; d++) { b->L[d] = 127; b->U[d] = -127; b->mu[d] = 0; } \
        for (uint32_t i = 0; i < (SZ); i++) {                                        \
            const int8_t *k = K + (size_t)(first + i) * DDIM;                         \
            for (int d = 0; d < DDIM; d++) {                                          \
                if (k[d] < b->L[d]) b->L[d] = k[d];                                    \
                if (k[d] > b->U[d]) b->U[d] = k[d];                                    \
                b->mu[d] += k[d];                                                       \
            }                                                                           \
        }                                                                               \
        for (int d = 0; d < DDIM; d++) b->mu[d] /= (SZ);                               \
        float r2 = 0;                                                                  \
        for (uint32_t i = 0; i < (SZ); i++) {                                         \
            const int8_t *k = K + (size_t)(first + i) * DDIM; float r = 0;            \
            for (int d = 0; d < DDIM; d++) {                                           \
                float df = (float)k[d] - b->mu[d]; r += df * df;                        \
            }                                                                           \
            if (r > r2) r2 = r;                                                         \
        }                                                                               \
        b->radius = sqrtf(r2) * (1.0f + 1e-6f);                                       \
    }
    BUILD_BLOCKS(chunks, N_CHUNKS, CHUNK)
    BUILD_BLOCKS(pages, N_PAGES, PAGE)
#undef BUILD_BLOCKS
    double dt_build = now_ms() - tb;

    /* ---------- closed-form oracle ---------- */
    double mx64 = 0, logZ = 0, e_exact = 0, s_exact = 0;
    uint32_t exact_arg = 0;
    for (int i = 0; i < NQ; i++) {
        double qi = (double)Q[i];
        double x = (double)beta * (double)h[i];
        mx64 += fabs(qi);
        if (qi < 0) exact_arg |= (1u << i);
        logZ   += log2cosh(x);
        e_exact -= (double)h[i] * tanh(x);
        s_exact += entropy_term(x);
    }
    double f_exact = (beta != 0) ? -logZ / (double)beta : NAN;

    /* ---------- bound verification ---------- */
    double tv = now_ms();
    long viol = 0, viol64 = 0;
    double max_viol = 0, max_box_gap = 0;
    if (verify) {
#define VERIFY_BLOCKS(ARR, NB, SZ)                                          \
        for (uint32_t g = 0; g < (NB); g++) {                               \
            float ub = block_ub(&(ARR)[g]);                                 \
            double ub64 = block_ub_f64(&(ARR)[g]);                          \
            float mx = -1e30f;                                              \
            for (uint32_t i = 0; i < (SZ); i++) {                           \
                float sc = exact_score(g * (SZ) + i);                       \
                if (sc > mx) mx = sc;                                       \
                double dv = (double)sc - (double)ub;                        \
                if (dv > 1e-3) { viol++; if (dv > max_viol) max_viol = dv; } \
                double dv64 = (double)sc - ub64;                             \
                if (dv64 > 1e-3) viol64++;                                   \
            }                                                                \
            double gap = fabs((double)ub - (double)mx);                      \
            if (gap > max_box_gap) max_box_gap = gap;                        \
        }
        VERIFY_BLOCKS(pages, N_PAGES, PAGE)
        VERIFY_BLOCKS(chunks, N_CHUNKS, CHUNK)
#undef VERIFY_BLOCKS
    }
    double dt_verify = now_ms() - tv;

    /* ---------- brute force FP32 oracle (as in the original) ---------- */
    double t0 = now_ms();
    float mx = -1e30f; uint32_t barg = 0;
    double sum_bf = 0, esum_bf = 0;
    if (!nobrute) {
        for (uint32_t t = 0; t < N_TOK; t++) {
            float s = exact_score(t); if (s > mx) { mx = s; barg = t; }
        }
        for (uint32_t t = 0; t < N_TOK; t++) {
            float s = exact_score(t);
            double w = exp((double)beta * (double)(s - mx));
            sum_bf += w; esum_bf += w * (double)(-s);
        }
    }
    float bf_F = (!nobrute && beta != 0) ? (float)(-mx - log(sum_bf) / beta) : NAN;
    float bf_E = !nobrute ? (float)(esum_bf / sum_bf) : NAN;
    float bf_S = !nobrute ? beta * (bf_E - bf_F) : NAN;
    double dt_bf = now_ms() - t0;

    /* ---------- XPv4 search ---------- */
    t0 = now_ms();
    double t_prescan0 = t0;
    typedef struct { float s; uint32_t p; } Cand;
    Cand top[TOPK]; for (int k = 0; k < TOPK; k++) { top[k].s = -1e30f; top[k].p = 0; }
    for (uint32_t p = 0; p < N_PAGES; p++) {
        float ub = block_ub(&pages[p]);
        if (ub > top[TOPK - 1].s) {
            int pos = TOPK - 1;
            while (pos > 0 && ub > top[pos - 1].s) { top[pos] = top[pos - 1]; pos--; }
            top[pos].s = ub; top[pos].p = p;
        }
    }
    float m_best = -1e30f; uint32_t arg_best = 0;
    for (int k = 0; k < TOPK; k++) {
        uint32_t p = top[k].p;
        for (uint32_t i = 0; i < PAGE; i++) {
            uint32_t t = p * PAGE + i; float s = exact_score(t);
            if (s > m_best) { m_best = s; arg_best = t; }
        }
    }

    double dt_prescan = now_ms() - t_prescan0;
    FreeBits fb_chunk = freebits(FBITS_CHUNK), fb_page = freebits(FBITS_PAGE);
    double s_mf = 0, e_mf = 0;   /* mean-field (original) */
    double s_ex = 0, e_ex = 0;   /* exact product reweighting */
    double s_ig = 0, e_ig = 0;   /* ignore pruned blocks */
    double s_ub = 0;             /* certified upper bound on Z */
    uint64_t ck = 0, pruned_pages = 0, pruned_chunks = 0, states = 0;
    float l0max = -1e30f; uint32_t l0arg = 0;

    for (uint32_t p = 0; p < N_PAGES; p++) {
        const Block *b = &pages[p]; float ub = block_ub(b);
        if (ub < m_best - dp) {
            float ms = block_mean(b);
            double wmf = PAGE * exp((double)beta * (double)(ms - m_best));
            double c = fixed_part(p, FBITS_PAGE);
            double wex = exp(fb_page.logA + (double)beta * (c - m_best));
            double wub = PAGE * exp((double)beta * ((double)ub - m_best));
            s_mf += wmf; e_mf += wmf * (double)(-ms);
            s_ex += wex; e_ex += -wex * (c + fb_page.B);
            s_ub += wub;
            pruned_pages++;
            continue;
        }
        for (uint32_t c = 0; c < CPB; c++) {
            uint32_t g = p * CPB + c; const Block *cb = &chunks[g];
            float cub = block_ub(cb);
            if (cub < m_best - dc) {
                float ms = block_mean(cb);
                double wmf = CHUNK * exp((double)beta * (double)(ms - m_best));
                double cf = fixed_part(g, FBITS_CHUNK);
                double wex = exp(fb_chunk.logA + (double)beta * (cf - m_best));
                double wub = CHUNK * exp((double)beta * ((double)cub - m_best));
                s_mf += wmf; e_mf += wmf * (double)(-ms);
                s_ex += wex; e_ex += -wex * (cf + fb_chunk.B);
                s_ub += wub;
                pruned_chunks++;
                continue;
            }
            ck++;
            for (uint32_t i = 0; i < CHUNK; i++) {
                uint32_t t = g * CHUNK + i; float s = exact_score(t);
                if (s > l0max) { l0max = s; l0arg = t; }
                double w = exp((double)beta * (double)(s - m_best));
                s_mf += w; e_mf += w * (double)(-s);
                s_ex += w; e_ex += w * (double)(-s);
                s_ig += w; e_ig += w * (double)(-s);
                s_ub += w;
                states++;
            }
        }
    }
    uint32_t xp_arg = (l0max > m_best) ? l0arg : arg_best;
    double dt_xp = now_ms() - t0;

#define THERMO(S, E, PFX)                                                        \
    double PFX##_F = (beta != 0) ? -m_best - log(S) / (double)beta : NAN;        \
    double PFX##_E = E / S;                                                      \
    double PFX##_S = beta * (PFX##_E - PFX##_F);
    THERMO(s_mf, e_mf, mf)
    THERMO(s_ex, e_ex, ex)
    THERMO(s_ig, e_ig, ig)
#undef THERMO
    (void)ig_S;
    double f_lo = (beta != 0) ? -m_best - log(s_ub) / (double)beta : NAN;

    /* ---------- report ---------- */
    printf("{");
    printf("\"seed\":%llu,", (unsigned long long)seed0);
    printf("\"beta\":%.10g,", (double)beta);
    printf("\"dp\":%.10g,", dp);
    printf("\"dc\":%.10g,", dc);
    printf("\"nq\":%d,", NQ);
    printf("\"D\":%d,", DDIM);
    printf("\"page\":%d,", PAGE);
    printf("\"chunk\":%d,", CHUNK);
    printf("\"topk\":%d,", TOPK);
    printf("\"hmode\":\"%s\",", hmode);
    printf("\"hscale\":%.10g,", (double)hscale);
    printf("\"zerobits\":%d,", zerobits);
    printf("\"verify\":%d,", verify);
    printf("\"Qn\":%.10g,", (double)Qn);
    printf("\"sum_abs_h\":%.12g,", mx64);
    printf("\"exact_arg\":%u,", exact_arg);
    printf("\"exact_E_gs\":%.12g,", -mx64);
    printf("\"F_exact\":%.12g,", f_exact);
    printf("\"E_exact\":%.12g,", e_exact);
    printf("\"S_exact\":%.12g,", s_exact);
    printf("\"bf_arg\":%u,", barg);
    printf("\"bf_E_gs\":%.12g,", (double)(-mx));
    printf("\"bf_F\":"); jnum(bf_F); printf(",");
    printf("\"bf_E\":"); jnum(bf_E); printf(",");
    printf("\"bf_S\":"); jnum(bf_S); printf(",");
    printf("\"xp_arg\":%u,", xp_arg);
    printf("\"xp_E_gs\":%.12g,", (double)(-m_best));
    printf("\"hit_analytic\":%d,", xp_arg == exact_arg);
    printf("\"hit_brute\":%d,", nobrute ? -1 : (xp_arg == barg));
    printf("\"F_mf\":%.12g,", mf_F);
    printf("\"E_mf\":%.12g,", mf_E);
    printf("\"S_mf\":%.12g,", mf_S);
    printf("\"dF_mf\":%.12g,", fabs(mf_F - f_exact));
    printf("\"dE_mf\":%.12g,", fabs(mf_E - e_exact));
    printf("\"dS_mf\":%.12g,", fabs(mf_S - s_exact));
    printf("\"F_exact_rw\":%.12g,", ex_F);
    printf("\"E_exact_rw\":%.12g,", ex_E);
    printf("\"S_exact_rw\":%.12g,", ex_S);
    printf("\"dF_exact_rw\":%.12g,", fabs(ex_F - f_exact));
    printf("\"dE_exact_rw\":%.12g,", fabs(ex_E - e_exact));
    printf("\"dS_exact_rw\":%.12g,", fabs(ex_S - s_exact));
    printf("\"F_ignore\":%.12g,", ig_F);
    printf("\"dF_ignore\":%.12g,", fabs(ig_F - f_exact));
    printf("\"F_lo\":%.12g,", f_lo);
    printf("\"F_hi\":%.12g,", mf_F);
    printf("\"bracket_ok\":%d,", (beta > 0 && f_lo <= f_exact + 1e-6 && f_exact <= mf_F + 1e-6) ? 1 : 0);
    printf("\"Z_mf\":%.12g,", s_mf);
    printf("\"Z_exact_rw\":%.12g,", s_ex);
    printf("\"Z_upper\":%.12g,", s_ub);
    printf("\"Z_brute\":%.12g,", sum_bf);
    printf("\"chunks_open\":%llu,", (unsigned long long)ck);
    printf("\"chunks_pruned\":%llu,", (unsigned long long)pruned_chunks);
    printf("\"pages_pruned\":%llu,", (unsigned long long)pruned_pages);
    printf("\"states_scanned\":%llu,", (unsigned long long)states);
    printf("\"bound_viol\":%ld,", viol);
    printf("\"bound_viol_f64\":%ld,", viol64);
    printf("\"max_viol\":%.12g,", max_viol);
    printf("\"max_box_gap\":%.12g,", max_box_gap);
    printf("\"ball_lt_box\":%ld,", ball_lt_box);
    printf("\"build_ms\":%.3f,", dt_build);
    printf("\"verify_ms\":%.3f,", dt_verify);
    printf("\"brute_ms\":%.3f,", dt_bf);
    printf("\"xp_ms\":%.3f,", dt_xp);
    printf("\"prescan_ms\":%.3f,", dt_prescan);
    printf("\"rss_kb\":%ld", rss_kb());
    if (dumph) {
        printf(",\"h\":[");
        for (int i = 0; i < NQ; i++) printf("%s%.9g", i ? "," : "", (double)h[i]);
        printf("]");
    }
    printf("}\n");
    return 0;
}

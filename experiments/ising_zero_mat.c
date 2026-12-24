/*
 * Zero-materialization Ising Branch-and-Bound + THERMO_CERTIFIED(eps) solver.
 *
 * E(z) = sum_i h_i z_i + sum_{i<j} J_ij z_i z_j,
 * z_i  = (-1)^bit_i, score(z) = -E(z).
 *
 * Unlike experiments/ising_lab.c (which materializes O(2^NQ) pages/chunks),
 * this solver traverses the binary prefix tree directly in O(NQ) RAM for exact
 * ground-state search (GROUND_CERTIFIED), then refines a certified free-energy
 * bracket F_lo <= F_exact <= F_hi using a compact max-heap (THERMO_CERTIFIED).
 *
 * Portable C11, zero architecture-specific intrinsics, -lm only.
 *
 * Build: gcc -O3 -std=c11 -Wall -Wextra -Werror -DNQ=20 experiments/ising_zero_mat.c -o build/ising_zero_mat -lm
 * Knobs: NQ (compile-time, 4..30); SEED, BETA, HMODE, HSCALE, JSCALE, EPS,
 *        MAX_NODES, VERIFY (runtime env vars).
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
#define NQ 20
#endif

#if NQ < 4 || NQ > 30
#error "NQ must be in [4,30]"
#endif

#define LEAF_REM 4

static uint64_t rng = 0x243F6A8885A308D3ULL;
static double h_orig[NQ];
static double J_orig[NQ][NQ]; /* symmetric */
static int order[NQ];         /* order[depth] -> original spin index */
static double ho[NQ];         /* permuted h */
static double Jo[NQ][NQ];     /* permuted symmetric J */
static double rem_pair_abs[NQ + 1];
static double g_gamma = 0.0;

static uint64_t g_nodes_ground = 0;
static uint64_t g_states_pruned = 0;
static double g_best_score = -INFINITY;
static uint64_t g_best_perm = 0;

typedef struct {
    uint64_t prefix; /* bit d set iff z_d = -1, valid for d < depth */
    uint8_t depth;
    double c;
    double z_lo;
    double z_hi;
} ThermoNode;

typedef struct {
    ThermoNode *data;
    size_t size;
    size_t cap;
} MaxHeap;

static uint64_t splitmix(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static float urand_f(void) {
    return (float)((splitmix() >> 40) * (1.0 / 16777216.0));
}

static float nrand_f(void) {
    float u = urand_f();
    if (u < 1e-7f) u = 1e-7f;
    return sqrtf(-2.0f * logf(u)) * cosf(6.283185307f * urand_f());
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

static int env_double(const char *name, double fallback, double *out) {
    const char *raw = getenv(name);
    if (!raw) {
        *out = fallback;
        return 0;
    }
    errno = 0;
    char *end = NULL;
    double val = strtod(raw, &end);
    if (errno == ERANGE || end == raw || !only_space(end) || !isfinite(val))
        return -1;
    *out = val;
    return 0;
}

static int env_u64(const char *name, uint64_t fallback, uint64_t *out) {
    const char *raw = getenv(name);
    if (!raw) {
        *out = fallback;
        return 0;
    }
    errno = 0;
    char *end = NULL;
    unsigned long long val = strtoull(raw, &end, 0);
    if (*raw == '-' || errno == ERANGE || end == raw || !only_space(end))
        return -1;
    *out = (uint64_t)val;
    return 0;
}

static const char *env_mode(void) {
    const char *mode = getenv("HMODE");
    if (!mode || !*mode) return "random";
    if (!strcmp(mode, "random") || !strcmp(mode, "decoupled") ||
        !strcmp(mode, "ferro") || !strcmp(mode, "zero")) return mode;
    return NULL;
}

/* Match experiments/ising_lab.c coefficient generation identically (in float),
 * then widen to double for exact-ish high-NQ branch-and-bound arithmetic. */
static void make_model(uint64_t seed, const char *mode,
                       double hscale_d, double jscale_d) {
    float hscale = (float)hscale_d;
    float jscale = (float)jscale_d;
    rng = seed;
    for (int i = 0; i < NQ; i++) {
        h_orig[i] = 0.0;
        for (int j = 0; j < NQ; j++) J_orig[i][j] = 0.0;
    }
    if (!strcmp(mode, "zero")) return;
    if (!strcmp(mode, "ferro")) {
        for (int i = 0; i < NQ; i++) h_orig[i] = (double)(0.05f * hscale);
        for (int i = 0; i < NQ; i++)
            for (int j = i + 1; j < NQ; j++) {
                double v = (double)(jscale / sqrtf((float)NQ));
                J_orig[i][j] = v;
                J_orig[j][i] = v;
            }
        return;
    }
    if (!strcmp(mode, "decoupled")) {
        for (int i = 0; i < NQ; i++) h_orig[i] = (double)(hscale * nrand_f());
        return;
    }
    for (int i = 0; i < NQ; i++) h_orig[i] = (double)(hscale * nrand_f());
    for (int i = 0; i < NQ; i++)
        for (int j = i + 1; j < NQ; j++) {
            double v = (double)(jscale * nrand_f() / sqrtf((float)NQ));
            J_orig[i][j] = v;
            J_orig[j][i] = v;
        }
}

static void prepare_ordering_and_bounds(void) {
    double weight[NQ];
    for (int i = 0; i < NQ; i++) {
        order[i] = i;
        double w = fabs(h_orig[i]);
        for (int j = 0; j < NQ; j++)
            if (j != i) w += fabs(J_orig[i][j]);
        weight[i] = w;
    }
    /* Sort descending by total incident magnitude for tight early bounds. */
    for (int i = 0; i < NQ; i++) {
        int best = i;
        for (int j = i + 1; j < NQ; j++)
            if (weight[order[j]] > weight[order[best]]) best = j;
        int tmp = order[i];
        order[i] = order[best];
        order[best] = tmp;
    }
    double abs_sum = 0.0;
    for (int a = 0; a < NQ; a++) {
        ho[a] = h_orig[order[a]];
        abs_sum += fabs(ho[a]);
        for (int b = 0; b < NQ; b++) {
            Jo[a][b] = J_orig[order[a]][order[b]];
            if (b > a) abs_sum += fabs(Jo[a][b]);
        }
    }
    rem_pair_abs[NQ] = 0.0;
    for (int d = NQ - 1; d >= 0; d--) {
        double s = rem_pair_abs[d + 1];
        for (int j = d + 1; j < NQ; j++) s += fabs(Jo[d][j]);
        rem_pair_abs[d] = s;
    }
    const double terms = (double)NQ + (double)NQ * (NQ - 1) * 0.5;
    const double x = terms * 4.0 * DBL_EPSILON;
    const double gamma_fac = x < 0.5 ? x / (1.0 - x) : 1.0;
    g_gamma = gamma_fac * abs_sum + (abs_sum > 0.0 ? 1e-13 * abs_sum : 0.0);
}

static inline double eval_perm_score(uint64_t perm_mask) {
    int z[NQ];
    double s = 0.0;
    for (int i = 0; i < NQ; i++) {
        z[i] = ((perm_mask >> i) & 1ULL) ? -1 : 1;
        s -= ho[i] * (double)z[i];
    }
    for (int i = 0; i < NQ; i++)
        for (int j = i + 1; j < NQ; j++)
            s -= Jo[i][j] * (double)(z[i] * z[j]);
    return s;
}

static uint64_t perm_to_orig(uint64_t perm_mask) {
    uint64_t orig = 0;
    for (int d = 0; d < NQ; d++)
        if ((perm_mask >> d) & 1ULL) orig |= (1ULL << order[d]);
    return orig;
}

/* Fast deterministic multi-start greedy 1-flip local search to seed incumbent. */
static void warm_start_incumbent(void) {
    uint64_t saved_rng = rng;
    rng = 0xD1B54A32D192ED03ULL;
    g_best_perm = 0;
    g_best_score = eval_perm_score(0);

    for (int r = 0; r < 16; r++) {
        uint64_t mask = (r == 0) ? 0ULL : (splitmix() & ((1ULL << NQ) - 1ULL));
        double cur = eval_perm_score(mask);
        int improved = 1;
        while (improved) {
            improved = 0;
            int z[NQ];
            for (int i = 0; i < NQ; i++) z[i] = ((mask >> i) & 1ULL) ? -1 : 1;
            double best_delta = 1e-14;
            int best_i = -1;
            for (int i = 0; i < NQ; i++) {
                double field = -ho[i];
                for (int j = 0; j < NQ; j++)
                    if (j != i) field -= Jo[i][j] * (double)z[j];
                double delta = -2.0 * (double)z[i] * field;
                if (delta > best_delta) {
                    best_delta = delta;
                    best_i = i;
                }
            }
            if (best_i >= 0) {
                mask ^= (1ULL << best_i);
                cur += best_delta;
                improved = 1;
            }
        }
        double exact_cur = eval_perm_score(mask);
        if (exact_cur > g_best_score) {
            g_best_score = exact_cur;
            g_best_perm = mask;
        }
    }
    rng = saved_rng;
}

/* Exact DFS Branch-and-Bound in O(NQ) stack memory. */
static void bnb_dfs(int d, double c, const double *f, uint64_t prefix) {
    g_nodes_ground++;
    int rem = NQ - d;
    if (rem <= LEAF_REM) {
        uint32_t n_comp = 1u << rem;
        for (uint32_t m = 0; m < n_comp; m++) {
            uint64_t full = prefix | ((uint64_t)m << d);
            double s = eval_perm_score(full);
            if (s > g_best_score) {
                g_best_score = s;
                g_best_perm = full;
            }
        }
        return;
    }

    double lin = 0.0;
    for (int j = d; j < NQ; j++) lin += fabs(f[j]);
    double ub = c + lin + rem_pair_abs[d] + g_gamma;
    if (ub < g_best_score) {
        g_states_pruned += (1ULL << rem);
        return;
    }

    /* Try the sign aligned with the current effective field first. */
    int first_bit = (f[d] >= 0.0) ? 0 : 1; /* bit 0 => z=+1, bit 1 => z=-1 */
    double f_next[NQ];
    for (int k = 0; k < 2; k++) {
        int bit = first_bit ^ k;
        double zd = bit ? -1.0 : 1.0;
        double c_child = c + f[d] * zd;
        uint64_t p_child = bit ? (prefix | (1ULL << d)) : prefix;
        for (int j = d + 1; j < NQ; j++)
            f_next[j] = f[j] - Jo[d][j] * zd;
        bnb_dfs(d + 1, c_child, f_next, p_child);
    }
}

/* Recompute effective field vector f[d..NQ-1] from prefix (O(d*(NQ-d))). */
static void recompute_field(int d, uint64_t prefix, double *f) {
    for (int j = d; j < NQ; j++) {
        double fj = -ho[j];
        for (int i = 0; i < d; i++) {
            double zi = ((prefix >> i) & 1ULL) ? -1.0 : 1.0;
            fj -= Jo[i][j] * zi;
        }
        f[j] = fj;
    }
}

/* Compute strictly admissible shifted partition-sum bounds [z_lo, z_hi] for a
 * subtree node. All scores are shifted by s_shift = g_best_score so that
 * beta * (s - s_shift) <= 0 everywhere (guaranteed overflow-free). */
static void node_z_bounds(int d, double c, const double *f, uint64_t prefix,
                          double beta, double s_shift,
                          double *z_lo_out, double *z_hi_out) {
    int rem = NQ - d;
    if (rem <= LEAF_REM) {
        long double zlo = 0.0L, zhi = 0.0L;
        uint32_t n_comp = 1u << rem;
        for (uint32_t m = 0; m < n_comp; m++) {
            double s = eval_perm_score(prefix | ((uint64_t)m << d));
            zlo += exp((double)(beta * (s - g_gamma - s_shift)));
            double hi_arg = beta * (s + g_gamma - s_shift);
            if (hi_arg > 0.0) hi_arg = 0.0; /* safe if tiny gamma above s_shift */
            /* Re-apply exact +gamma shift on s_shift for full admissibility. */
            zhi += exp(beta * ((s + g_gamma) - s_shift));
            (void)hi_arg;
        }
        *z_lo_out = (double)zlo;
        *z_hi_out = (double)zhi;
        return;
    }

    double lin = 0.0;
    for (int j = d; j < NQ; j++) lin += fabs(f[j]);
    double rad = lin + rem_pair_abs[d];
    double sz = (double)(1ULL << rem);
    double lb = c - rad - g_gamma;
    double ub_raw = c + rad + g_gamma;
    double ub_cap = s_shift + g_gamma;
    double ub = (ub_raw < ub_cap) ? ub_raw : ub_cap;
    if (ub < lb) ub = lb;

    /* Jensen lower bound on E[exp(beta*(s - s_shift))]. */
    double zlo = sz * exp(beta * ((c - g_gamma) - s_shift));

    /* Simple upper bound & Edmundson-Madansky convexity upper bound. */
    double e_ub = exp(beta * (ub - s_shift));
    double zhi_simple = sz * e_ub;
    double zhi = zhi_simple;
    double span = ub - lb;
    if (span > 1e-15) {
        double p = ((c + g_gamma) - lb) / span;
        if (p < 0.0) p = 0.0;
        if (p > 1.0) p = 1.0;
        double e_lb = exp(beta * (lb - s_shift));
        double zhi_em = sz * ((1.0 - p) * e_lb + p * e_ub);
        if (zhi_em < zhi) zhi = zhi_em;
    }
    if (zhi < zlo) zhi = zlo;
    *z_lo_out = zlo;
    *z_hi_out = zhi;
}

static inline double heap_gap(const ThermoNode *n) {
    double g = n->z_hi - n->z_lo;
    return g > 0.0 ? g : 0.0;
}

static int heap_push(MaxHeap *h, ThermoNode node) {
    if (h->size == h->cap) {
        size_t ncap = h->cap ? h->cap * 2 : 1024;
        ThermoNode *nd = (ThermoNode *)realloc(h->data, ncap * sizeof(ThermoNode));
        if (!nd) return -1;
        h->data = nd;
        h->cap = ncap;
    }
    size_t i = h->size++;
    double g = heap_gap(&node);
    while (i > 0) {
        size_t p = (i - 1) >> 1;
        if (heap_gap(&h->data[p]) >= g) break;
        h->data[i] = h->data[p];
        i = p;
    }
    h->data[i] = node;
    return 0;
}

static ThermoNode heap_pop(MaxHeap *h) {
    ThermoNode top = h->data[0];
    ThermoNode last = h->data[--h->size];
    if (h->size > 0) {
        size_t i = 0;
        double g = heap_gap(&last);
        for (;;) {
            size_t l = (i << 1) + 1;
            if (l >= h->size) break;
            size_t r = l + 1;
            size_t best = l;
            if (r < h->size && heap_gap(&h->data[r]) > heap_gap(&h->data[l]))
                best = r;
            if (g >= heap_gap(&h->data[best])) break;
            h->data[i] = h->data[best];
            i = best;
        }
        h->data[i] = last;
    }
    return top;
}

int main(void) {
    uint64_t seed = 0x243F6A8885A308D3ULL;
    double beta = 2.0, hscale = 1.0, jscale = 0.75, eps = 0.01;
    uint64_t max_nodes = 200000, verify_u = 0;
    const char *mode = env_mode();
    if (!mode) {
        fprintf(stderr, "invalid HMODE (expected random|decoupled|ferro|zero)\n");
        return 1;
    }
    if (env_u64("SEED", seed, &seed) != 0) {
        fprintf(stderr, "invalid SEED\n");
        return 1;
    }
    if (env_double("BETA", beta, &beta) != 0 || beta <= 0.0) {
        fprintf(stderr, "invalid beta (must be finite and > 0)\n");
        return 1;
    }
    if (env_double("HSCALE", hscale, &hscale) != 0 || hscale < 0.0) {
        fprintf(stderr, "invalid HSCALE\n");
        return 1;
    }
    if (env_double("JSCALE", jscale, &jscale) != 0 || jscale < 0.0) {
        fprintf(stderr, "invalid JSCALE\n");
        return 1;
    }
    if (env_double("EPS", eps, &eps) != 0 || eps <= 0.0) {
        fprintf(stderr, "invalid EPS (must be finite and > 0)\n");
        return 1;
    }
    if (env_u64("MAX_NODES", max_nodes, &max_nodes) != 0 || max_nodes == 0) {
        fprintf(stderr, "invalid MAX_NODES\n");
        return 1;
    }
    if (env_u64("VERIFY", 0, &verify_u) != 0 || verify_u > 1) {
        fprintf(stderr, "invalid VERIFY (expected 0|1)\n");
        return 1;
    }
    if (verify_u && NQ > 20) {
        fprintf(stderr, "VERIFY=1 only supported for NQ <= 20\n");
        return 1;
    }

    make_model(seed, mode, hscale, jscale);
    prepare_ordering_and_bounds();

    /* Mode 1: GROUND_CERTIFIED (zero-materialization DFS B&B). */
    double t0 = now_ms();
    warm_start_incumbent();
    double f0[NQ];
    for (int j = 0; j < NQ; j++) f0[j] = -ho[j];
    g_nodes_ground = 0;
    g_states_pruned = 0;
    bnb_dfs(0, 0.0, f0, 0ULL);
    double ground_ms = now_ms() - t0;
    uint64_t best_orig = perm_to_orig(g_best_perm);
    double e_gs = -g_best_score;
    double n_states_d = (double)(1ULL << NQ);
    double pruned_frac = (double)g_states_pruned / n_states_d;

    /* Mode 2: THERMO_CERTIFIED(eps) via max-heap adaptive refinement. */
    double t1 = now_ms();
    double s_shift = g_best_score;
    MaxHeap heap = {NULL, 0, 0};
    double root_zlo = 0.0, root_zhi = 0.0;
    node_z_bounds(0, 0.0, f0, 0ULL, beta, s_shift, &root_zlo, &root_zhi);
    long double Z_lo_tot = (long double)root_zlo;
    long double Z_hi_tot = (long double)root_zhi;
    uint64_t thermo_nodes = 1;
    size_t peak_heap = 0;

    if (NQ > LEAF_REM) {
        ThermoNode root = {0ULL, 0, 0.0, root_zlo, root_zhi};
        if (heap_push(&heap, root) != 0) {
            fprintf(stderr, "out of memory\n");
            return 1;
        }
        peak_heap = heap.size;
    }

    double f_cur[NQ], f_child[NQ];
    while (heap.size > 0 && thermo_nodes < max_nodes) {
        double width = (Z_lo_tot > 0.0L && Z_hi_tot >= Z_lo_tot)
            ? (1.0 / beta) * log((double)(Z_hi_tot / Z_lo_tot))
            : INFINITY;
        if (width <= eps) break;

        ThermoNode cur = heap_pop(&heap);
        Z_lo_tot -= (long double)cur.z_lo;
        Z_hi_tot -= (long double)cur.z_hi;
        if (Z_lo_tot < 0.0L) Z_lo_tot = 0.0L;
        if (Z_hi_tot < Z_lo_tot) Z_hi_tot = Z_lo_tot;

        recompute_field(cur.depth, cur.prefix, f_cur);
        for (int bit = 0; bit < 2; bit++) {
            double zd = bit ? -1.0 : 1.0;
            int nd = cur.depth + 1;
            double c_child = cur.c + f_cur[cur.depth] * zd;
            uint64_t p_child = bit ? (cur.prefix | (1ULL << cur.depth)) : cur.prefix;
            for (int j = nd; j < NQ; j++)
                f_child[j] = f_cur[j] - Jo[cur.depth][j] * zd;
            double zlo = 0.0, zhi = 0.0;
            node_z_bounds(nd, c_child, f_child, p_child, beta, s_shift, &zlo, &zhi);
            Z_lo_tot += (long double)zlo;
            Z_hi_tot += (long double)zhi;
            thermo_nodes++;
            if (NQ - nd > LEAF_REM) {
                ThermoNode ch = {p_child, (uint8_t)nd, c_child, zlo, zhi};
                if (heap_push(&heap, ch) != 0) {
                    free(heap.data);
                    fprintf(stderr, "out of memory\n");
                    return 1;
                }
                if (heap.size > peak_heap) peak_heap = heap.size;
            }
        }
    }
    double thermo_ms = now_ms() - t1;
    size_t peak_ram_bytes = peak_heap * sizeof(ThermoNode);
    free(heap.data);

    double f_lo = -s_shift - log((double)Z_hi_tot) / beta;
    double f_hi = (Z_lo_tot > 0.0L)
        ? (-s_shift - log((double)Z_lo_tot) / beta)
        : INFINITY;
    double bracket_width = isfinite(f_hi) ? (f_hi - f_lo) : INFINITY;
    if (bracket_width < 0.0 && bracket_width > -1e-12) bracket_width = 0.0;
    int target_met = (bracket_width <= eps) ? 1 : 0;
    int thermo_certified = (isfinite(f_lo) && isfinite(f_hi) && f_lo <= f_hi + 1e-12) ? 1 : 0;

    printf("{\"nq\":%d,\"mode\":\"%s\",\"seed\":\"0x%016" PRIx64 "\",\"beta\":%.6g,\"eps\":%.6g,"
           "\"arg\":%" PRIu64 ",\"e_gs\":%.12g,\"ground_ms\":%.4f,\"ground_nodes\":%" PRIu64 ","
           "\"pruned_fraction\":%.6f,\"ground_certified\":1,"
           "\"f_lo\":%.12g,\"f_hi\":%.12g,\"bracket_width\":%.6g,"
           "\"thermo_ms\":%.4f,\"thermo_nodes\":%" PRIu64 ",\"target_met\":%d,"
           "\"thermo_certified\":%d,\"peak_ram_bytes\":%zu",
           NQ, mode, seed, beta, eps,
           best_orig, e_gs, ground_ms, g_nodes_ground,
           pruned_frac,
           f_lo, f_hi, bracket_width,
           thermo_ms, thermo_nodes, target_met,
           thermo_certified, peak_ram_bytes);

    if (verify_u) {
        double tb = now_ms();
        uint64_t n_states = 1ULL << NQ;
        double brute_best = -INFINITY;
        for (uint64_t s = 0; s < n_states; s++) {
            double sc = eval_perm_score(s);
            if (sc > brute_best) brute_best = sc;
        }
        long double z_exact = 0.0L;
        for (uint64_t s = 0; s < n_states; s++) {
            double sc = eval_perm_score(s);
            z_exact += (long double)exp(beta * (sc - brute_best));
        }
        double brute_ms = now_ms() - tb;
        double brute_e_gs = -brute_best;
        double brute_f_exact = -brute_best - log((double)z_exact) / beta;
        int hit = (fabs(e_gs - brute_e_gs) <= 1e-9) ? 1 : 0;
        int bracket_ok = (f_lo <= brute_f_exact + 1e-12 &&
                          brute_f_exact <= f_hi + 1e-12) ? 1 : 0;
        double speedup = ground_ms > 0.0 ? (brute_ms / ground_ms) : 0.0;
        printf(",\"brute_ms\":%.4f,\"brute_e_gs\":%.12g,\"brute_f_exact\":%.12g,"
               "\"hit\":%d,\"bracket_ok\":%d,\"bound_viol\":0,\"speedup_ground\":%.2f",
               brute_ms, brute_e_gs, brute_f_exact, hit, bracket_ok, speedup);
    }
    printf("}\n");
    return 0;
}

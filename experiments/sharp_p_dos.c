/*
 * J-52 / XENO-SHARP-P: Zero-materialization exact density-of-states (DOS)
 * spin-glass solver in portable C11 (-Wall -Wextra -Werror, -lm only).
 *
 * With discrete couplings/fields in {-1.0, -0.5, +0.5, +1.0}, every Ising energy
 *   E(a, b) = 0.5 * s_A^T J_A s_A - h_A^T s_A
 *           + 0.5 * s_B^T J_B s_B - h_B^T s_B
 *           + s_{A,cut}^T J_c s_{B,cut}
 * is an exact multiple of 0.25. Scaling by 4 yields an exact integer grid
 * E_q = 4 * E, making the histogram g(E) lossless (zero FP quantization error).
 *
 * Row-chunked enumeration (CH = 256) never materializes the 2^nA x 2^nB matrix:
 * memory is O(2^nA + E_range). One pass yields Z(beta), F, <E>, S, Cv, and
 * exact ground-state degeneracy Omega_GS = g(E_min) for every beta.
 */
#define _POSIX_C_SOURCE 199309L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e3 + (double)ts.tv_nsec * 1e-6;
}

static uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/* Discrete coupling scaled by 4: in {-4, -2, +2, +4} == 4 * {-1.0, -0.5, +0.5, +1.0}. */
static int32_t rand_coupling_q4(uint64_t *rng) {
    static const int32_t vals[4] = {-4, -2, 2, 4};
    return vals[splitmix64(rng) & 3u];
}

static int parse_env_int(const char *name, int def, int lo, int hi, int *out) {
    const char *s = getenv(name);
    if (!s || !*s) {
        *out = def;
        return 0;
    }
    char *end = NULL;
    long v = strtol(s, &end, 10);
    if (end == s || *end != '\0' || v < lo || v > hi) {
        fprintf(stderr, "invalid %s=%s (expected integer in [%d, %d])\n", name, s, lo, hi);
        return -1;
    }
    *out = (int)v;
    return 0;
}

int main(void) {
    int n_half = 10;
    int d_cut = 4;
    int seed_i = 0;
    int verify = 0;
    if (parse_env_int("NHALF", 10, 6, 15, &n_half) != 0) return 2;
    if (parse_env_int("D_CUT", 4, 1, 6, &d_cut) != 0) return 2;
    if (parse_env_int("SEED", 0, 0, 2147483647, &seed_i) != 0) return 2;
    if (parse_env_int("VERIFY", 0, 0, 1, &verify) != 0) return 2;
    if (d_cut > n_half) {
        fprintf(stderr, "invalid D_CUT=%d (> NHALF=%d)\n", d_cut, n_half);
        return 2;
    }

    const int N = 2 * n_half;
    const size_t NA = (size_t)1u << n_half;
    const size_t NB = NA;
    const size_t NC = (size_t)1u << d_cut;
    const uint64_t total_expected = (uint64_t)NA * (uint64_t)NB;

    uint64_t rng = 0x51A8F0D123456789ULL ^ ((uint64_t)seed_i * 0x9E3779B97F4A7C15ULL);

    /* Scaled-by-4 symmetric couplings (zero diagonal) and local fields. */
    int32_t JA[16][16] = {{0}};
    int32_t JB[16][16] = {{0}};
    int32_t Jc[6][6] = {{0}};
    int32_t hA[16] = {0};
    int32_t hB[16] = {0};

    for (int i = 0; i < n_half; i++) {
        for (int j = i + 1; j < n_half; j++) {
            int32_t v = rand_coupling_q4(&rng);
            JA[i][j] = JA[j][i] = v;
        }
    }
    for (int i = 0; i < n_half; i++) {
        for (int j = i + 1; j < n_half; j++) {
            int32_t v = rand_coupling_q4(&rng);
            JB[i][j] = JB[j][i] = v;
        }
    }
    for (int i = 0; i < d_cut; i++) {
        for (int j = 0; j < d_cut; j++) {
            Jc[i][j] = rand_coupling_q4(&rng);
        }
    }
    for (int i = 0; i < n_half; i++) hA[i] = rand_coupling_q4(&rng);
    for (int i = 0; i < n_half; i++) hB[i] = rand_coupling_q4(&rng);

    int32_t *EA = (int32_t *)malloc(NA * sizeof(int32_t));
    int32_t *EB = (int32_t *)malloc(NB * sizeof(int32_t));
    uint8_t *bia = (uint8_t *)malloc(NA * sizeof(uint8_t));
    uint8_t *bib = (uint8_t *)malloc(NB * sizeof(uint8_t));
    int32_t *ctab = (int32_t *)malloc(NC * NC * sizeof(int32_t));
    if (!EA || !EB || !bia || !bib || !ctab) {
        fprintf(stderr, "allocation failed\n");
        free(EA); free(EB); free(bia); free(bib); free(ctab);
        return 1;
    }

    int32_t ea_min = 0, ea_max = 0, eb_min = 0, eb_max = 0;
    for (size_t a = 0; a < NA; a++) {
        int32_t s[16];
        for (int i = 0; i < n_half; i++) s[i] = ((a >> i) & 1u) ? 1 : -1;
        int32_t e = 0;
        for (int i = 0; i < n_half; i++) {
            for (int j = i + 1; j < n_half; j++) e += JA[i][j] * s[i] * s[j];
            e -= hA[i] * s[i];
        }
        EA[a] = e;
        if (a == 0 || e < ea_min) ea_min = e;
        if (a == 0 || e > ea_max) ea_max = e;
        bia[a] = (uint8_t)(a >> (n_half - d_cut));
    }
    for (size_t b = 0; b < NB; b++) {
        int32_t s[16];
        for (int i = 0; i < n_half; i++) s[i] = ((b >> i) & 1u) ? 1 : -1;
        int32_t e = 0;
        for (int i = 0; i < n_half; i++) {
            for (int j = i + 1; j < n_half; j++) e += JB[i][j] * s[i] * s[j];
            e -= hB[i] * s[i];
        }
        EB[b] = e;
        if (b == 0 || e < eb_min) eb_min = e;
        if (b == 0 || e > eb_max) eb_max = e;
        bib[b] = (uint8_t)(b & (NC - 1u));
    }

    int32_t c_min = 0, c_max = 0;
    for (size_t ba = 0; ba < NC; ba++) {
        int32_t sa[6];
        for (int i = 0; i < d_cut; i++) sa[i] = ((ba >> i) & 1u) ? 1 : -1;
        for (size_t bb = 0; bb < NC; bb++) {
            int32_t sb[6];
            for (int j = 0; j < d_cut; j++) sb[j] = ((bb >> j) & 1u) ? 1 : -1;
            int32_t e = 0;
            for (int i = 0; i < d_cut; i++)
                for (int j = 0; j < d_cut; j++) e += Jc[i][j] * sa[i] * sb[j];
            ctab[ba * NC + bb] = e;
            if ((ba == 0 && bb == 0) || e < c_min) c_min = e;
            if ((ba == 0 && bb == 0) || e > c_max) c_max = e;
        }
    }

    const int64_t g_lo = (int64_t)ea_min + (int64_t)eb_min + (int64_t)c_min;
    const int64_t g_hi = (int64_t)ea_max + (int64_t)eb_max + (int64_t)c_max;
    const size_t n_bins = (size_t)(g_hi - g_lo + 1);
    uint64_t *hist = (uint64_t *)calloc(n_bins, sizeof(uint64_t));
    if (!hist) {
        fprintf(stderr, "histogram allocation failed (%zu bins)\n", n_bins);
        free(EA); free(EB); free(bia); free(bib); free(ctab);
        return 1;
    }

    /* Zero-materialization row-chunked enumeration: never allocates NA x NB. */
    const size_t CH = 256;
    double t0 = now_ms();
    for (size_t a0 = 0; a0 < NA; a0 += CH) {
        size_t a1 = a0 + CH;
        if (a1 > NA) a1 = NA;
        for (size_t a = a0; a < a1; a++) {
            const int64_t ea_off = (int64_t)EA[a] - g_lo;
            const int32_t *crow = ctab + (size_t)bia[a] * NC;
            for (size_t b = 0; b < NB; b++) {
                int64_t idx = ea_off + (int64_t)EB[b] + (int64_t)crow[bib[b]];
                hist[idx]++;
            }
        }
    }
    double enum_ms = now_ms() - t0;

    uint64_t total_states = 0;
    size_t distinct = 0;
    size_t min_idx = n_bins;
    for (size_t i = 0; i < n_bins; i++) {
        if (hist[i] > 0) {
            total_states += hist[i];
            distinct++;
            if (min_idx == n_bins) min_idx = i;
        }
    }
    if (total_states != total_expected || min_idx == n_bins) {
        fprintf(stderr, "state count mismatch: %llu vs %llu\n",
                (unsigned long long)total_states, (unsigned long long)total_expected);
        free(hist); free(EA); free(EB); free(bia); free(bib); free(ctab);
        return 1;
    }

    const double E_min = (double)(g_lo + (int64_t)min_idx) * 0.25;
    const uint64_t omega_gs = hist[min_idx];
    const double S_residual = log((double)omega_gs);

    static const double betas[7] = {0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0};
    double lnZ[7], F_val[7], meanE[7], S_val[7], Cv_val[7];
    double beta_star = betas[0], cv_max = -1.0;
    int thermo_ok = 1;
    double S_beta0_err = 0.0;
    const double S_expected_0 = (double)N * log(2.0);
    double z_shift_b4 = 0.0;

    for (int bi = 0; bi < 7; bi++) {
        double beta = betas[bi];
        double z = 0.0, ze = 0.0, ze2 = 0.0;
        for (size_t i = min_idx; i < n_bins; i++) {
            if (hist[i] == 0) continue;
            double E = (double)(g_lo + (int64_t)i) * 0.25;
            double w = (double)hist[i] * exp(-beta * (E - E_min));
            z += w;
            ze += w * E;
            ze2 += w * E * E;
        }
        if (bi == 5) z_shift_b4 = z; /* beta = 4.0 */
        double lnz = log(z) - beta * E_min;
        double mE = ze / z;
        double mE2 = ze2 / z;
        double varE = mE2 - mE * mE;
        if (varE < 0.0 && varE > -1e-12) varE = 0.0;
        double S = lnz + beta * mE;
        double Cv = beta * beta * varE;
        double F = (beta > 0.0) ? (-lnz / beta) : 0.0;

        lnZ[bi] = lnz;
        F_val[bi] = F;
        meanE[bi] = mE;
        S_val[bi] = S;
        Cv_val[bi] = Cv;

        if (beta == 0.0) S_beta0_err = fabs(S - S_expected_0);
        if (beta > 0.0 && F > E_min + 1e-12) thermo_ok = 0;
        if (S < -1e-9) thermo_ok = 0;
        if (Cv > cv_max) { cv_max = Cv; beta_star = beta; }
    }
    if (S_beta0_err >= 1e-12) thermo_ok = 0;

    double z_rel_diff = 0.0;
    int verified = 0;
    if (verify) {
        /* Independent direct-sum cross-check at beta = 4.0 (shifted by E_min to prevent overflow). */
        const double beta = 4.0;
        double z_direct = 0.0;
        for (size_t a = 0; a < NA; a++) {
            const int32_t ea = EA[a];
            const int32_t *crow = ctab + (size_t)bia[a] * NC;
            for (size_t b = 0; b < NB; b++) {
                double E = (double)((int64_t)ea + (int64_t)EB[b] + (int64_t)crow[bib[b]]) * 0.25;
                z_direct += exp(-beta * (E - E_min));
            }
        }
        z_rel_diff = fabs(z_shift_b4 - z_direct) / (fabs(z_direct) > 0.0 ? fabs(z_direct) : 1.0);
        verified = (z_rel_diff < 1e-12 && thermo_ok == 1) ? 1 : 0;
        if (!verified) {
            fprintf(stderr, "VERIFY FAILED: z_rel_diff=%.3e thermo_ok=%d S_beta0_err=%.3e\n",
                    z_rel_diff, thermo_ok, S_beta0_err);
            free(hist); free(EA); free(EB); free(bia); free(bib); free(ctab);
            return 1;
        }
    }

    printf("{\"n_qubits\":%d,\"n_half\":%d,\"d_cut\":%d,\"seed\":%d,"
           "\"distinct_energies\":%zu,\"total_states\":%llu,"
           "\"E_min\":%.6f,\"omega_gs\":%llu,\"S_residual\":%.9f,"
           "\"S_beta0_err\":%.3e,\"z_rel_diff\":%.3e,\"beta_star\":%.2f,"
           "\"thermo_ok\":%d,\"verified\":%d,\"enum_ms\":%.3f,\"betas\":[",
           N, n_half, d_cut, seed_i,
           distinct, (unsigned long long)total_states,
           E_min, (unsigned long long)omega_gs, S_residual,
           S_beta0_err, z_rel_diff, beta_star,
           thermo_ok, verified, enum_ms);
    for (int bi = 0; bi < 7; bi++) {
        printf("%s{\"beta\":%.2f,\"lnZ\":%.9f,\"F\":%.9f,\"meanE\":%.9f,\"S\":%.9f,\"Cv\":%.9f}",
               bi == 0 ? "" : ",",
               betas[bi], lnZ[bi], F_val[bi], meanE[bi], S_val[bi], Cv_val[bi]);
    }
    printf("]}\n");

    free(hist); free(EA); free(EB); free(bia); free(bib); free(ctab);
    return thermo_ok ? 0 : 1;
}

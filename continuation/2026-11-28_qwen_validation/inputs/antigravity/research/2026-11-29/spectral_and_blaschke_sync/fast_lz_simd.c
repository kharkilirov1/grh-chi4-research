/*
 * fast_lz_simd.c — High-throughput OpenMP + SIMD folded Lewis–Zagier cotangent
 * generator for the exact L^2(0,1) Gram pairings of V_N = span{G_{j/N} : 1 <= j <= N}
 * and right-hand side pairings <G_{j/N}, H_{12}> up to k = 13 (N = 24,576).
 *
 * Mathematical basis ([proved], Lewis–Zagier 2019, §3):
 * For coprime p > q >= 1,
 *   <G_{q/N}, G_{p/N}>_{L^2(0,1)} = (1 / N) * (pi / 4) * (h(p, q) + h(q, p)),
 * where h(p, q) = tilde_h(p mod 4q, q) + chi_4(q) * S_int(p), S_int(2) = 1,
 * S_int(0) = 0, S_int(odd) = 1/2, and tilde_h(a, b) is folded from 2b terms
 * down to b/2 terms via cot(pi*(2b - k)/(4b)) = tan(pi*k/(4b)).
 *
 * Build (MinGW-w64 / GCC):
 *   gcc -O3 -march=native -fopenmp fast_lz_simd.c -o fast_lz_simd.exe -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint32_t gcd32(uint32_t a, uint32_t b) {
    while (b) {
        uint32_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline double S_int(uint32_t n) {
    uint32_t r = n & 3U;
    if (r == 0U) return 0.0;
    if (r == 2U) return 1.0;
    return 0.5;
}

static inline double psi_fast(double x) {
    static const double B2n[8] = {
         1.0 / 6.0, -1.0 / 30.0,  1.0 / 42.0, -1.0 / 30.0,
         5.0 / 66.0, -691.0 / 2730.0, 7.0 / 6.0, -3617.0 / 510.0
    };
    double acc = 0.0;
    while (x < 12.0) { acc -= 1.0 / x; x += 1.0; }
    double inv = 1.0 / x, inv2 = inv * inv, p = inv2;
    double asymp = log(x) - 0.5 * inv;
    for (int m = 0; m < 8; m++) {
        asymp -= (B2n[m] / (double)(2 * (m + 1))) * p;
        p *= inv2;
    }
    return acc + asymp;
}

static int merge_unique64(const int64_t *a, int na, const int64_t *b, int nb, int64_t *out) {
    int i = 0, j = 0, k = 0;
    while (i < na && j < nb) {
        int64_t v = (a[i] < b[j]) ? a[i++] : ((b[j] < a[i]) ? b[j++] : (j++, a[i++]));
        if (k == 0 || out[k - 1] != v) out[k++] = v;
    }
    while (i < na) { int64_t v = a[i++]; if (k == 0 || out[k - 1] != v) out[k++] = v; }
    while (j < nb) { int64_t v = b[j++]; if (k == 0 || out[k - 1] != v) out[k++] = v; }
    return k;
}

static double pair_G_H12_coprime(int64_t j_red, int64_t N_red) {
    int64_t p = N_red, q = j_red, T = 12 * q, end_val = p * (1 + T);
    int max_a = (int)(T / 2) + 4, max_b = (int)(4 * p) + 10;
    int64_t *arr_a = (int64_t *)malloc(sizeof(int64_t) * max_a);
    int64_t *arr_b = (int64_t *)malloc(sizeof(int64_t) * max_b);
    int64_t *pts   = (int64_t *)malloc(sizeof(int64_t) * (max_a + max_b));
    int na = 0;
    arr_a[na++] = p;
    for (int64_t m = 3; m < 1 + T; m += 2) arr_a[na++] = m * p;
    arr_a[na++] = end_val;
    int nb = 0;
    for (int64_t k = (p / q) + 1; k <= end_val / q; k++) {
        int64_t r = k % 6;
        if (r == 1 || r == 5) {
            int64_t val = k * q;
            if (val > p && val < end_val) arr_b[nb++] = val;
        }
    }
    int npts = merge_unique64(arr_a, na, arr_b, nb, pts);
    double inv_pT = 1.0 / (double)(p * T), total = 0.0;
    int cur_sgn = 0;
    int64_t run_start = 0;
    for (int i = 0; i < npts - 1; i++) {
        int64_t a_num = pts[i], b_num = pts[i + 1], mid = a_num + b_num;
        int64_t s1 = (mid / (2 * p)) & 3;
        int sgn = 0;
        if (s1 == 1 || s1 == 2) {
            int64_t t_mod = (mid / (2 * q)) % 12;
            if (t_mod >= 1 && t_mod <= 4) sgn = 1;
            else if (t_mod >= 7 && t_mod <= 10) sgn = -1;
        }
        if (sgn != cur_sgn) {
            if (cur_sgn != 0) {
                double term = psi_fast((double)a_num * inv_pT) - psi_fast((double)run_start * inv_pT);
                total += (cur_sgn == 1) ? term : -term;
            }
            cur_sgn = sgn;
            run_start = a_num;
        }
    }
    if (cur_sgn != 0) {
        double term = psi_fast((double)pts[npts - 1] * inv_pT) - psi_fast((double)run_start * inv_pT);
        total += (cur_sgn == 1) ? term : -term;
    }
    free(arr_a); free(arr_b); free(pts);
    return ((double)j_red / (double)N_red) * (total / (double)T);
}

static inline size_t tri_idx(uint32_t b, uint32_t a) {
    return ((size_t)(b - 1) * (size_t)(b - 2)) / 2 + (size_t)(a - 1);
}

#define TILE 32

int main(int argc, char **argv) {
    int max_k = 13;
    const char *out_bin = NULL;
    if (argc > 1) max_k = atoi(argv[1]);
    if (argc > 2) out_bin = argv[2];
    uint32_t max_N = 3U << max_k;

    double pi = 4.0 * atan(1.0);
    double t0 = omp_get_wtime();

    size_t tri_len = ((size_t)max_N * (size_t)(max_N - 1)) / 2;
    double *H_tilde = (double *)calloc(tri_len, sizeof(double));
    double *Sigma0  = (double *)calloc(max_N + 1, sizeof(double));
    if (!H_tilde || !Sigma0) {
        fprintf(stderr, "Allocation failed for tri_len=%zu\n", tri_len);
        return 1;
    }

    printf("Computing SIMD-tiled tilde_h(a, b) up to N=%u across %d threads...\n",
           max_N, omp_get_max_threads());
    fflush(stdout);

    #pragma omp parallel
    {
        uint32_t half_max = (max_N >> 1) + 4;
        double *w_even   = (double *)malloc(sizeof(double) * half_max);
        double *w_odd    = (double *)malloc(sizeof(double) * half_max);
        uint32_t *a_ev   = (uint32_t *)malloc(sizeof(uint32_t) * max_N);
        uint32_t *a_od   = (uint32_t *)malloc(sizeof(uint32_t) * max_N);

        #pragma omp for schedule(dynamic, 8)
        for (int b_i = 2; b_i <= (int)max_N; b_i++) {
            uint32_t b = (uint32_t)b_i;
            uint32_t hb = b >> 1;
            double scale_ang = pi / (4.0 * (double)b);
            double sig = 0.0;
            double base_odd = 0.0;
            for (uint32_t m = 0; m < hb; m++) {
                uint32_t k1 = 2 * m + 1;
                uint32_t k2 = 2 * b - k1;
                double t = tan(scale_ang * (double)k1);
                double wm1 = (((k1 & 3U) == 1U) ? 1.0 : -1.0) / t;
                double wm2 = (((k2 & 3U) == 1U) ? 1.0 : -1.0) * t;
                w_even[m] = wm1 + wm2;
                w_odd[m]  = wm1 - wm2;
                sig += wm1 + wm2;
                base_odd += wm2;
            }
            Sigma0[b] = sig;

            int nev = 0, nod = 0;
            for (uint32_t a = 1; a < b; a++) {
                if (gcd32(a, b) != 1U) continue;
                if ((a & 1U) == 0U) a_ev[nev++] = a;
                else                a_od[nod++] = a;
            }

            uint32_t B4 = 4 * b;
            uint32_t two_b = 2 * b;
            size_t row_base = ((size_t)(b - 1) * (size_t)(b - 2)) / 2;

            int idx_ev = 0;
            for (; idx_ev + TILE <= nev; idx_ev += TILE) {
                uint32_t rem[TILE] __attribute__((aligned(32)));
                uint32_t two_a[TILE] __attribute__((aligned(32)));
                double acc[TILE] __attribute__((aligned(32)));
                for (int t = 0; t < TILE; t++) {
                    uint32_t av = a_ev[idx_ev + t];
                    rem[t] = av;
                    two_a[t] = 2U * av;
                    acc[t] = 0.0;
                }
                for (uint32_t m = 0; m < hb; m++) {
                    double wm = w_even[m];
                    #pragma omp simd
                    for (int t = 0; t < TILE; t++) {
                        acc[t] += ((uint32_t)(rem[t] - b) < two_b) ? wm : 0.0;
                        uint32_t nr = rem[t] + two_a[t];
                        rem[t] = (nr >= B4) ? (nr - B4) : nr;
                    }
                }
                for (int t = 0; t < TILE; t++) {
                    H_tilde[row_base + (a_ev[idx_ev + t] - 1)] = acc[t];
                }
            }
            for (; idx_ev < nev; idx_ev++) {
                uint32_t av = a_ev[idx_ev], rem = av, two_a = 2U * av;
                double acc = 0.0;
                for (uint32_t m = 0; m < hb; m++) {
                    if ((uint32_t)(rem - b) < two_b) acc += w_even[m];
                    rem += two_a;
                    if (rem >= B4) rem -= B4;
                }
                H_tilde[row_base + (av - 1)] = acc;
            }

            int idx_od = 0;
            for (; idx_od + TILE <= nod; idx_od += TILE) {
                uint32_t rem[TILE] __attribute__((aligned(32)));
                uint32_t two_a[TILE] __attribute__((aligned(32)));
                double acc[TILE] __attribute__((aligned(32)));
                for (int t = 0; t < TILE; t++) {
                    uint32_t av = a_od[idx_od + t];
                    rem[t] = av;
                    two_a[t] = 2U * av;
                    acc[t] = base_odd;
                }
                for (uint32_t m = 0; m < hb; m++) {
                    double wm = w_odd[m];
                    #pragma omp simd
                    for (int t = 0; t < TILE; t++) {
                        acc[t] += ((uint32_t)(rem[t] - b) < two_b) ? wm : 0.0;
                        uint32_t nr = rem[t] + two_a[t];
                        rem[t] = (nr >= B4) ? (nr - B4) : nr;
                    }
                }
                for (int t = 0; t < TILE; t++) {
                    H_tilde[row_base + (a_od[idx_od + t] - 1)] = acc[t];
                }
            }
            for (; idx_od < nod; idx_od++) {
                uint32_t av = a_od[idx_od], rem = av, two_a = 2U * av;
                double acc = base_odd;
                for (uint32_t m = 0; m < hb; m++) {
                    if ((uint32_t)(rem - b) < two_b) acc += w_odd[m];
                    rem += two_a;
                    if (rem >= B4) rem -= B4;
                }
                H_tilde[row_base + (av - 1)] = acc;
            }
        }
        free(w_even); free(w_odd); free(a_ev); free(a_od);
    }

    double t_mid = omp_get_wtime();
    printf("tilde_h table computed in %.2fs. Converting to Psi(p, q)...\n", t_mid - t0);
    fflush(stdout);

    for (uint32_t p = max_N; p >= 2; p--) {
        double chi4_p = (p & 1U) ? (((p & 3U) == 1U) ? 1.0 : -1.0) : 0.0;
        #pragma omp parallel for if(p > 256)
        for (int q_i = 1; q_i < (int)p; q_i++) {
            uint32_t q = (uint32_t)q_i;
            if (gcd32(p, q) != 1U) continue;
            double h_qp = H_tilde[tri_idx(p, q)] + chi4_p * S_int(q);
            double h_pq;
            if (q == 1U) {
                h_pq = S_int(p);
            } else {
                uint32_t r = p % (4U * q);
                uint32_t r1 = (r <= 2U * q) ? r : (4U * q - r);
                double th_pq = (r1 < q) ? H_tilde[tri_idx(q, r1)] : (Sigma0[q] - H_tilde[tri_idx(q, 2U * q - r1)]);
                double chi4_q = (q & 1U) ? (((q & 3U) == 1U) ? 1.0 : -1.0) : 0.0;
                h_pq = th_pq + chi4_q * S_int(p);
            }
            H_tilde[tri_idx(p, q)] = (pi / 4.0) * (h_pq + h_qp);
        }
    }

    double t1 = omp_get_wtime();
    printf("Coprime Gram table Psi(p, q) up to N=%u built in %.2fs!\n", max_N, t1 - t0);
    fflush(stdout);

    if (out_bin) {
        FILE *fp = fopen(out_bin, "wb");
        if (!fp) { perror("fopen"); return 1; }
        fwrite(&max_k, sizeof(int), 1, fp);
        fwrite(&max_N, sizeof(uint32_t), 1, fp);
        fwrite(H_tilde, sizeof(double), tri_len, fp);
        for (int k = 0; k <= max_k; k++) {
            uint32_t N = 3U << k;
            double *vH = (double *)malloc(sizeof(double) * N);
            #pragma omp parallel for schedule(dynamic, 16)
            for (int j = 1; j <= (int)N; j++) {
                uint32_t g = gcd32((uint32_t)j, N);
                vH[j - 1] = pair_G_H12_coprime(j / g, N / g);
            }
            fwrite(vH, sizeof(double), N, fp);
            free(vH);
        }
        fclose(fp);
        printf("Saved binary data to %s (%.2fs total).\n", out_bin, omp_get_wtime() - t0);
    }

    free(H_tilde);
    free(Sigma0);
    return 0;
}

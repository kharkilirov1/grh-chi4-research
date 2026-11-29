/*
 * Extended Gram / Cholesky solver for the Lewis-Zagier / chi12 candidate
 * (N_k = 3 * 2^k, 80-bit extended precision with interval run-merging).
 *
 * Compile (MinGW-w64 / Strawberry C):
 *   gcc -O3 -fopenmp -D__USE_MINGW_ANSI_STDIO=1 chi12_extended.c -o chi12_extended.exe -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>

typedef long double lfloat;

static inline int64_t gcd64(int64_t a, int64_t b) {
    while (b) {
        int64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static inline lfloat psi_ld(lfloat x) {
    static const lfloat B2n[10] = {
         1.0L / 6.0L,
        -1.0L / 30.0L,
         1.0L / 42.0L,
        -1.0L / 30.0L,
         5.0L / 66.0L,
        -691.0L / 2730.0L,
         7.0L / 6.0L,
        -3617.0L / 510.0L,
         43867.0L / 798.0L,
        -174611.0L / 330.0L
    };
    lfloat acc = 0.0L;
    while (x < 14.0L) {
        acc -= 1.0L / x;
        x += 1.0L;
    }
    lfloat inv = 1.0L / x;
    lfloat inv2 = inv * inv;
    lfloat p = inv2;
    lfloat asymp = logl(x) - 0.5L * inv;
    for (int m = 0; m < 10; m++) {
        asymp -= (B2n[m] / (lfloat)(2 * (m + 1))) * p;
        p *= inv2;
    }
    return acc + asymp;
}

static int merge_unique(const int64_t *a, int na, const int64_t *b, int nb, int64_t *out) {
    int i = 0, j = 0, k = 0;
    while (i < na && j < nb) {
        int64_t v;
        if (a[i] < b[j]) v = a[i++];
        else if (b[j] < a[i]) v = b[j++];
        else { v = a[i++]; j++; }
        if (k == 0 || out[k - 1] != v) out[k++] = v;
    }
    while (i < na) {
        int64_t v = a[i++];
        if (k == 0 || out[k - 1] != v) out[k++] = v;
    }
    while (j < nb) {
        int64_t v = b[j++];
        if (k == 0 || out[k - 1] != v) out[k++] = v;
    }
    return k;
}

static lfloat phi_coprime(int64_t p, int64_t q, int64_t *arr_a, int64_t *arr_b, int64_t *pts) {
    int64_t T = 4 * q;
    int64_t end_val = p * (1 + T);

    int na = 0;
    arr_a[na++] = p;
    for (int64_t m = 3; m < 1 + T; m += 2) arr_a[na++] = m * p;
    arr_a[na++] = end_val;

    int nb = 0;
    int64_t k_start = (p / q) + 1;
    if ((k_start & 1) == 0) k_start++;
    int64_t k_end = end_val / q;
    for (int64_t k = k_start; k <= k_end; k += 2) {
        int64_t val = k * q;
        if (val > p && val < end_val) arr_b[nb++] = val;
    }

    int npts = merge_unique(arr_a, na, arr_b, nb, pts);
    lfloat inv_pT = 1.0L / (lfloat)(p * T);
    lfloat total = 0.0L;
    int in_run = 0;
    int64_t run_start = 0;
    for (int i = 0; i < npts - 1; i++) {
        int64_t a_num = pts[i];
        int64_t b_num = pts[i + 1];
        int64_t mid = a_num + b_num;
        int64_t s1 = (mid / (2 * p)) & 3;
        int active = 0;
        if (s1 == 1 || s1 == 2) {
            int64_t s2 = (mid / (2 * q)) & 3;
            if (s2 == 1 || s2 == 2) active = 1;
        }
        if (active && !in_run) {
            in_run = 1;
            run_start = a_num;
        } else if (!active && in_run) {
            total += psi_ld((lfloat)a_num * inv_pT) - psi_ld((lfloat)run_start * inv_pT);
            in_run = 0;
        }
    }
    if (in_run) {
        total += psi_ld((lfloat)pts[npts - 1] * inv_pT) - psi_ld((lfloat)run_start * inv_pT);
    }
    return total / (lfloat)T;
}

static lfloat pair_G_H12_coprime(int64_t j_red, int64_t N_red) {
    int64_t p = N_red;
    int64_t q = j_red;
    int64_t T = 12 * q;
    int64_t end_val = p * (1 + T);
    int max_a = (int)(T / 2) + 3;
    int max_b = (int)(4 * p) + 8;
    int64_t *arr_a = (int64_t *)malloc(sizeof(int64_t) * max_a);
    int64_t *arr_b = (int64_t *)malloc(sizeof(int64_t) * max_b);
    int64_t *pts   = (int64_t *)malloc(sizeof(int64_t) * (max_a + max_b));

    int na = 0;
    arr_a[na++] = p;
    for (int64_t m = 3; m < 1 + T; m += 2) arr_a[na++] = m * p;
    arr_a[na++] = end_val;

    int nb = 0;
    int64_t k_min = (p / q) + 1;
    int64_t k_max = end_val / q;
    for (int64_t k = k_min; k <= k_max; k++) {
        int64_t r = k % 6;
        if (r == 1 || r == 5) {
            int64_t val = k * q;
            if (val > p && val < end_val) arr_b[nb++] = val;
        }
    }

    int npts = merge_unique(arr_a, na, arr_b, nb, pts);
    lfloat inv_pT = 1.0L / (lfloat)(p * T);
    lfloat total = 0.0L;
    int cur_sgn = 0;
    int64_t run_start = 0;
    for (int i = 0; i < npts - 1; i++) {
        int64_t a_num = pts[i];
        int64_t b_num = pts[i + 1];
        int64_t mid = a_num + b_num;
        int64_t s1 = (mid / (2 * p)) & 3;
        int sgn = 0;
        if (s1 == 1 || s1 == 2) {
            int64_t t_mod = (mid / (2 * q)) % 12;
            if (t_mod >= 1 && t_mod <= 4) sgn = 1;
            else if (t_mod >= 7 && t_mod <= 10) sgn = -1;
        }
        if (sgn != cur_sgn) {
            if (cur_sgn != 0) {
                lfloat term = psi_ld((lfloat)a_num * inv_pT) - psi_ld((lfloat)run_start * inv_pT);
                total += (cur_sgn == 1) ? term : -term;
            }
            cur_sgn = sgn;
            run_start = a_num;
        }
    }
    if (cur_sgn != 0) {
        lfloat term = psi_ld((lfloat)pts[npts - 1] * inv_pT) - psi_ld((lfloat)run_start * inv_pT);
        total += (cur_sgn == 1) ? term : -term;
    }

    free(arr_a); free(arr_b); free(pts);
    return ((lfloat)j_red / (lfloat)N_red) * (total / (lfloat)T);
}

int main(int argc, char **argv) {
    int max_k = 7;
    if (argc > 1) max_k = atoi(argv[1]);
    int max_N = 3 << max_k;

    lfloat pi_ld = 4.0L * atanl(1.0L);
    lfloat sqrt3_ld = sqrtl(3.0L);
    lfloat norm1_sq = 1.0L;
    lfloat normH12_sq = pi_ld / (2.0L * sqrt3_ld);
    lfloat inner_1_H12 = logl(2.0L + sqrt3_ld) / sqrt3_ld;

    size_t tab_sz = (size_t)(max_N + 1) * (size_t)(max_N + 1);
    lfloat *phi_tab = (lfloat *)calloc(tab_sz, sizeof(lfloat));
    lfloat *h12_tab = (lfloat *)calloc(tab_sz, sizeof(lfloat));

    #pragma omp parallel
    {
        int64_t *arr_a = (int64_t *)malloc(sizeof(int64_t) * (2 * max_N + 8));
        int64_t *arr_b = (int64_t *)malloc(sizeof(int64_t) * (2 * max_N + 8));
        int64_t *pts   = (int64_t *)malloc(sizeof(int64_t) * (4 * max_N + 16));

        #pragma omp for schedule(dynamic, 8)
        for (int p = 1; p <= max_N; p++) {
            for (int q = 1; q <= p; q++) {
                if (gcd64(p, q) == 1) {
                    phi_tab[(size_t)p * (max_N + 1) + q] = phi_coprime(p, q, arr_a, arr_b, pts);
                }
            }
        }
        free(arr_a); free(arr_b); free(pts);
    }

    #pragma omp parallel for schedule(dynamic, 4)
    for (int k = 0; k <= max_k; k++) {
        int N = 3 << k;
        for (int j = 1; j <= N; j++) {
            int g = (int)gcd64(j, N);
            int jr = j / g, Nr = N / g;
            if (k == 0 || (j & 1) == 1) {
                h12_tab[(size_t)Nr * (max_N + 1) + jr] = pair_G_H12_coprime(jr, Nr);
            }
        }
    }

    lfloat delta_arr[20], eps_arr[20], eta_arr[20];
    int N_arr[20];

    for (int k = 0; k <= max_k; k++) {
        int N = 3 << k;
        N_arr[k] = N;
        lfloat *L = (lfloat *)calloc((size_t)N * (size_t)N, sizeof(lfloat));
        lfloat *v1 = (lfloat *)malloc(sizeof(lfloat) * N);
        lfloat *vH = (lfloat *)malloc(sizeof(lfloat) * N);

        for (int j = 1; j <= N; j++) {
            v1[j - 1] = (pi_ld / 4.0L) * ((lfloat)j / (lfloat)N);
            int gH = (int)gcd64(j, N);
            vH[j - 1] = h12_tab[(size_t)(N / gH) * (max_N + 1) + (j / gH)];
            for (int l = 1; l <= j; l++) {
                int g = (int)gcd64(j, l);
                lfloat pv = phi_tab[(size_t)(j / g) * (max_N + 1) + (l / g)];
                L[(size_t)(j - 1) * N + (l - 1)] = ((lfloat)l / (lfloat)N) * pv;
            }
        }

        lfloat min_jge2_sq_times_N = 1e30L;
        for (int i = 0; i < N; i++) {
            lfloat sum_diag = L[(size_t)i * N + i];
            const lfloat *Li = &L[(size_t)i * N];
            for (int m = 0; m < i; m++) sum_diag -= Li[m] * Li[m];
            if (i >= 1 && sum_diag * N < min_jge2_sq_times_N) {
                min_jge2_sq_times_N = sum_diag * N;
            }
            lfloat diag = sqrtl(sum_diag);
            L[(size_t)i * N + i] = diag;
            lfloat inv_diag = 1.0L / diag;

            #pragma omp parallel for if(N - i > 64)
            for (int j = i + 1; j < N; j++) {
                lfloat s = L[(size_t)j * N + i];
                const lfloat *Lj = &L[(size_t)j * N];
                for (int m = 0; m < i; m++) s -= Lj[m] * Li[m];
                L[(size_t)j * N + i] = s * inv_diag;
            }
        }

        lfloat *y1 = (lfloat *)malloc(sizeof(lfloat) * N);
        lfloat *yH = (lfloat *)malloc(sizeof(lfloat) * N);
        lfloat p1_sq = 0.0L, pH_sq = 0.0L, p1H = 0.0L;
        for (int i = 0; i < N; i++) {
            lfloat s1 = v1[i], sH = vH[i];
            const lfloat *Li = &L[(size_t)i * N];
            for (int m = 0; m < i; m++) {
                s1 -= Li[m] * y1[m];
                sH -= Li[m] * yH[m];
            }
            lfloat inv_d = 1.0L / Li[i];
            y1[i] = s1 * inv_d;
            yH[i] = sH * inv_d;
            p1_sq += y1[i] * y1[i];
            pH_sq += yH[i] * yH[i];
            p1H   += y1[i] * yH[i];
        }

        delta_arr[k] = norm1_sq - p1_sq;
        eps_arr[k]   = normH12_sq - pH_sq;
        eta_arr[k]   = inner_1_H12 - p1H;

        printf("k=%2d N=%4d min_{j>=2}(N*L_jj^2)=%.12Lf delta=%.15Lf eps=%.15Lf eta=%.15Lf\n",
               k, N, min_jge2_sq_times_N, delta_arr[k], eps_arr[k], eta_arr[k]);
        free(L); free(v1); free(vH); free(y1); free(yH);
    }

    lfloat sum_gamma = 0.0L;
    for (int k = 0; k < max_k; k++) {
        lfloat dh_sq = eps_arr[k] - eps_arr[k + 1];
        lfloat dqh   = eta_arr[k] - eta_arr[k + 1];
        lfloat gk    = (dqh * dqh) / dh_sq;
        lfloat gam   = gk / delta_arr[k];
        sum_gamma   += gam;
        lfloat share = gk / (delta_arr[k] - delta_arr[k + 1]);
        lfloat cos2  = (eta_arr[k] * eta_arr[k]) / (delta_arr[k] * eps_arr[k]);
        printf("step %2d (%4d->%4d): gamma_k=%.12Lf (k+1)*gam=%.6Lf sum=%.6Lf share=%.6Lf cos2=%.6Lf\n",
               k, N_arr[k], N_arr[k + 1], gam, (lfloat)(k + 1) * gam, sum_gamma, share, cos2);
    }

    free(phi_tab); free(h12_tab);
    return 0;
}

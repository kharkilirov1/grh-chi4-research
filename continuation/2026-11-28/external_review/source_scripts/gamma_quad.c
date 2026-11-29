#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <quadmath.h>
#include <omp.h>

typedef __float128 qfloat;

static inline int64_t gcd64(int64_t a, int64_t b) {
    while (b) {
        int64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

// 34-digit accurate digamma for x > 0 using shift to y >= 20 + Bernoulli B_2..B_28
static qfloat psi_q(qfloat x) {
    static const qfloat B2n[14] = {
         1.0Q / 6.0Q,
        -1.0Q / 30.0Q,
         1.0Q / 42.0Q,
        -1.0Q / 30.0Q,
         5.0Q / 66.0Q,
        -691.0Q / 2730.0Q,
         7.0Q / 6.0Q,
        -3617.0Q / 510.0Q,
         43867.0Q / 798.0Q,
        -174611.0Q / 330.0Q,
         854513.0Q / 138.0Q,
        -236364091.0Q / 2730.0Q,
         8553103.0Q / 6.0Q,
        -23749461029.0Q / 870.0Q
    };
    qfloat acc = 0.0Q;
    while (x < 24.0Q) {
        acc -= 1.0Q / x;
        x += 1.0Q;
    }
    qfloat inv = 1.0Q / x;
    qfloat inv2 = inv * inv;
    qfloat p = inv2;
    qfloat asymp = logq(x) - 0.5Q * inv;
    for (int m = 0; m < 14; m++) {
        asymp -= (B2n[m] / (qfloat)(2 * (m + 1))) * p;
        p *= inv2;
    }
    return acc + asymp;
}

static int cmp_i64(const void *a, const void *b) {
    int64_t va = *(const int64_t *)a;
    int64_t vb = *(const int64_t *)b;
    return (va > vb) - (va < vb);
}

// Merge two sorted arrays of unique int64 into unique sorted array
static int merge_unique(const int64_t *a, int na, const int64_t *b, int nb, int64_t *out) {
    int i = 0, j = 0, k = 0;
    while (i < na && j < nb) {
        int64_t v;
        if (a[i] < b[j]) v = a[i++];
        else if (b[j] < a[i]) v = b[j++];
        else { v = a[i++]; j++; }
        if (k == 0 || out[k-1] != v) out[k++] = v;
    }
    while (i < na) {
        int64_t v = a[i++];
        if (k == 0 || out[k-1] != v) out[k++] = v;
    }
    while (j < nb) {
        int64_t v = b[j++];
        if (k == 0 || out[k-1] != v) out[k++] = v;
    }
    return k;
}

// Coprime p >= q >= 1
static qfloat phi_coprime(int64_t p, int64_t q) {
    int64_t T = 4 * q;
    int64_t end_val = p * (1 + T);
    int max_a = (int)(T / 2) + 3;
    int max_b = (int)(2 * p) + 5;
    int64_t *arr_a = (int64_t *)malloc(sizeof(int64_t) * max_a);
    int64_t *arr_b = (int64_t *)malloc(sizeof(int64_t) * max_b);
    int64_t *pts   = (int64_t *)malloc(sizeof(int64_t) * (max_a + max_b));

    int na = 0;
    arr_a[na++] = p;
    for (int64_t m = 3; m < 1 + T; m += 2) {
        arr_a[na++] = m * p;
    }
    arr_a[na++] = end_val;

    int nb = 0;
    int64_t k_start = (p / q) + 1;
    if ((k_start & 1) == 0) k_start++;
    int64_t k_end = end_val / q;
    for (int64_t k = k_start; k <= k_end; k += 2) {
        int64_t val = k * q;
        if (val > p && val < end_val) {
            arr_b[nb++] = val;
        }
    }

    int npts = merge_unique(arr_a, na, arr_b, nb, pts);
    qfloat pT = (qfloat)(p * T);
    qfloat total = 0.0Q;
    for (int i = 0; i < npts - 1; i++) {
        int64_t a_num = pts[i];
        int64_t b_num = pts[i+1];
        int64_t mid = a_num + b_num;
        int64_t s1 = (mid / (2 * p)) & 3;
        if (s1 != 1 && s1 != 2) continue;
        int64_t s2 = (mid / (2 * q)) & 3;
        if (s2 != 1 && s2 != 2) continue;
        total += psi_q((qfloat)b_num / pT) - psi_q((qfloat)a_num / pT);
    }

    free(arr_a);
    free(arr_b);
    free(pts);
    return total / (qfloat)T;
}

// Coprime j_red <= N_red: p = N_red, q = j_red
static qfloat pair_G_H12_coprime(int64_t j_red, int64_t N_red) {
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
    for (int64_t m = 3; m < 1 + T; m += 2) {
        arr_a[na++] = m * p;
    }
    arr_a[na++] = end_val;

    int nb = 0;
    int64_t k_min = (p / q) + 1;
    int64_t k_max = end_val / q;
    for (int64_t k = k_min; k <= k_max; k++) {
        int64_t r = k % 6;
        if (r == 1 || r == 5) {
            int64_t val = k * q;
            if (val > p && val < end_val) {
                arr_b[nb++] = val;
            }
        }
    }

    int npts = merge_unique(arr_a, na, arr_b, nb, pts);
    qfloat pT = (qfloat)(p * T);
    qfloat total = 0.0Q;
    for (int i = 0; i < npts - 1; i++) {
        int64_t a_num = pts[i];
        int64_t b_num = pts[i+1];
        int64_t mid = a_num + b_num;
        int64_t s1 = (mid / (2 * p)) & 3;
        if (s1 != 1 && s1 != 2) continue;
        int64_t t_mod = (mid / (2 * q)) % 12;
        int sgn = 0;
        if (t_mod >= 1 && t_mod <= 4) sgn = 1;
        else if (t_mod >= 7 && t_mod <= 10) sgn = -1;
        else continue;
        qfloat term = psi_q((qfloat)b_num / pT) - psi_q((qfloat)a_num / pT);
        if (sgn == 1) total += term;
        else total -= term;
    }

    free(arr_a);
    free(arr_b);
    free(pts);
    return ((qfloat)j_red / (qfloat)N_red) * (total / (qfloat)T);
}

int main(int argc, char **argv) {
    int max_k = 8;
    if (argc > 1) max_k = atoi(argv[1]);
    int max_N = 3 << max_k;

    qfloat pi_q = acosf(-1.0f);
    pi_q = 4.0Q * atanq(1.0Q);
    qfloat sqrt3_q = sqrtq(3.0Q);
    qfloat norm1_sq = 1.0Q;
    qfloat normH12_sq = pi_q / (2.0Q * sqrt3_q);
    qfloat inner_1_H12 = logq(2.0Q + sqrt3_q) / sqrt3_q;

    printf("Precomputing Phi(p, q) table up to max_N = %d (128-bit quad precision)...\n", max_N);
    fflush(stdout);
    double t0 = omp_get_wtime();

    // Allocate triangular table phi_tab[p * (max_N + 1) + q] for 1 <= q <= p <= max_N
    size_t tab_sz = (size_t)(max_N + 1) * (size_t)(max_N + 1);
    qfloat *phi_tab = (qfloat *)calloc(tab_sz, sizeof(qfloat));

    #pragma omp parallel for schedule(dynamic, 4)
    for (int p = 1; p <= max_N; p++) {
        for (int q = 1; q <= p; q++) {
            if (gcd64(p, q) == 1) {
                phi_tab[(size_t)p * (max_N + 1) + q] = phi_coprime(p, q);
            }
        }
    }
    double t1 = omp_get_wtime();
    printf("Phi table computed in %.2fs.\n", t1 - t0);
    fflush(stdout);

    qfloat delta_arr[20], eps_arr[20], eta_arr[20];
    int N_arr[20];

    for (int k = 0; k <= max_k; k++) {
        double tk0 = omp_get_wtime();
        int N = 3 << k;
        N_arr[k] = N;

        qfloat *L = (qfloat *)calloc((size_t)N * (size_t)N, sizeof(qfloat));
        qfloat *v1 = (qfloat *)malloc(sizeof(qfloat) * N);
        qfloat *vH = (qfloat *)malloc(sizeof(qfloat) * N);

        #pragma omp parallel for schedule(dynamic, 4)
        for (int j = 1; j <= N; j++) {
            v1[j-1] = (pi_q / 4.0Q) * ((qfloat)j / (qfloat)N);
            int gH = (int)gcd64(j, N);
            vH[j-1] = pair_G_H12_coprime(j / gH, N / gH);
            for (int l = 1; l <= j; l++) {
                int g = (int)gcd64(j, l);
                qfloat pv = phi_tab[(size_t)(j / g) * (max_N + 1) + (l / g)];
                // M[j-1, l-1] = min(j, l)/N * Phi(max/min) = (l/N) * pv
                L[(size_t)(j-1) * N + (l-1)] = ((qfloat)l / (qfloat)N) * pv;
            }
        }

        // Cholesky decomposition M = L * L^T in __float128!
        qfloat min_diag = 1e30Q, max_diag = 0.0Q;
        int fail = 0;
        for (int i = 0; i < N; i++) {
            qfloat sum_diag = L[(size_t)i * N + i];
            for (int m = 0; m < i; m++) {
                qfloat v = L[(size_t)i * N + m];
                sum_diag -= v * v;
            }
            if (sum_diag <= 0.0Q) {
                fail = i + 1;
                break;
            }
            qfloat diag = sqrtq(sum_diag);
            L[(size_t)i * N + i] = diag;
            if (diag < min_diag) min_diag = diag;
            if (diag > max_diag) max_diag = diag;

            qfloat inv_diag = 1.0Q / diag;
            #pragma omp parallel for if(N - i > 64)
            for (int j = i + 1; j < N; j++) {
                qfloat s = L[(size_t)j * N + i];
                const qfloat *Li = &L[(size_t)i * N];
                const qfloat *Lj = &L[(size_t)j * N];
                for (int m = 0; m < i; m++) {
                    s -= Lj[m] * Li[m];
                }
                L[(size_t)j * N + i] = s * inv_diag;
            }
        }

        if (fail) {
            printf("Cholesky failed at k=%d, row=%d!\n", k, fail);
            break;
        }

        // Forward solve L * y1 = v1, L * yH = vH
        qfloat *y1 = (qfloat *)malloc(sizeof(qfloat) * N);
        qfloat *yH = (qfloat *)malloc(sizeof(qfloat) * N);
        qfloat p1_sq = 0.0Q, pH_sq = 0.0Q, p1H = 0.0Q;
        for (int i = 0; i < N; i++) {
            qfloat s1 = v1[i], sH = vH[i];
            const qfloat *Li = &L[(size_t)i * N];
            for (int m = 0; m < i; m++) {
                s1 -= Li[m] * y1[m];
                sH -= Li[m] * yH[m];
            }
            qfloat inv_d = 1.0Q / Li[i];
            y1[i] = s1 * inv_d;
            yH[i] = sH * inv_d;
            p1_sq += y1[i] * y1[i];
            pH_sq += yH[i] * yH[i];
            p1H   += y1[i] * yH[i];
        }

        delta_arr[k] = norm1_sq - p1_sq;
        eps_arr[k]   = normH12_sq - pH_sq;
        eta_arr[k]   = inner_1_H12 - p1H;

        char b_d[64], b_e[64], b_et[64], b_md[64];
        quadmath_snprintf(b_d, sizeof(b_d), "%.18Qf", delta_arr[k]);
        quadmath_snprintf(b_e, sizeof(b_e), "%.18Qf", eps_arr[k]);
        quadmath_snprintf(b_et, sizeof(b_et), "%.18Qf", eta_arr[k]);
        quadmath_snprintf(b_md, sizeof(b_md), "%.4Qe", min_diag * min_diag);

        double tk1 = omp_get_wtime();
        printf("k=%2d, N=%4d (%.2fs): min_chol_sq=%s, delta_k=%s, eps_k=%s, eta_k=%s\n",
               k, N, tk1 - tk0, b_md, b_d, b_e, b_et);
        fflush(stdout);

        free(L); free(v1); free(vH); free(y1); free(yH);
    }

    printf("\n=== GAMMA_K TABLE (128-bit quad precision) ===\n");
    qfloat sum_gamma = 0.0Q;
    for (int k = 0; k < max_k; k++) {
        qfloat dh_sq = eps_arr[k] - eps_arr[k+1];
        qfloat dqh   = eta_arr[k] - eta_arr[k+1];
        qfloat gk    = (dqh * dqh) / dh_sq;
        qfloat gam   = gk / delta_arr[k];
        sum_gamma   += gam;
        qfloat step_drop = (delta_arr[k] - delta_arr[k+1]) / delta_arr[k];
        qfloat share = gk / (delta_arr[k] - delta_arr[k+1]);

        char s_dh[64], s_dqh[64], s_gam[64], s_kgam[64], s_sum[64], s_drop[64], s_sh[64];
        quadmath_snprintf(s_dh, sizeof(s_dh), "%.12Qf", dh_sq);
        quadmath_snprintf(s_dqh, sizeof(s_dqh), "%+.12Qf", dqh);
        quadmath_snprintf(s_gam, sizeof(s_gam), "%.12Qf", gam);
        quadmath_snprintf(s_kgam, sizeof(s_kgam), "%.8Qf", (qfloat)(k + 1) * gam);
        quadmath_snprintf(s_sum, sizeof(s_sum), "%.8Qf", sum_gamma);
        quadmath_snprintf(s_drop, sizeof(s_drop), "%.8Qf", step_drop);
        quadmath_snprintf(s_sh, sizeof(s_sh), "%.8Qf", share);

        printf("k=%2d (%4d->%4d): ||h_k||^2=%s  <q_k,h_k>=%s  gamma_k=%s  (k+1)*gamma_k=%s  sum=%s  tot_drop=%s  share=%s\n",
               k, N_arr[k], N_arr[k+1], s_dh, s_dqh, s_gam, s_kgam, s_sum, s_drop, s_sh);
    }

    free(phi_tab);
    return 0;
}


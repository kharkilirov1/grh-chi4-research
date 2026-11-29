/*
 * tail_cert.c - Rigorous Two-Stage Tail Lemma Verifier
 *
 * Stage T1: Weighted Schur verification for ||T_a|| <= B_w(c) + analytic Q_arch,nn
 *           monotonicity lower bound + analytic eps_arch bound -> mu2(N_top).
 * Stage T2: Exact Schur coupling B12 (N_top < n <= Z2) + Taylor-moment tail
 *           (KT=8 rank-16 Gram + remainder*I for n > Z2) + Frobenius radius ||R||_F
 *           + Rump (BIT 46, 2006) Corollary 2.7 shifted floating-point Cholesky.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <float.h>
#include <time.h>
#include <immintrin.h>
#include "rigor_iv.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* Heuristic weight optimizer in double (any positive w gives a valid Schur bound) */
static void optimize_schur_weight(double a, int npp, const double *yk, const double *absW,
                                  int N, double *w_out) {
    double h = (2.0 * a) / (double)N;
    double *w = malloc((size_t)N * sizeof(double));
    double *nw = malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) w[i] = 1.0;

    for (int it = 0; it < 200; it++) {
        memset(nw, 0, (size_t)N * sizeof(double));
        for (int k = 0; k < npp; k++) {
            double y = yk[k], aW = absW[k];
            double shift = y / h;
            int m = (int)floor(shift);
            double alpha = shift - m;
            for (int i = 0; i < N; i++) {
                double acc = 0.0;
                int j1 = i - m - 1, j2 = i - m, j3 = i + m, j4 = i + m + 1;
                if (j1 >= 0 && j1 < N) acc += alpha * w[j1];
                if (j2 >= 0 && j2 < N) acc += (1.0 - alpha) * w[j2];
                if (j3 >= 0 && j3 < N) acc += (1.0 - alpha) * w[j3];
                if (j4 >= 0 && j4 < N) acc += alpha * w[j4];
                nw[i] += aW * acc;
            }
        }
        double nrm = 0.0;
        for (int i = 0; i < N; i++) nrm += nw[i] * nw[i];
        nrm = sqrt(nrm);
        for (int i = 0; i < N; i++) w[i] = nw[i] / nrm + 1e-7;
    }

    for (int it = 0; it < 250; it++) {
        double sum_ratio = 0.0;
        for (int j = 0; j < N; j++) {
            double t_lo = -a + j * h, t_hi = -a + (j + 1) * h;
            double num = 0.0;
            for (int k = 0; k < npp; k++) {
                double y = yk[k], aW = absW[k];
                double s1_lo = t_lo - y - 1e-12, s1_hi = t_hi - y + 1e-12;
                if (s1_hi > -a && s1_lo < a) {
                    int jlo = (int)floor((s1_lo + a) / h), jhi = (int)floor((s1_hi + a) / h);
                    if (jlo < 0) jlo = 0; if (jhi >= N) jhi = N - 1;
                    double mx = 0.0;
                    for (int jj = jlo; jj <= jhi; jj++) if (w[jj] > mx) mx = w[jj];
                    num += aW * mx;
                }
                double s2_lo = t_lo + y - 1e-12, s2_hi = t_hi + y + 1e-12;
                if (s2_hi > -a && s2_lo < a) {
                    int jlo = (int)floor((s2_lo + a) / h), jhi = (int)floor((s2_hi + a) / h);
                    if (jlo < 0) jlo = 0; if (jhi >= N) jhi = N - 1;
                    double mx = 0.0;
                    for (int jj = jlo; jj <= jhi; jj++) if (w[jj] > mx) mx = w[jj];
                    num += aW * mx;
                }
            }
            nw[j] = num;
            sum_ratio += num / w[j];
        }
        double avg_r = sum_ratio / N;
        double nrm = 0.0;
        for (int j = 0; j < N; j++) {
            double val = 0.7 * w[j] + 0.3 * (nw[j] / avg_r);
            nw[j] = val;
            nrm += val * val;
        }
        nrm = sqrt(nrm);
        for (int j = 0; j < N; j++) w[j] = nw[j] / nrm;
    }
    memcpy(w_out, w, (size_t)N * sizeof(double));
    free(w); free(nw);
}

/* Fast AVX2/FMA 6x8 packed SYRK and Cholesky */
static int chol_panel(double *A, int lda, int n0, int bs, double *min_piv) {
    for (int i = 0; i < bs; i++) {
        double *Ai = A + (size_t)(n0 + i) * lda + n0;
        for (int j = 0; j < i; j++) {
            double *Aj = A + (size_t)(n0 + j) * lda + n0;
            double s = Ai[j];
            for (int k = 0; k < j; k++) s -= Ai[k] * Aj[k];
            Ai[j] = s / Aj[j];
        }
        double sd = Ai[i];
        for (int k = 0; k < i; k++) sd -= Ai[k] * Ai[k];
        if (!(sd > 0.0)) return 0;
        double piv = sqrt(sd);
        if (piv < *min_piv) *min_piv = piv;
        Ai[i] = piv;
    }
    return 1;
}

static void pack6_block(const double *A, int lda, int M, int kb, double *P6) {
    for (int i = 0; i + 5 < M; i += 6) {
        const double *a0 = A+(size_t)(i+0)*lda, *a1 = A+(size_t)(i+1)*lda, *a2 = A+(size_t)(i+2)*lda;
        const double *a3 = A+(size_t)(i+3)*lda, *a4 = A+(size_t)(i+4)*lda, *a5 = A+(size_t)(i+5)*lda;
        double *dst = P6 + (size_t)i * kb;
        for (int t = 0; t < kb; t++) {
            dst[0]=a0[t]; dst[1]=a1[t]; dst[2]=a2[t]; dst[3]=a3[t]; dst[4]=a4[t]; dst[5]=a5[t];
            dst += 6;
        }
    }
}

static void pack8_block(const double *B, int ldb, int N, int kb, double *P8) {
    for (int j = 0; j + 7 < N; j += 8) {
        const double *b0 = B+(size_t)(j+0)*ldb, *b1 = B+(size_t)(j+1)*ldb, *b2 = B+(size_t)(j+2)*ldb, *b3 = B+(size_t)(j+3)*ldb;
        const double *b4 = B+(size_t)(j+4)*ldb, *b5 = B+(size_t)(j+5)*ldb, *b6 = B+(size_t)(j+6)*ldb, *b7 = B+(size_t)(j+7)*ldb;
        double *dst = P8 + (size_t)j * kb;
        for (int t = 0; t < kb; t++) {
            dst[0]=b0[t]; dst[1]=b1[t]; dst[2]=b2[t]; dst[3]=b3[t];
            dst[4]=b4[t]; dst[5]=b5[t]; dst[6]=b6[t]; dst[7]=b7[t];
            dst += 8;
        }
    }
}

static void syrk_panel_6x8(double *C, int ldc, const double *P_src, int ldp, int rem, int kb, double *P6, double *P8) {
    pack6_block(P_src, ldp, rem, kb, P6);
    pack8_block(P_src, ldp, rem, kb, P8);
    int JB = 144, IB = 144;
    for (int jb = 0; jb < rem; jb += JB) {
        int j_end = (jb + JB < rem) ? (jb + JB) : rem;
        for (int ib = jb; ib < rem; ib += IB) {
            int i_end = (ib + IB < rem) ? (ib + IB) : rem;
            int i = ib;
            for (; i + 5 < i_end; i += 6) {
                double *C0=C+(size_t)(i+0)*ldc, *C1=C+(size_t)(i+1)*ldc, *C2=C+(size_t)(i+2)*ldc;
                double *C3=C+(size_t)(i+3)*ldc, *C4=C+(size_t)(i+4)*ldc, *C5=C+(size_t)(i+5)*ldc;
                int j_lim = (j_end < i) ? j_end : i, j = jb;
                const double *pa_base = P6 + (size_t)i * kb;
                for (; j + 7 < j_lim; j += 8) {
                    __m256d c00=_mm256_setzero_pd(),c01=_mm256_setzero_pd(),c10=_mm256_setzero_pd(),c11=_mm256_setzero_pd();
                    __m256d c20=_mm256_setzero_pd(),c21=_mm256_setzero_pd(),c30=_mm256_setzero_pd(),c31=_mm256_setzero_pd();
                    __m256d c40=_mm256_setzero_pd(),c41=_mm256_setzero_pd(),c50=_mm256_setzero_pd(),c51=_mm256_setzero_pd();
                    const double *pa = pa_base, *pb = P8 + (size_t)j * kb;
                    for (int t = 0; t < kb; t++) {
                        __m256d b0 = _mm256_loadu_pd(pb), b1 = _mm256_loadu_pd(pb+4);
                        __m256d a0 = _mm256_broadcast_sd(pa+0), a1 = _mm256_broadcast_sd(pa+1);
                        c00=_mm256_fmadd_pd(a0,b0,c00); c01=_mm256_fmadd_pd(a0,b1,c01);
                        c10=_mm256_fmadd_pd(a1,b0,c10); c11=_mm256_fmadd_pd(a1,b1,c11);
                        __m256d a2 = _mm256_broadcast_sd(pa+2), a3 = _mm256_broadcast_sd(pa+3);
                        c20=_mm256_fmadd_pd(a2,b0,c20); c21=_mm256_fmadd_pd(a2,b1,c21);
                        c30=_mm256_fmadd_pd(a3,b0,c30); c31=_mm256_fmadd_pd(a3,b1,c31);
                        __m256d a4 = _mm256_broadcast_sd(pa+4), a5 = _mm256_broadcast_sd(pa+5);
                        c40=_mm256_fmadd_pd(a4,b0,c40); c41=_mm256_fmadd_pd(a4,b1,c41);
                        c50=_mm256_fmadd_pd(a5,b0,c50); c51=_mm256_fmadd_pd(a5,b1,c51);
                        pa += 6; pb += 8;
                    }
                    _mm256_storeu_pd(C0+j,_mm256_sub_pd(_mm256_loadu_pd(C0+j),c00)); _mm256_storeu_pd(C0+j+4,_mm256_sub_pd(_mm256_loadu_pd(C0+j+4),c01));
                    _mm256_storeu_pd(C1+j,_mm256_sub_pd(_mm256_loadu_pd(C1+j),c10)); _mm256_storeu_pd(C1+j+4,_mm256_sub_pd(_mm256_loadu_pd(C1+j+4),c11));
                    _mm256_storeu_pd(C2+j,_mm256_sub_pd(_mm256_loadu_pd(C2+j),c20)); _mm256_storeu_pd(C2+j+4,_mm256_sub_pd(_mm256_loadu_pd(C2+j+4),c21));
                    _mm256_storeu_pd(C3+j,_mm256_sub_pd(_mm256_loadu_pd(C3+j),c30)); _mm256_storeu_pd(C3+j+4,_mm256_sub_pd(_mm256_loadu_pd(C3+j+4),c31));
                    _mm256_storeu_pd(C4+j,_mm256_sub_pd(_mm256_loadu_pd(C4+j),c40)); _mm256_storeu_pd(C4+j+4,_mm256_sub_pd(_mm256_loadu_pd(C4+j+4),c41));
                    _mm256_storeu_pd(C5+j,_mm256_sub_pd(_mm256_loadu_pd(C5+j),c50)); _mm256_storeu_pd(C5+j+4,_mm256_sub_pd(_mm256_loadu_pd(C5+j+4),c51));
                }
                int j_diag = (j_end <= i + 6) ? j_end : (i + 6);
                for (int ii = 0; ii < 6; ii++) {
                    const double *Bi = P_src + (size_t)(i + ii) * ldp;
                    double *Cii = C + (size_t)(i + ii) * ldc;
                    int jj_max = (j_diag <= i + ii + 1) ? j_diag : (i + ii + 1);
                    for (int jj = j; jj < jj_max; jj++) {
                        const double *Bj = P_src + (size_t)jj * ldp;
                        double s = 0.0;
                        for (int t = 0; t < kb; t++) s += Bi[t] * Bj[t];
                        Cii[jj] -= s;
                    }
                }
            }
            for (; i < i_end; i++) {
                const double *Bi = P_src + (size_t)i * ldp;
                double *Cii = C + (size_t)i * ldc;
                int jj_max = (j_end <= i + 1) ? j_end : (i + 1);
                for (int jj = jb; jj < jj_max; jj++) {
                    const double *Bj = P_src + (size_t)jj * ldp;
                    double s = 0.0;
                    for (int t = 0; t < kb; t++) s += Bi[t] * Bj[t];
                    Cii[jj] -= s;
                }
            }
        }
    }
}

/* Rump Cholesky in FE_TONEAREST */
static int cholesky_6x8(double *A, int N, int NB, double *min_piv_out) {
    fesetround(FE_TONEAREST);
    double min_piv = 1e300;
    double *P6 = aligned_alloc(32, (size_t)NB * N * sizeof(double));
    double *P8 = aligned_alloc(32, (size_t)NB * N * sizeof(double));
    for (int k = 0; k < N; k += NB) {
        int kb = (N - k < NB) ? (N - k) : NB;
        if (!chol_panel(A, N, k, kb, &min_piv)) { free(P6); free(P8); return 0; }
        int rem = N - (k + kb);
        if (rem <= 0) break;
        int i0 = k + kb;
        for (int i = i0; i < N; i++) {
            double *Ai = A + (size_t)i * N + k;
            for (int j = 0; j < kb; j++) {
                const double *Lj = A + (size_t)(k + j) * N + k;
                double s = Ai[j];
                for (int t = 0; t < j; t++) s -= Ai[t] * Lj[t];
                Ai[j] = s / Lj[j];
            }
        }
        syrk_panel_6x8(A + (size_t)i0 * N + i0, N, A + (size_t)i0 * N + k, N, rem, kb, P6, P8);
    }
    free(P6); free(P8);
    *min_piv_out = min_piv;
    return 1;
}

/* Subtract coeff_tay * W_tay * V_mid^T from lower triangle of X */
static void sub_taylor_rank16(double *X, int dim, double coeff_tay,
                              const double *W_tay, const double *V_mid, int K_tay) {
    for (int i = 0; i < dim; i++) {
        const double *Wi = W_tay + (size_t)i * K_tay;
        double *Xi = X + (size_t)i * dim;
        for (int j = 0; j <= i; j++) {
            const double *Vj = V_mid + (size_t)j * K_tay;
            double s = 0.0;
            for (int r = 0; r < K_tay; r++) s += Wi[r] * Vj[r];
            Xi[j] -= coeff_tay * s;
        }
    }
}

/* Assemble X_mid (lower triangle) and run Rump-shifted Cholesky */
static int verify_mu_rump(
    int is_odd, int N_mid, int N_top, int Z2, int Zmom, int KT,
    double a_lo, double a_hi, const double *absW_hi, int npp,
    const double *S_mid, const double *S_rad,
    const double *D_mid, const double *D_rad,
    double mu2, double mu,
    const double *V_mid, const double *M_mid,
    double rem_sq_ub, double V_norm_sq_ub, double delta_tay_frob,
    double *BB_cache, double *B_raw_frob_sq_cache, int use_BB_cache, int build_BB_only,
    double *shift_s_out, double *min_piv_out, int verbose)
{
    (void)Zmom; (void)a_lo; (void)a_hi; (void)absW_hi; (void)npp;
    double t0 = wall_sec();
    int dim = N_top - N_mid;
    int K_ex = Z2 - N_top;
    int K_tay = 2 * KT;
    double eta = 0.01;

    double inv_gap_hi = 0.0, inv_gap_sqrt_hi = 0.0, coeff_tay_hi = 0.0, rem_diag_hi = 0.0;
    if (!rigor_gap_bounds(mu2, mu, eta, rem_sq_ub, &inv_gap_hi, &inv_gap_sqrt_hi, &coeff_tay_hi, &rem_diag_hi)) {
        return 0;
    }

    double M_frob_sq = 0.0;
    for (int i = 0; i < K_tay * K_tay; i++) M_frob_sq += M_mid[i] * M_mid[i];
    double M_frob = rigor_sqrt_up(M_frob_sq * 1.000001);

    double *W_tay = malloc((size_t)dim * K_tay * sizeof(double));
    for (int i = 0; i < dim; i++) {
        for (int c = 0; c < K_tay; c++) {
            double s = 0.0;
            for (int r = 0; r < K_tay; r++) s += V_mid[(size_t)i * K_tay + r] * M_mid[r * K_tay + c];
            W_tay[(size_t)i * K_tay + c] = s;
        }
    }

    double eps_S_c1 = 0.0, eps_D_c1 = 0.0, eps_S_all = 0.0;
    for (int m = N_mid + 1; m <= N_top; m++) {
        if (S_rad[m] > eps_S_c1) eps_S_c1 = S_rad[m];
        if (D_rad[m] > eps_D_c1) eps_D_c1 = D_rad[m];
    }
    for (int m = N_mid + 1; m <= Z2; m++) {
        if (S_rad[m] > eps_S_all) eps_S_all = S_rad[m];
    }

    double *X = aligned_alloc(32, ((size_t)dim * dim * sizeof(double) + 31) & ~31ULL);
    if (!X) { fprintf(stderr, "OOM allocating X dim=%d\n", dim); exit(2); }

    double C1_frob_sq = 0.0;
    for (int i = 0; i < dim; i++) {
        int n = N_mid + 1 + i;
        double Sn = S_mid[n];
        double diag = (is_odd ? (D_mid[n] - Sn / (M_PI * n)) : (D_mid[n] + Sn / (M_PI * n))) - mu - rem_diag_hi;
        X[(size_t)i * dim + i] = diag;
        C1_frob_sq += diag * diag;
        double nn = (double)n * (double)n;
        double *Xi = X + (size_t)i * dim;
        for (int j = 0; j < i; j++) {
            int m = N_mid + 1 + j;
            double sgn = ((n - m) & 1) ? -1.0 : 1.0;
            double val = is_odd
                ? -2.0 * sgn * (n * S_mid[m] - m * Sn) / (M_PI * (nn - (double)m * m))
                : -2.0 * sgn * (m * S_mid[m] - n * Sn) / (M_PI * (nn - (double)m * m));
            Xi[j] = val;
            C1_frob_sq += 2.0 * val * val;
        }
    }
    double C1_frob = rigor_sqrt_up(C1_frob_sq * 1.000001);
    double t_c1 = wall_sec(); if (verbose) { fprintf(stderr, "  [mu=%.4f] C1 built in %.1fs\n", mu, t_c1 - t0); fflush(stderr); }

    double B_frob_sq = 0.0;
    int n_chunks = 0;
    if (use_BB_cache && !build_BB_only) {
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j <= i; j++) {
                X[(size_t)i * dim + j] -= inv_gap_hi * BB_cache[(size_t)i * dim + j];
            }
        }
        B_frob_sq = inv_gap_hi * (*B_raw_frob_sq_cache) * 1.000001;
        n_chunks = (K_ex + 127) / 128;
    } else {
        int KC = 1024;
        double *B_chunk = aligned_alloc(32, ((size_t)dim * KC * sizeof(double) + 31) & ~31ULL);
        double *P6 = aligned_alloc(32, 128ULL * dim * sizeof(double));
        double *P8 = aligned_alloc(32, 128ULL * dim * sizeof(double));
        double scale_b = build_BB_only ? 1.0 : sqrt(inv_gap_hi);

        if (build_BB_only) memset(BB_cache, 0, (size_t)dim * dim * sizeof(double));

        for (int k0 = 0; k0 < K_ex; k0 += KC) {
            int kc = (K_ex - k0 < KC) ? (K_ex - k0) : KC;
            for (int i = 0; i < dim; i++) {
                int m = N_mid + 1 + i;
                double Sm = S_mid[m];
                double mm = (double)m * (double)m;
                double *Bi = B_chunk + (size_t)i * kc;
                for (int t = 0; t < kc; t++) {
                    int n = N_top + 1 + k0 + t;
                    double sgn = ((n - m) & 1) ? -1.0 : 1.0;
                    double val = is_odd
                        ? -2.0 * sgn * (n * Sm - m * S_mid[n]) / (M_PI * ((double)n * n - mm))
                        : -2.0 * sgn * (m * Sm - n * S_mid[n]) / (M_PI * ((double)n * n - mm));
                    Bi[t] = scale_b * val;
                }
            }
            B_frob_sq += rigor_sum_sq_up(B_chunk, (size_t)dim * kc);
            for (int t0 = 0; t0 < kc; t0 += 128) {
                int kb = (kc - t0 < 128) ? (kc - t0) : 128;
                syrk_panel_6x8(build_BB_only ? BB_cache : X, dim, B_chunk + t0, kc, dim, kb, P6, P8);
                n_chunks++;
            }
        }
        if (build_BB_only) {
            *B_raw_frob_sq_cache = B_frob_sq * 1.000001;
            for (int i = 0; i < dim; i++)
                for (int j = 0; j <= i; j++) {
                    BB_cache[(size_t)i * dim + j] = -BB_cache[(size_t)i * dim + j];
                    X[(size_t)i * dim + j] -= inv_gap_hi * BB_cache[(size_t)i * dim + j];
                }
            B_frob_sq = (*B_raw_frob_sq_cache) * inv_gap_hi * 1.000001;
        }
        free(B_chunk); free(P6); free(P8);
    }
    double t_syrk = wall_sec(); if (verbose) { fprintf(stderr, "  [mu=%.4f] SYRK done in %.1fs\n", mu, t_syrk - t_c1); fflush(stderr); }

    sub_taylor_rank16(X, dim, coeff_tay_hi, W_tay, V_mid, K_tay);
    if (verbose) { fprintf(stderr, "  [mu=%.4f] Taylor done in %.1fs\n", mu, wall_sec() - t_syrk); fflush(stderr); }

    double *X_diag = malloc((size_t)dim * sizeof(double));
    for (int i = 0; i < dim; i++) X_diag[i] = X[(size_t)i * dim + i];

    double B_frob = rigor_sqrt_up(B_frob_sq * 1.000001);

    double c_rump = 0.0, r_rump = 0.0;
    double s_total = rigor_compute_rump_shift(
        dim, X_diag, C1_frob, B_frob, K_ex, n_chunks,
        V_norm_sq_ub, M_frob, delta_tay_frob,
        coeff_tay_hi, inv_gap_hi, inv_gap_sqrt_hi,
        eps_S_c1, eps_D_c1, eps_S_all,
        &c_rump, &r_rump);

    int pd = 0;
    double min_piv = 0.0;
    if (s_total >= 0.0) {
        if (rigor_shift_diag_down(X, dim, s_total)) {
            pd = cholesky_6x8(X, dim, 128, &min_piv);
        }
    }
    double t_chol = wall_sec();
    if (verbose) {
        fprintf(stderr, "  [mu=%.4f] C1=%.1fs SYRK=%.1fs Chol=%.1fs (s=%.2e, pd=%d, piv=%.4f)\n",
                mu, t_c1 - t0, t_syrk - t_c1, t_chol - t_syrk, s_total, pd, min_piv);
        fflush(stderr);
    }

    *shift_s_out = s_total;
    *min_piv_out = min_piv;

    free(X); free(W_tay); free(X_diag);
    return pd;
}

/* Accurate heuristic upper bound on max_mu from low-end block + full boundary block (with Taylor + rem_diag) */
static double estimate_max_mu(
    int is_odd, int N_mid, int N_top, int Z2, int KT,
    const double *S_mid, const double *D_mid, double mu2,
    const double *V_mid, const double *M_mid, double rem_sq_ub)
{
    int dim = N_top - N_mid;
    int K_tay = 2 * KT;
    double eta = 0.01;
    int W_low = (dim < 800) ? dim : 800;
    double *A = aligned_alloc(32, ((size_t)W_low * W_low * sizeof(double) + 31) & ~31ULL);
    double lo = 0.0, hi = mu2, mpiv;
    for (int it = 0; it < 12; it++) {
        double mu = 0.5 * (lo + hi);
        for (int i = 0; i < W_low; i++) {
            int n = N_mid + 1 + i;
            A[(size_t)i*W_low+i] = (is_odd ? (D_mid[n]-S_mid[n]/(M_PI*n)) : (D_mid[n]+S_mid[n]/(M_PI*n))) - mu;
            for (int j = 0; j < i; j++) {
                int m = N_mid + 1 + j;
                double sgn = ((n-m)&1)?-1.0:1.0;
                A[(size_t)i*W_low+j] = is_odd ? -2.0*sgn*(n*S_mid[m]-m*S_mid[n])/(M_PI*((double)n*n-(double)m*m))
                                              : -2.0*sgn*(m*S_mid[m]-n*S_mid[n])/(M_PI*((double)n*n-(double)m*m));
            }
        }
        if (cholesky_6x8(A, W_low, 128, &mpiv)) lo = mu; else hi = mu;
    }
    free(A);
    double mu_low = lo;

    int W_bnd = (dim < 800) ? dim : 800;
    int i0 = dim - W_bnd;
    int m0 = N_mid + 1 + i0;
    double *BB = calloc((size_t)W_bnd * W_bnd, sizeof(double));
    double *B = malloc((size_t)W_bnd * sizeof(double));
    for (int n = N_top + 1; n <= Z2; n++) {
        for (int i = 0; i < W_bnd; i++) {
            int m = m0 + i;
            double sgn = ((n-m)&1)?-1.0:1.0;
            B[i] = is_odd ? -2.0*sgn*(n*S_mid[m]-m*S_mid[n])/(M_PI*((double)n*n-(double)m*m))
                          : -2.0*sgn*(m*S_mid[m]-n*S_mid[n])/(M_PI*((double)n*n-(double)m*m));
        }
        for (int i = 0; i < W_bnd; i++) for (int j = 0; j <= i; j++) BB[(size_t)i*W_bnd+j] += B[i]*B[j];
    }
    /* Add (1+eta)*V*M*V^T on boundary rows */
    double *W_bnd_tay = malloc((size_t)W_bnd * K_tay * sizeof(double));
    for (int i = 0; i < W_bnd; i++) {
        for (int c = 0; c < K_tay; c++) {
            double s = 0.0;
            for (int r = 0; r < K_tay; r++) s += V_mid[(size_t)(i0 + i)*K_tay + r] * M_mid[r*K_tay + c];
            W_bnd_tay[(size_t)i*K_tay + c] = s;
        }
    }
    for (int i = 0; i < W_bnd; i++) {
        for (int j = 0; j <= i; j++) {
            double s = 0.0;
            for (int r = 0; r < K_tay; r++) s += W_bnd_tay[(size_t)i*K_tay + r] * V_mid[(size_t)(i0 + j)*K_tay + r];
            BB[(size_t)i*W_bnd + j] += (1.0 + eta) * s;
        }
    }
    free(W_bnd_tay);

    A = aligned_alloc(32, ((size_t)W_bnd * W_bnd * sizeof(double) + 31) & ~31ULL);
    lo = 0.0; hi = mu2;
    for (int it = 0; it < 14; it++) {
        double mu = 0.5 * (lo + hi);
        double ig = 1.0 / (mu2 - mu);
        double rem_d = ((1.0 + 1.0 / eta) / (mu2 - mu)) * rem_sq_ub;
        for (int i = 0; i < W_bnd; i++) {
            int n = m0 + i;
            A[(size_t)i*W_bnd+i] = (is_odd ? (D_mid[n]-S_mid[n]/(M_PI*n)) : (D_mid[n]+S_mid[n]/(M_PI*n))) - mu - rem_d - ig*BB[(size_t)i*W_bnd+i];
            for (int j = 0; j < i; j++) {
                int m = m0 + j;
                double sgn = ((n-m)&1)?-1.0:1.0;
                double val = is_odd ? -2.0*sgn*(n*S_mid[m]-m*S_mid[n])/(M_PI*((double)n*n-(double)m*m))
                                    : -2.0*sgn*(m*S_mid[m]-n*S_mid[n])/(M_PI*((double)n*n-(double)m*m));
                A[(size_t)i*W_bnd+j] = val - ig * BB[(size_t)i*W_bnd+j];
            }
        }
        if (cholesky_6x8(A, W_bnd, 128, &mpiv)) lo = mu; else hi = mu;
    }
    free(A); free(BB); free(B);
    return (mu_low < lo) ? mu_low : lo;
}

int main(int argc, char **argv) {
    /* Read problem parameters from stdin (exact hex/double values from Python mp.iv) */
    char c_str[64];
    double c_lo, c_hi, a_lo, a_hi, target_mu2, z2_ratio;
    int N_mid, is_odd, npp;
    if (scanf("%63s %la %la %la %la %d %d %lf %lf %d",
              c_str, &c_lo, &c_hi, &a_lo, &a_hi, &N_mid, &is_odd, &target_mu2, &z2_ratio, &npp) != 10) {
        fprintf(stderr, "Invalid input header\n");
        return 1;
    }
    double yk_lo[64], yk_hi[64], wk_lo[64], wk_hi[64], absW_hi[64], rk_hi[64], rk_lo_lo[64], rk_lo_hi[64];
    double yk_mid[64];
    for (int k = 0; k < npp; k++) {
        if (scanf("%la %la %la %la %la %la %la %la",
                  &yk_lo[k], &yk_hi[k], &wk_lo[k], &wk_hi[k], &absW_hi[k],
                  &rk_hi[k], &rk_lo_lo[k], &rk_lo_hi[k]) != 8) {
            fprintf(stderr, "Invalid prime power line %d\n", k);
            return 1;
        }
        yk_mid[k] = 0.5 * (yk_lo[k] + yk_hi[k]);
    }

    double t_start = wall_sec();

    /* 1. Stage T1: Weighted Schur B_w(c) */
    int N_grid = 16000;
    double *w_schur = malloc((size_t)N_grid * sizeof(double));
    optimize_schur_weight(0.5 * (a_lo + a_hi), npp, yk_mid, absW_hi, N_grid, w_schur);
    double B_w = rigor_verify_schur_Bw(a_lo, a_hi, npp, yk_lo, yk_hi, absW_hi, w_schur, N_grid);
    free(w_schur);

    /* Find N_top_base >= N_mid such that mu2 >= target_mu2 */
    int N_top_base = N_mid;
    double eps_arch = 0.0;
    double mu2_at_Nmid = rigor_stage_t1_mu2(c_lo, c_hi, a_lo, a_hi, B_w, is_odd, N_mid, &eps_arch);
    if (mu2_at_Nmid >= target_mu2) {
        double dt = wall_sec() - t_start;
        printf("RESULT c=%s sector=%s N_mid=%d N_top=%d Z2=%d B_w=%.6f mu2=%.6f mu=%.6f shift_s=%.3e min_piv=%.6f runtime=%.2f eps_arch=%.3e\n",
               c_str, is_odd ? "odd" : "even", N_mid, N_mid, N_mid, B_w, mu2_at_Nmid, mu2_at_Nmid, 0.0, 0.0, dt, eps_arch);
        return 0;
    }

    for (int N = N_mid + 1; N <= 50000; N++) {
        double m2 = rigor_stage_t1_mu2(c_lo, c_hi, a_lo, a_hi, B_w, is_odd, N, &eps_arch);
        if (m2 >= target_mu2) {
            N_top_base = N;
            break;
        }
    }

    int max_N_top = N_top_base + 60;
    int max_Z2 = (int)ceil(z2_ratio * (double)max_N_top);
    if (max_Z2 < max_N_top + 200) max_Z2 = max_N_top + 200;
    int max_Zmom = max_Z2 + 1000;

    double *S_mid = malloc((max_Zmom + 1) * sizeof(double));
    double *S_rad = malloc((max_Zmom + 1) * sizeof(double));
    double *D_mid = malloc((max_N_top + 1) * sizeof(double));
    double *D_rad = malloc((max_N_top + 1) * sizeof(double));
    rigor_compute_SD(a_lo, a_hi, npp, yk_lo, yk_hi, wk_lo, wk_hi, rk_hi, rk_lo_lo, rk_lo_hi,
                     max_Zmom, max_N_top, S_mid, S_rad, D_mid, D_rad);

    int N_top = N_top_base;
    double best_score = 1e300;
    for (int N = N_top_base; N <= N_top_base + 50; N++) {
        double Sm = S_mid[N];
        double bb = 0.0;
        for (int n = N + 1; n <= N + 200; n++) {
            double sgn = ((n - N) & 1) ? -1.0 : 1.0;
            double b = is_odd ? -2.0 * sgn * (n * Sm - N * S_mid[n]) / (M_PI * ((double)n * n - (double)N * N))
                              : -2.0 * sgn * (N * Sm - n * S_mid[n]) / (M_PI * ((double)n * n - (double)N * N));
            bb += b * b;
        }
        double qnn = is_odd ? (D_mid[N] - Sm / (M_PI * N)) : (D_mid[N] + Sm / (M_PI * N));
        double sc = bb / (qnn > 1.0 ? qnn : 1.0);
        if (sc < best_score) { best_score = sc; N_top = N; }
    }

    double mu2 = rigor_stage_t1_mu2(c_lo, c_hi, a_lo, a_hi, B_w, is_odd, N_top, &eps_arch);
    int Z2 = (int)ceil(z2_ratio * (double)N_top);
    if (Z2 < N_top + 200) Z2 = N_top + 200;
    int Zmom = Z2 + 1000;
    int KT = 8;
    int dim = N_top - N_mid;

    double *V_mid = malloc((size_t)dim * (2 * KT) * sizeof(double));
    double *M_mid = malloc((size_t)(2 * KT) * (2 * KT) * sizeof(double));
    double rem_sq_ub = 0.0, V_norm_sq_ub = 0.0, delta_tay_frob = 0.0;
    rigor_taylor_tail(is_odd, N_mid, N_top, Z2, Zmom, KT, a_lo, a_hi, absW_hi, npp,
                      S_mid, S_rad, V_mid, M_mid, &rem_sq_ub, &V_norm_sq_ub, &delta_tay_frob);

    double mu_est = estimate_max_mu(is_odd, N_mid, N_top, Z2, KT, S_mid, D_mid, mu2, V_mid, M_mid, rem_sq_ub);
    if (argc > 1 && strcmp(argv[1], "--est") == 0) { printf("EST c=%s %s N_top=%d dim=%d Z2=%d mu2=%.4f mu_est=%.4f\n", c_str, is_odd?"odd":"even", N_top, dim, Z2, mu2, mu_est); return 0; }
    if (dim > 8500) {
        fprintf(stderr, "c=%s %s: B_w=%.5f N_top=%d dim=%d Z2=%d mu2=%.4f mu_est=%.4f\n",
                c_str, is_odd ? "odd" : "even", B_w, N_top, dim, Z2, mu2, mu_est);
        fflush(stderr);
    }

    double best_mu = 0.0, best_shift = 0.0, best_piv = 0.0;

    if (dim <= 8500) {
        double *BB_cache = aligned_alloc(32, ((size_t)dim * dim * sizeof(double) + 31) & ~31ULL);
        double B_raw_frob_sq_cache = 0.0;
        double lo = 0.0, hi = mu_est + 0.02;
        if (hi > mu2 - 0.02) hi = mu2 - 0.02;

        double s0 = 0.0, p0 = 0.0;
        double mu_init = 0.5 * hi;
        int ok0 = verify_mu_rump(is_odd, N_mid, N_top, Z2, Zmom, KT, a_lo, a_hi, absW_hi, npp,
                                 S_mid, S_rad, D_mid, D_rad, mu2, mu_init,
                                 V_mid, M_mid, rem_sq_ub, V_norm_sq_ub, delta_tay_frob,
                                 BB_cache, &B_raw_frob_sq_cache, 1, 1, &s0, &p0, 0);
        if (ok0) {
            lo = mu_init; best_mu = mu_init; best_shift = s0; best_piv = p0;
        } else {
            hi = mu_init;
        }
        for (int it = 0; it < 10; it++) {
            double mid = 0.5 * (lo + hi);
            double s_cur = 0.0, p_cur = 0.0;
            int ok = verify_mu_rump(is_odd, N_mid, N_top, Z2, Zmom, KT, a_lo, a_hi, absW_hi, npp,
                                    S_mid, S_rad, D_mid, D_rad, mu2, mid,
                                    V_mid, M_mid, rem_sq_ub, V_norm_sq_ub, delta_tay_frob,
                                    BB_cache, &B_raw_frob_sq_cache, 1, 0, &s_cur, &p_cur, 0);
            if (ok) {
                lo = mid; best_mu = mid; best_shift = s_cur; best_piv = p_cur;
            } else {
                hi = mid;
            }
        }
        free(BB_cache);
    } else {
        double try_mu = floor((mu_est - 0.045) * 1000.0) / 1000.0;
        if (try_mu >= mu2 - 0.05) try_mu = mu2 - 0.05;
        for (int attempt = 0; attempt < 5; attempt++) {
            double s_cur = 0.0, p_cur = 0.0;
            int ok = verify_mu_rump(is_odd, N_mid, N_top, Z2, Zmom, KT, a_lo, a_hi, absW_hi, npp,
                                    S_mid, S_rad, D_mid, D_rad, mu2, try_mu,
                                    V_mid, M_mid, rem_sq_ub, V_norm_sq_ub, delta_tay_frob,
                                    NULL, NULL, 0, 0, &s_cur, &p_cur, 1);
            if (ok) {
                best_mu = try_mu; best_shift = s_cur; best_piv = p_cur;
                break;
            }
            try_mu -= 0.03;
        }
    }

    double dt = wall_sec() - t_start;
    printf("RESULT c=%s sector=%s N_mid=%d N_top=%d Z2=%d B_w=%.6f mu2=%.6f mu=%.6f shift_s=%.3e min_piv=%.6f runtime=%.2f eps_arch=%.3e\n",
           c_str, is_odd ? "odd" : "even", N_mid, N_top, Z2, B_w, mu2, best_mu, best_shift, best_piv, dt, eps_arch);

    free(V_mid); free(M_mid);
    free(S_mid); free(S_rad); free(D_mid); free(D_rad);
    return 0;
}

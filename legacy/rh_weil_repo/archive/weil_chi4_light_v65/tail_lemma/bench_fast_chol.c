#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#include <immintrin.h>

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static int chol_panel(double *A, int lda, int n0, int bs) {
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
        Ai[i] = sqrt(sd);
    }
    return 1;
}

/* Pack M rows x kb cols of A (row-major, stride lda) into micro-panels of height 4:
   for each block of 4 rows: layout is [t=0: r0,r1,r2,r3], [t=1: r0,r1,r2,r3], ...
*/
static void pack4(const double *A, int lda, int M, int kb, double *P4) {
    int i = 0;
    for (; i + 3 < M; i += 4) {
        const double *a0 = A + (size_t)(i + 0) * lda;
        const double *a1 = A + (size_t)(i + 1) * lda;
        const double *a2 = A + (size_t)(i + 2) * lda;
        const double *a3 = A + (size_t)(i + 3) * lda;
        double *dst = P4 + (size_t)i * kb;
        for (int t = 0; t < kb; t++) {
            dst[0] = a0[t]; dst[1] = a1[t]; dst[2] = a2[t]; dst[3] = a3[t];
            dst += 4;
        }
    }
}

/* Pack N rows x kb cols of B into micro-panels of width 8:
   layout: [t=0: b0..b7], [t=1: b0..b7], ...
*/
static void pack8(const double *B, int ldb, int N, int kb, double *P8) {
    int j = 0;
    for (; j + 7 < N; j += 8) {
        const double *b0 = B + (size_t)(j + 0) * ldb;
        const double *b1 = B + (size_t)(j + 1) * ldb;
        const double *b2 = B + (size_t)(j + 2) * ldb;
        const double *b3 = B + (size_t)(j + 3) * ldb;
        const double *b4 = B + (size_t)(j + 4) * ldb;
        const double *b5 = B + (size_t)(j + 5) * ldb;
        const double *b6 = B + (size_t)(j + 6) * ldb;
        const double *b7 = B + (size_t)(j + 7) * ldb;
        double *dst = P8 + (size_t)j * kb;
        for (int t = 0; t < kb; t++) {
            dst[0] = b0[t]; dst[1] = b1[t]; dst[2] = b2[t]; dst[3] = b3[t];
            dst[4] = b4[t]; dst[5] = b5[t]; dst[6] = b6[t]; dst[7] = b7[t];
            dst += 8;
        }
    }
}

/* C_lower[0..rem-1, 0..rem-1] -= P_src * P_src^T where P_src is rem x kb (row-major, stride ldp) */
static void syrk_panel(double *C, int ldc, const double *P_src, int ldp, int rem, int kb, double *P4, double *P8) {
    /* Tile J in blocks of JB = 192, I in blocks of IB = 192 (or just loop I over JB..rem) */
    pack4(P_src, ldp, rem, kb, P4);
    pack8(P_src, ldp, rem, kb, P8);
    int JB = 192;
    for (int jb = 0; jb < rem; jb += JB) {
        int j_end = (jb + JB < rem) ? (jb + JB) : rem;
        for (int i = jb; i < rem; i += 4) {
            int ib = (rem - i < 4) ? (rem - i) : 4;
            if (ib == 4) {
                double *C0 = C + (size_t)(i + 0) * ldc;
                double *C1 = C + (size_t)(i + 1) * ldc;
                double *C2 = C + (size_t)(i + 2) * ldc;
                double *C3 = C + (size_t)(i + 3) * ldc;
                int j_lim = (j_end < i) ? j_end : i;
                int j = jb;
                const double *pa_base = P4 + (size_t)i * kb;
                for (; j + 7 < j_lim; j += 8) {
                    __m256d c00 = _mm256_setzero_pd(), c01 = _mm256_setzero_pd();
                    __m256d c10 = _mm256_setzero_pd(), c11 = _mm256_setzero_pd();
                    __m256d c20 = _mm256_setzero_pd(), c21 = _mm256_setzero_pd();
                    __m256d c30 = _mm256_setzero_pd(), c31 = _mm256_setzero_pd();
                    const double *pa = pa_base;
                    const double *pb = P8 + (size_t)j * kb;
                    for (int t = 0; t < kb; t++) {
                        __m256d b0 = _mm256_loadu_pd(pb);
                        __m256d b1 = _mm256_loadu_pd(pb + 4);
                        __m256d a0 = _mm256_broadcast_sd(pa + 0);
                        __m256d a1 = _mm256_broadcast_sd(pa + 1);
                        __m256d a2 = _mm256_broadcast_sd(pa + 2);
                        __m256d a3 = _mm256_broadcast_sd(pa + 3);
                        c00 = _mm256_fmadd_pd(a0, b0, c00); c01 = _mm256_fmadd_pd(a0, b1, c01);
                        c10 = _mm256_fmadd_pd(a1, b0, c10); c11 = _mm256_fmadd_pd(a1, b1, c11);
                        c20 = _mm256_fmadd_pd(a2, b0, c20); c21 = _mm256_fmadd_pd(a2, b1, c21);
                        c30 = _mm256_fmadd_pd(a3, b0, c30); c31 = _mm256_fmadd_pd(a3, b1, c31);
                        pa += 4; pb += 8;
                    }
                    _mm256_storeu_pd(C0 + j,     _mm256_sub_pd(_mm256_loadu_pd(C0 + j),     c00));
                    _mm256_storeu_pd(C0 + j + 4, _mm256_sub_pd(_mm256_loadu_pd(C0 + j + 4), c01));
                    _mm256_storeu_pd(C1 + j,     _mm256_sub_pd(_mm256_loadu_pd(C1 + j),     c10));
                    _mm256_storeu_pd(C1 + j + 4, _mm256_sub_pd(_mm256_loadu_pd(C1 + j + 4), c11));
                    _mm256_storeu_pd(C2 + j,     _mm256_sub_pd(_mm256_loadu_pd(C2 + j),     c20));
                    _mm256_storeu_pd(C2 + j + 4, _mm256_sub_pd(_mm256_loadu_pd(C2 + j + 4), c21));
                    _mm256_storeu_pd(C3 + j,     _mm256_sub_pd(_mm256_loadu_pd(C3 + j),     c30));
                    _mm256_storeu_pd(C3 + j + 4, _mm256_sub_pd(_mm256_loadu_pd(C3 + j + 4), c31));
                }
                int j_diag = (j_end <= i + 4) ? j_end : (i + 4);
                for (int ii = 0; ii < 4; ii++) {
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
            } else {
                for (int ii = 0; ii < ib; ii++) {
                    const double *Bi = P_src + (size_t)(i + ii) * ldp;
                    double *Cii = C + (size_t)(i + ii) * ldc;
                    int jj_max = (j_end <= i + ii + 1) ? j_end : (i + ii + 1);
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
}

static int cholesky_fast(double *A, int N, int NB) {
    double *P4 = aligned_alloc(32, (size_t)NB * N * sizeof(double));
    double *P8 = aligned_alloc(32, (size_t)NB * N * sizeof(double));
    for (int k = 0; k < N; k += NB) {
        int kb = (N - k < NB) ? (N - k) : NB;
        if (!chol_panel(A, N, k, kb)) { free(P4); free(P8); return 0; }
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
        syrk_panel(A + (size_t)i0 * N + i0, N, A + (size_t)i0 * N + k, N, rem, kb, P4, P8);
    }
    free(P4); free(P8);
    return 1;
}

int main(void) {
    int dims[] = {2000, 4000};
    for (int di = 0; di < 2; di++) {
        int N = dims[di];
        double *A = aligned_alloc(32, ((size_t)N * N * sizeof(double) + 31) & ~31ULL);
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) A[(size_t)i*N+j] = (i == j) ? 10.0 : 0.0001 / (1 + abs(i-j));
        }
        double t0 = wall_sec();
        int pd = cholesky_fast(A, N, 128);
        double dt = wall_sec() - t0;
        double gf = ((double)N*N*N/3.0) / (1e9 * dt);
        printf("FAST N=%d: %.4fs (%.2f GFLOP/s), PD=%d\n", N, dt, gf, pd);
        free(A);
    }
    return 0;
}

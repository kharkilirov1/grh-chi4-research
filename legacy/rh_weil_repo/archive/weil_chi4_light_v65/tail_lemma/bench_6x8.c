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

static void pack6_block(const double *A, int lda, int M, int kb, double *P6) {
    int i = 0;
    for (; i + 5 < M; i += 6) {
        const double *a0 = A + (size_t)(i+0)*lda, *a1 = A + (size_t)(i+1)*lda;
        const double *a2 = A + (size_t)(i+2)*lda, *a3 = A + (size_t)(i+3)*lda;
        const double *a4 = A + (size_t)(i+4)*lda, *a5 = A + (size_t)(i+5)*lda;
        double *dst = P6 + (size_t)i * kb;
        for (int t = 0; t < kb; t++) {
            dst[0]=a0[t]; dst[1]=a1[t]; dst[2]=a2[t]; dst[3]=a3[t]; dst[4]=a4[t]; dst[5]=a5[t];
            dst += 6;
        }
    }
}

static void pack8_block(const double *B, int ldb, int N, int kb, double *P8) {
    int j = 0;
    for (; j + 7 < N; j += 8) {
        const double *b0 = B + (size_t)(j+0)*ldb, *b1 = B + (size_t)(j+1)*ldb;
        const double *b2 = B + (size_t)(j+2)*ldb, *b3 = B + (size_t)(j+3)*ldb;
        const double *b4 = B + (size_t)(j+4)*ldb, *b5 = B + (size_t)(j+5)*ldb;
        const double *b6 = B + (size_t)(j+6)*ldb, *b7 = B + (size_t)(j+7)*ldb;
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
    int JB = 144; /* 144 * 128 * 8 = 144 KB < 256 KB L2 */
    int IB = 144;
    for (int jb = 0; jb < rem; jb += JB) {
        int j_end = (jb + JB < rem) ? (jb + JB) : rem;
        for (int ib = jb; ib < rem; ib += IB) {
            int i_end = (ib + IB < rem) ? (ib + IB) : rem;
            int i = ib;
            for (; i + 5 < i_end; i += 6) {
                double *C0 = C + (size_t)(i+0)*ldc, *C1 = C + (size_t)(i+1)*ldc;
                double *C2 = C + (size_t)(i+2)*ldc, *C3 = C + (size_t)(i+3)*ldc;
                double *C4 = C + (size_t)(i+4)*ldc, *C5 = C + (size_t)(i+5)*ldc;
                int j_lim = (j_end < i) ? j_end : i;
                int j = jb;
                const double *pa_base = P6 + (size_t)i * kb;
                for (; j + 7 < j_lim; j += 8) {
                    __m256d c00 = _mm256_setzero_pd(), c01 = _mm256_setzero_pd();
                    __m256d c10 = _mm256_setzero_pd(), c11 = _mm256_setzero_pd();
                    __m256d c20 = _mm256_setzero_pd(), c21 = _mm256_setzero_pd();
                    __m256d c30 = _mm256_setzero_pd(), c31 = _mm256_setzero_pd();
                    __m256d c40 = _mm256_setzero_pd(), c41 = _mm256_setzero_pd();
                    __m256d c50 = _mm256_setzero_pd(), c51 = _mm256_setzero_pd();
                    const double *pa = pa_base;
                    const double *pb = P8 + (size_t)j * kb;
                    for (int t = 0; t < kb; t++) {
                        __m256d b0 = _mm256_loadu_pd(pb);
                        __m256d b1 = _mm256_loadu_pd(pb + 4);
                        __m256d a0 = _mm256_broadcast_sd(pa + 0);
                        __m256d a1 = _mm256_broadcast_sd(pa + 1);
                        c00 = _mm256_fmadd_pd(a0, b0, c00); c01 = _mm256_fmadd_pd(a0, b1, c01);
                        c10 = _mm256_fmadd_pd(a1, b0, c10); c11 = _mm256_fmadd_pd(a1, b1, c11);
                        __m256d a2 = _mm256_broadcast_sd(pa + 2);
                        __m256d a3 = _mm256_broadcast_sd(pa + 3);
                        c20 = _mm256_fmadd_pd(a2, b0, c20); c21 = _mm256_fmadd_pd(a2, b1, c21);
                        c30 = _mm256_fmadd_pd(a3, b0, c30); c31 = _mm256_fmadd_pd(a3, b1, c31);
                        __m256d a4 = _mm256_broadcast_sd(pa + 4);
                        __m256d a5 = _mm256_broadcast_sd(pa + 5);
                        c40 = _mm256_fmadd_pd(a4, b0, c40); c41 = _mm256_fmadd_pd(a4, b1, c41);
                        c50 = _mm256_fmadd_pd(a5, b0, c50); c51 = _mm256_fmadd_pd(a5, b1, c51);
                        pa += 6; pb += 8;
                    }
                    _mm256_storeu_pd(C0+j, _mm256_sub_pd(_mm256_loadu_pd(C0+j), c00));
                    _mm256_storeu_pd(C0+j+4, _mm256_sub_pd(_mm256_loadu_pd(C0+j+4), c01));
                    _mm256_storeu_pd(C1+j, _mm256_sub_pd(_mm256_loadu_pd(C1+j), c10));
                    _mm256_storeu_pd(C1+j+4, _mm256_sub_pd(_mm256_loadu_pd(C1+j+4), c11));
                    _mm256_storeu_pd(C2+j, _mm256_sub_pd(_mm256_loadu_pd(C2+j), c20));
                    _mm256_storeu_pd(C2+j+4, _mm256_sub_pd(_mm256_loadu_pd(C2+j+4), c21));
                    _mm256_storeu_pd(C3+j, _mm256_sub_pd(_mm256_loadu_pd(C3+j), c30));
                    _mm256_storeu_pd(C3+j+4, _mm256_sub_pd(_mm256_loadu_pd(C3+j+4), c31));
                    _mm256_storeu_pd(C4+j, _mm256_sub_pd(_mm256_loadu_pd(C4+j), c40));
                    _mm256_storeu_pd(C4+j+4, _mm256_sub_pd(_mm256_loadu_pd(C4+j+4), c41));
                    _mm256_storeu_pd(C5+j, _mm256_sub_pd(_mm256_loadu_pd(C5+j), c50));
                    _mm256_storeu_pd(C5+j+4, _mm256_sub_pd(_mm256_loadu_pd(C5+j+4), c51));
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

static int cholesky_6x8(double *A, int N, int NB) {
    double *P6 = aligned_alloc(32, (size_t)NB * N * sizeof(double));
    double *P8 = aligned_alloc(32, (size_t)NB * N * sizeof(double));
    for (int k = 0; k < N; k += NB) {
        int kb = (N - k < NB) ? (N - k) : NB;
        if (!chol_panel(A, N, k, kb)) { free(P6); free(P8); return 0; }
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
    return 1;
}

int main(void) {
    int dims[] = {4000, 8000};
    for (int di = 0; di < 2; di++) {
        int N = dims[di];
        double *A = aligned_alloc(32, ((size_t)N * N * sizeof(double) + 31) & ~31ULL);
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) A[(size_t)i*N+j] = (i == j) ? 10.0 : 0.0001 / (1 + abs(i-j));
        }
        double t0 = wall_sec();
        int pd = cholesky_6x8(A, N, 128);
        double dt = wall_sec() - t0;
        double gf = ((double)N*N*N/3.0) / (1e9 * dt);
        printf("6x8 N=%d: %.4fs (%.2f GFLOP/s), PD=%d\n", N, dt, gf, pd);
        free(A);
    }
    return 0;
}

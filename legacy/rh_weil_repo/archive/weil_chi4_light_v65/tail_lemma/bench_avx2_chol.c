#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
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

/* Pack kb-row block of A[row0..row0+rows-1, col0..col0+kb-1] into 8-row-interleaved buffer,
   or just pack 4-col panels? Wait: for SYRK C -= L * L^T (lower triangle):
   We want C[i..i+7, j..j+3] -= L[i..i+7, 0..kb-1] * L[j..j+3, 0..kb-1]^T!
   Wait: with 8 rows of i and 4 cols of j? No, 8 x 4 needs 8 __m256d accumulators (8 rows * 1 v4d of 4 j's = 8 ymm registers!).
   Or 12 rows of i x 4 cols of j = 12 ymm accumulators (out of 16 ymm registers!).
   Let's do 8 rows of i x 4 cols of j OR 4 rows of i x 8 cols of j (8 ymm registers: 4 rows x 2 v4d, plus 2 broadcast, 2 load = 12 ymm)!
   Even better: 6 rows of i x 8 cols of j = 12 ymm accumulators + 2 v4d loads of Lj + 2 broadcasts of Li = 16 ymm!
   Wait: 4 rows of i x 12 cols of j = 12 ymm accumulators + 3 v4d loads of Lj (no packing of Lj needed if we pack L^T!)
   Think! If we pack L[i_start..N-1, k..k+kb-1] transposed into P[kb, N - i_start] (size kb * N <= 128 * 25000 = 3.2M doubles = 25 MB, or better: pack just a tile of 1024 rows? No, 25 MB fits in L3 cache (45 MB)!),
   Wait: if P[t, p] = L[i_start + p, k + t], then for fixed t, P[t, j..j+11] are CONTIGUOUS in memory!!
   Then 3 vmovupd load 12 columns of L_j, and 4 vbroadcastsd load 4 rows of L_i (since P[t, i..i+3] are ALSO contiguous)!
   Let's test 6x8 or 4x12 with transposed panel P!
*/
static int cholesky_avx2(double *A, int N, int NB) {
    double *P = aligned_alloc(32, (size_t)NB * N * sizeof(double));
    for (int k = 0; k < N; k += NB) {
        int kb = (N - k < NB) ? (N - k) : NB;
        if (!chol_panel(A, N, k, kb)) { free(P); return 0; }
        int rem = N - (k + kb);
        if (rem <= 0) break;

        /* TRSM: solve L_{21} L_{11}^T = A_{21} */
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

        /* Pack L_{21}^T into P[t * rem + (i - i0)] */
        for (int i = 0; i < rem; i++) {
            const double *Li = A + (size_t)(i0 + i) * N + k;
            for (int t = 0; t < kb; t++) {
                P[(size_t)t * rem + i] = Li[t];
            }
        }

        /* SYRK: A_{22}[i, j] -= sum_t P[t, i-i0] * P[t, j-i0] for j <= i */
        /* Tile in blocks of j (say JB = 256) so P[0..kb-1, j..j+JB-1] stays in L1/L2! */
        for (int jb = 0; jb < rem; jb += 256) {
            int j_end = (jb + 256 < rem) ? (jb + 256) : rem;
            for (int i = jb; i < rem; i += 4) {
                int ib = (rem - i < 4) ? (rem - i) : 4;
                if (ib == 4) {
                    double *A0 = A + (size_t)(i0 + i + 0) * N + i0;
                    double *A1 = A + (size_t)(i0 + i + 1) * N + i0;
                    double *A2 = A + (size_t)(i0 + i + 2) * N + i0;
                    double *A3 = A + (size_t)(i0 + i + 3) * N + i0;
                    int j_lim = (j_end < i) ? j_end : i;
                    int j = jb;
                    for (; j + 7 < j_lim; j += 8) {
                        __m256d c00 = _mm256_setzero_pd(), c01 = _mm256_setzero_pd();
                        __m256d c10 = _mm256_setzero_pd(), c11 = _mm256_setzero_pd();
                        __m256d c20 = _mm256_setzero_pd(), c21 = _mm256_setzero_pd();
                        __m256d c30 = _mm256_setzero_pd(), c31 = _mm256_setzero_pd();
                        const double *pi = P + i;
                        const double *pj = P + j;
                        for (int t = 0; t < kb; t++) {
                            __m256d b0 = _mm256_loadu_pd(pj);
                            __m256d b1 = _mm256_loadu_pd(pj + 4);
                            __m256d a0 = _mm256_broadcast_sd(pi + 0);
                            __m256d a1 = _mm256_broadcast_sd(pi + 1);
                            __m256d a2 = _mm256_broadcast_sd(pi + 2);
                            __m256d a3 = _mm256_broadcast_sd(pi + 3);
                            c00 = _mm256_fmadd_pd(a0, b0, c00);
                            c01 = _mm256_fmadd_pd(a0, b1, c01);
                            c10 = _mm256_fmadd_pd(a1, b0, c10);
                            c11 = _mm256_fmadd_pd(a1, b1, c11);
                            c20 = _mm256_fmadd_pd(a2, b0, c20);
                            c21 = _mm256_fmadd_pd(a2, b1, c21);
                            c30 = _mm256_fmadd_pd(a3, b0, c30);
                            c31 = _mm256_fmadd_pd(a3, b1, c31);
                            pi += rem;
                            pj += rem;
                        }
                        _mm256_storeu_pd(A0 + j,     _mm256_sub_pd(_mm256_loadu_pd(A0 + j),     c00));
                        _mm256_storeu_pd(A0 + j + 4, _mm256_sub_pd(_mm256_loadu_pd(A0 + j + 4), c01));
                        _mm256_storeu_pd(A1 + j,     _mm256_sub_pd(_mm256_loadu_pd(A1 + j),     c10));
                        _mm256_storeu_pd(A1 + j + 4, _mm256_sub_pd(_mm256_loadu_pd(A1 + j + 4), c11));
                        _mm256_storeu_pd(A2 + j,     _mm256_sub_pd(_mm256_loadu_pd(A2 + j),     c20));
                        _mm256_storeu_pd(A2 + j + 4, _mm256_sub_pd(_mm256_loadu_pd(A2 + j + 4), c21));
                        _mm256_storeu_pd(A3 + j,     _mm256_sub_pd(_mm256_loadu_pd(A3 + j),     c30));
                        _mm256_storeu_pd(A3 + j + 4, _mm256_sub_pd(_mm256_loadu_pd(A3 + j + 4), c31));
                    }
                    int j_diag_end = (j_end <= i + 4) ? j_end : (i + 4);
                    for (int ii = 0; ii < 4; ii++) {
                        const double *Li = A + (size_t)(i0 + i + ii) * N + k;
                        double *Aii = A + (size_t)(i0 + i + ii) * N + i0;
                        int jj_max = (j_diag_end <= i + ii + 1) ? j_diag_end : (i + ii + 1);
                        for (int jj = j; jj < jj_max; jj++) {
                            const double *Lj = A + (size_t)(i0 + jj) * N + k;
                            double s = 0.0;
                            for (int t = 0; t < kb; t++) s += Li[t] * Lj[t];
                            Aii[jj] -= s;
                        }
                    }
                } else {
                    for (int ii = 0; ii < ib; ii++) {
                        const double *Li = A + (size_t)(i0 + i + ii) * N + k;
                        double *Aii = A + (size_t)(i0 + i + ii) * N + i0;
                        int jj_max = (j_end <= i + ii + 1) ? j_end : (i + ii + 1);
                        for (int jj = jb; jj < jj_max; jj++) {
                            const double *Lj = A + (size_t)(i0 + jj) * N + k;
                            double s = 0.0;
                            for (int t = 0; t < kb; t++) s += Li[t] * Lj[t];
                            Aii[jj] -= s;
                        }
                    }
                }
            }
        }
    }
    free(P);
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
        int pd = cholesky_avx2(A, N, 128);
        double dt = wall_sec() - t0;
        double gf = ((double)N*N*N/3.0) / (1e9 * dt);
        printf("AVX2 N=%d: %.4fs (%.2f GFLOP/s), PD=%d\n", N, dt, gf, pd);
        free(A);
    }
    return 0;
}

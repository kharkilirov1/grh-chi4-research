#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#include <immintrin.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static const double B2k[] = {
    1.0/6.0, -1.0/30.0, 1.0/42.0, -1.0/30.0, 5.0/66.0, -691.0/2730.0, 7.0/6.0
};

static void c_psi01(double x, double y, double *re0, double *im0, double *re1, double *im1) {
    double complex z = x + I * y;
    double complex acc0 = 0.0, acc1 = 0.0;
    while (creal(z) < 16.0) {
        double complex invz = 1.0 / z;
        acc0 -= invz; acc1 += invz * invz; z += 1.0;
    }
    double complex logz = clog(z);
    double complex invz = 1.0 / z, invz2 = invz * invz, pow_inv = invz2;
    double complex s0 = logz - 0.5 * invz, s1 = invz + 0.5 * invz2;
    for (int k = 1; k <= 7; k++) {
        double b = B2k[k - 1];
        s0 -= (b / (2.0 * k)) * pow_inv; pow_inv *= invz;
        s1 += b * pow_inv; pow_inv *= invz;
    }
    *re0 = creal(acc0 + s0); *im0 = cimag(acc0 + s0);
    *re1 = creal(acc1 + s1); *im1 = cimag(acc1 + s1);
}

typedef struct { int pk; double y; double W; } PrimePower;
static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }
static int get_pp(double c, PrimePower *pp, int max_pp) {
    static const int primes[] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71};
    int cnt = 0;
    for (int i = 0; i < (int)(sizeof(primes)/sizeof(primes[0])); i++) {
        int p = primes[i];
        if ((double)p > c) break;
        double lp = log((double)p);
        long long pk = p;
        int m = 1, cp = chi4(p), cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) { pp[cnt].pk = (int)pk; pp[cnt].y = m * lp; pp[cnt].W = lp * cpm / sqrt((double)pk); cnt++; }
            pk *= p; m++; cpm *= cp;
        }
    }
    return cnt;
}

static void compute_SD(double c, int Nmax, double *S, double *D) {
    double a = 0.5 * log(c), two_a = 2.0 * a;
    PrimePower pp[64];
    int npp = get_pp(c, pp, 64);
    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) { alphas[j] = 2.0 * j + 1.5; c_pows[j] = exp(-alphas[j] * two_a); }
    double log4pi = log(4.0 / M_PI);
    S[0] = 0.0; D[0] = 0.0;
    for (int m = 1; m <= Nmax; m++) {
        double wm = m * M_PI / a, wm2 = wm * wm;
        double r0, i0, r1, i1;
        c_psi01(0.75, 0.5 * wm, &r0, &i0, &r1, &i1);
        double ts = 0.0, tc = 0.0;
        for (int j = 0; j < J; j++) {
            double al = alphas[j], al2 = al * al, denom = al2 + wm2;
            ts += c_pows[j] * wm / denom;
            tc += c_pows[j] * (al2 - wm2) / (denom * denom);
        }
        double am = 0.5 * i0 - ts;
        double diag_arch = log4pi + r0 + r1 / (4.0 * a) - tc / a;
        double sm_P = 0.0, diag_P = 0.0;
        for (int k = 0; k < npp; k++) {
            double ang = wm * pp[k].y;
            sm_P += pp[k].W * sin(ang);
            diag_P += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(ang);
        }
        S[m] = am + sm_P;
        D[m] = diag_arch - diag_P;
    }
}

/* Fast AVX2 C_lower -= B * B^T where B is dim x K (row-major) */
static void syrk_sub_avx2(double *C, int dim, const double *B, int K) {
    /* Tile in blocks of KB = 128 in K, and JB = 256 in J, 4x8 register tile */
    int KB = 128;
    double *P = aligned_alloc(32, (size_t)KB * dim * sizeof(double));
    for (int k = 0; k < K; k += KB) {
        int kb = (K - k < KB) ? (K - k) : KB;
        for (int i = 0; i < dim; i++) {
            const double *Bi = B + (size_t)i * K + k;
            for (int t = 0; t < kb; t++) P[(size_t)t * dim + i] = Bi[t];
        }
        for (int jb = 0; jb < dim; jb += 256) {
            int j_end = (jb + 256 < dim) ? (jb + 256) : dim;
            for (int i = jb; i < dim; i += 4) {
                int ib = (dim - i < 4) ? (dim - i) : 4;
                if (ib == 4) {
                    double *C0 = C + (size_t)(i + 0) * dim;
                    double *C1 = C + (size_t)(i + 1) * dim;
                    double *C2 = C + (size_t)(i + 2) * dim;
                    double *C3 = C + (size_t)(i + 3) * dim;
                    int j_lim = (j_end < i) ? j_end : i;
                    int j = jb;
                    for (; j + 7 < j_lim; j += 8) {
                        __m256d c00 = _mm256_setzero_pd(), c01 = _mm256_setzero_pd();
                        __m256d c10 = _mm256_setzero_pd(), c11 = _mm256_setzero_pd();
                        __m256d c20 = _mm256_setzero_pd(), c21 = _mm256_setzero_pd();
                        __m256d c30 = _mm256_setzero_pd(), c31 = _mm256_setzero_pd();
                        const double *pi = P + i, *pj = P + j;
                        for (int t = 0; t < kb; t++) {
                            __m256d b0 = _mm256_loadu_pd(pj), b1 = _mm256_loadu_pd(pj + 4);
                            __m256d a0 = _mm256_broadcast_sd(pi + 0), a1 = _mm256_broadcast_sd(pi + 1);
                            __m256d a2 = _mm256_broadcast_sd(pi + 2), a3 = _mm256_broadcast_sd(pi + 3);
                            c00 = _mm256_fmadd_pd(a0, b0, c00); c01 = _mm256_fmadd_pd(a0, b1, c01);
                            c10 = _mm256_fmadd_pd(a1, b0, c10); c11 = _mm256_fmadd_pd(a1, b1, c11);
                            c20 = _mm256_fmadd_pd(a2, b0, c20); c21 = _mm256_fmadd_pd(a2, b1, c21);
                            c30 = _mm256_fmadd_pd(a3, b0, c30); c31 = _mm256_fmadd_pd(a3, b1, c31);
                            pi += dim; pj += dim;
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
                        const double *Bi = B + (size_t)(i + ii) * K + k;
                        double *Cii = C + (size_t)(i + ii) * dim;
                        int jj_max = (j_diag <= i + ii + 1) ? j_diag : (i + ii + 1);
                        for (int jj = j; jj < jj_max; jj++) {
                            const double *Bj = B + (size_t)jj * K + k;
                            double s = 0.0;
                            for (int t = 0; t < kb; t++) s += Bi[t] * Bj[t];
                            Cii[jj] -= s;
                        }
                    }
                } else {
                    for (int ii = 0; ii < ib; ii++) {
                        const double *Bi = B + (size_t)(i + ii) * K + k;
                        double *Cii = C + (size_t)(i + ii) * dim;
                        int jj_max = (j_end <= i + ii + 1) ? j_end : (i + ii + 1);
                        for (int jj = jb; jj < jj_max; jj++) {
                            const double *Bj = B + (size_t)jj * K + k;
                            double s = 0.0;
                            for (int t = 0; t < kb; t++) s += Bi[t] * Bj[t];
                            Cii[jj] -= s;
                        }
                    }
                }
            }
        }
    }
    free(P);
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
static int cholesky_avx2(double *A, int N, int NB) {
    double *P = aligned_alloc(32, (size_t)NB * N * sizeof(double));
    for (int k = 0; k < N; k += NB) {
        int kb = (N - k < NB) ? (N - k) : NB;
        if (!chol_panel(A, N, k, kb)) { free(P); return 0; }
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
        for (int i = 0; i < rem; i++) {
            const double *Li = A + (size_t)(i0 + i) * N + k;
            for (int t = 0; t < kb; t++) P[(size_t)t * rem + i] = Li[t];
        }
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
                        const double *pi = P + i, *pj = P + j;
                        for (int t = 0; t < kb; t++) {
                            __m256d b0 = _mm256_loadu_pd(pj), b1 = _mm256_loadu_pd(pj + 4);
                            __m256d a0 = _mm256_broadcast_sd(pi + 0), a1 = _mm256_broadcast_sd(pi + 1);
                            __m256d a2 = _mm256_broadcast_sd(pi + 2), a3 = _mm256_broadcast_sd(pi + 3);
                            c00 = _mm256_fmadd_pd(a0, b0, c00); c01 = _mm256_fmadd_pd(a0, b1, c01);
                            c10 = _mm256_fmadd_pd(a1, b0, c10); c11 = _mm256_fmadd_pd(a1, b1, c11);
                            c20 = _mm256_fmadd_pd(a2, b0, c20); c21 = _mm256_fmadd_pd(a2, b1, c21);
                            c30 = _mm256_fmadd_pd(a3, b0, c30); c31 = _mm256_fmadd_pd(a3, b1, c31);
                            pi += rem; pj += rem;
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
                    int j_diag = (j_end <= i + 4) ? j_end : (i + 4);
                    for (int ii = 0; ii < 4; ii++) {
                        const double *Li = A + (size_t)(i0 + i + ii) * N + k;
                        double *Aii = A + (size_t)(i0 + i + ii) * N + i0;
                        int jj_max = (j_diag <= i + ii + 1) ? j_diag : (i + ii + 1);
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
    double c = 61.0;
    int N_mid = 300;
    int N_tops[] = {5260, 8670};
    double mu2s[] = {1.50, 2.00};
    for (int ti = 0; ti < 2; ti++) {
        int N_top = N_tops[ti];
        double mu2 = mu2s[ti];
        int Z2 = 2 * N_top;
        int dim = N_top - N_mid;
        int K_ex = Z2 - N_top;
        double t0 = wall_sec();
        double *S = malloc((Z2 + 1) * sizeof(double));
        double *D = malloc((Z2 + 1) * sizeof(double));
        compute_SD(c, Z2, S, D);

        double *B = aligned_alloc(32, ((size_t)dim * K_ex * sizeof(double) + 31) & ~31ULL);
        double *BB = aligned_alloc(32, ((size_t)dim * dim * sizeof(double) + 31) & ~31ULL);
        double *C = aligned_alloc(32, ((size_t)dim * dim * sizeof(double) + 31) & ~31ULL);
        for (int i = 0; i < dim; i++) {
            int m = N_mid + 1 + i;
            double *Bi = B + (size_t)i * K_ex;
            for (int j = 0; j < K_ex; j++) {
                int n = N_top + 1 + j;
                double sgn = ((n - m) & 1) ? -1.0 : 1.0;
                Bi[j] = -2.0 * sgn * (m * S[m] - n * S[n]) / (M_PI * ((double)n * n - (double)m * m));
            }
        }
        memset(BB, 0, (size_t)dim * dim * sizeof(double));
        /* syrk_sub_avx2 subtracts B*B^T from BB, so negate after or use -BB */
        syrk_sub_avx2(BB, dim, B, K_ex); /* BB lower now holds -B*B^T */
        double t1 = wall_sec();
        double mus[] = {0.80, 0.90, 1.00, 1.05, 1.10, 1.15, 1.20};
        for (int mi = 0; mi < 7; mi++) {
            double mu = mus[mi];
            double inv_gap = 1.0 / (mu2 - mu);
            for (int i = 0; i < dim; i++) {
                int n = N_mid + 1 + i;
                C[(size_t)i * dim + i] = D[n] + S[n] / (M_PI * n) - mu + inv_gap * BB[(size_t)i * dim + i];
                for (int j = 0; j < i; j++) {
                    int m = N_mid + 1 + j;
                    double sgn = ((n - m) & 1) ? -1.0 : 1.0;
                    C[(size_t)i * dim + j] = -2.0 * sgn * (m * S[m] - n * S[n]) / (M_PI * ((double)n * n - (double)m * m))
                                             + inv_gap * BB[(size_t)i * dim + j];
                }
            }
            int pd = cholesky_avx2(C, dim, 128);
            printf("c=61 EVEN N_top=%d mu2=%.2f mu=%.2f: PD=%s (setup=%.1fs)\n",
                   N_top, mu2, mu, pd ? "YES" : "NO", t1 - t0);
            fflush(stdout);
        }
        free(B); free(BB); free(C); free(S); free(D);
    }
    return 0;
}

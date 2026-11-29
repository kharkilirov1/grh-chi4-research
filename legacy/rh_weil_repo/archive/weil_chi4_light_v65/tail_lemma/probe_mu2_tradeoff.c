#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

static const double B2k[] = {
    1.0/6.0, -1.0/30.0, 1.0/42.0, -1.0/30.0, 5.0/66.0, -691.0/2730.0, 7.0/6.0
};
static void c_psi01(double x, double y, double *re0, double *im0, double *re1, double *im1) {
    double complex z = x + I * y;
    double complex acc0 = 0.0, acc1 = 0.0;
    while (creal(z) < 16.0) {
        double complex invz = 1.0 / z; acc0 -= invz; acc1 += invz * invz; z += 1.0;
    }
    double complex logz = clog(z), invz = 1.0 / z, invz2 = invz * invz, pow_inv = invz2;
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
        int p = primes[i]; if ((double)p > c) break;
        double lp = log((double)p); long long pk = p; int m = 1, cp = chi4(p), cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) { pp[cnt].pk = (int)pk; pp[cnt].y = m*lp; pp[cnt].W = lp*cpm/sqrt((double)pk); cnt++; }
            pk *= p; m++; cpm *= cp;
        }
    }
    return cnt;
}
static void compute_SD(double c, int Nmax, double *S, double *D) {
    double a = 0.5 * log(c), two_a = 2.0 * a;
    PrimePower pp[64]; int npp = get_pp(c, pp, 64);
    int J = 60; double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) { alphas[j] = 2.0 * j + 1.5; c_pows[j] = exp(-alphas[j] * two_a); }
    double log4pi = log(4.0 / M_PI);
    S[0] = 0.0; D[0] = 0.0;
    for (int m = 1; m <= Nmax; m++) {
        double wm = m * M_PI / a, wm2 = wm * wm;
        double r0, i0, r1, i1; c_psi01(0.75, 0.5 * wm, &r0, &i0, &r1, &i1);
        double ts = 0.0, tc = 0.0;
        for (int j = 0; j < J; j++) {
            double al = alphas[j], al2 = al * al, denom = al2 + wm2;
            ts += c_pows[j] * wm / denom; tc += c_pows[j] * (al2 - wm2) / (denom * denom);
        }
        double am = 0.5 * i0 - ts, diag_arch = log4pi + r0 + r1 / (4.0 * a) - tc / a;
        double sm_P = 0.0, diag_P = 0.0;
        for (int k = 0; k < npp; k++) {
            double ang = wm * pp[k].y;
            sm_P += pp[k].W * sin(ang); diag_P += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(ang);
        }
        S[m] = am + sm_P; D[m] = diag_arch - diag_P;
    }
}
static int chol_panel(double *A, int lda, int n0, int bs) {
    for (int i = 0; i < bs; i++) {
        double *Ai = A + (size_t)(n0 + i) * lda + n0;
        for (int j = 0; j < i; j++) {
            double *Aj = A + (size_t)(n0 + j) * lda + n0;
            double s = Ai[j]; for (int k = 0; k < j; k++) s -= Ai[k] * Aj[k];
            Ai[j] = s / Aj[j];
        }
        double sd = Ai[i]; for (int k = 0; k < i; k++) sd -= Ai[k] * Ai[k];
        if (!(sd > 0.0)) return 0;
        Ai[i] = sqrt(sd);
    }
    return 1;
}
static void pack6_block(const double *A, int lda, int M, int kb, double *P6) {
    for (int i = 0; i + 5 < M; i += 6) {
        const double *a0 = A+(size_t)(i+0)*lda, *a1 = A+(size_t)(i+1)*lda, *a2 = A+(size_t)(i+2)*lda;
        const double *a3 = A+(size_t)(i+3)*lda, *a4 = A+(size_t)(i+4)*lda, *a5 = A+(size_t)(i+5)*lda;
        double *dst = P6 + (size_t)i * kb;
        for (int t = 0; t < kb; t++) { dst[0]=a0[t]; dst[1]=a1[t]; dst[2]=a2[t]; dst[3]=a3[t]; dst[4]=a4[t]; dst[5]=a5[t]; dst+=6; }
    }
}
static void pack8_block(const double *B, int ldb, int N, int kb, double *P8) {
    for (int j = 0; j + 7 < N; j += 8) {
        const double *b0 = B+(size_t)(j+0)*ldb, *b1 = B+(size_t)(j+1)*ldb, *b2 = B+(size_t)(j+2)*ldb, *b3 = B+(size_t)(j+3)*ldb;
        const double *b4 = B+(size_t)(j+4)*ldb, *b5 = B+(size_t)(j+5)*ldb, *b6 = B+(size_t)(j+6)*ldb, *b7 = B+(size_t)(j+7)*ldb;
        double *dst = P8 + (size_t)j * kb;
        for (int t = 0; t < kb; t++) { dst[0]=b0[t]; dst[1]=b1[t]; dst[2]=b2[t]; dst[3]=b3[t]; dst[4]=b4[t]; dst[5]=b5[t]; dst[6]=b6[t]; dst[7]=b7[t]; dst+=8; }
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
                    __m256d c00=_mm256_setzero_pd(), c01=_mm256_setzero_pd(), c10=_mm256_setzero_pd(), c11=_mm256_setzero_pd();
                    __m256d c20=_mm256_setzero_pd(), c21=_mm256_setzero_pd(), c30=_mm256_setzero_pd(), c31=_mm256_setzero_pd();
                    __m256d c40=_mm256_setzero_pd(), c41=_mm256_setzero_pd(), c50=_mm256_setzero_pd(), c51=_mm256_setzero_pd();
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
                    _mm256_storeu_pd(C0+j, _mm256_sub_pd(_mm256_loadu_pd(C0+j), c00)); _mm256_storeu_pd(C0+j+4, _mm256_sub_pd(_mm256_loadu_pd(C0+j+4), c01));
                    _mm256_storeu_pd(C1+j, _mm256_sub_pd(_mm256_loadu_pd(C1+j), c10)); _mm256_storeu_pd(C1+j+4, _mm256_sub_pd(_mm256_loadu_pd(C1+j+4), c11));
                    _mm256_storeu_pd(C2+j, _mm256_sub_pd(_mm256_loadu_pd(C2+j), c20)); _mm256_storeu_pd(C2+j+4, _mm256_sub_pd(_mm256_loadu_pd(C2+j+4), c21));
                    _mm256_storeu_pd(C3+j, _mm256_sub_pd(_mm256_loadu_pd(C3+j), c30)); _mm256_storeu_pd(C3+j+4, _mm256_sub_pd(_mm256_loadu_pd(C3+j+4), c31));
                    _mm256_storeu_pd(C4+j, _mm256_sub_pd(_mm256_loadu_pd(C4+j), c40)); _mm256_storeu_pd(C4+j+4, _mm256_sub_pd(_mm256_loadu_pd(C4+j+4), c41));
                    _mm256_storeu_pd(C5+j, _mm256_sub_pd(_mm256_loadu_pd(C5+j), c50)); _mm256_storeu_pd(C5+j+4, _mm256_sub_pd(_mm256_loadu_pd(C5+j+4), c51));
                }
                int j_diag = (j_end <= i + 6) ? j_end : (i + 6);
                for (int ii = 0; ii < 6; ii++) {
                    const double *Bi = P_src + (size_t)(i + ii) * ldp; double *Cii = C + (size_t)(i + ii) * ldc;
                    int jj_max = (j_diag <= i + ii + 1) ? j_diag : (i + ii + 1);
                    for (int jj = j; jj < jj_max; jj++) {
                        const double *Bj = P_src + (size_t)jj * ldp; double s = 0.0;
                        for (int t = 0; t < kb; t++) s += Bi[t] * Bj[t];
                        Cii[jj] -= s;
                    }
                }
            }
            for (; i < i_end; i++) {
                const double *Bi = P_src + (size_t)i * ldp; double *Cii = C + (size_t)i * ldc;
                int jj_max = (j_end <= i + 1) ? j_end : (i + 1);
                for (int jj = jb; jj < jj_max; jj++) {
                    const double *Bj = P_src + (size_t)jj * ldp; double s = 0.0;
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
        int rem = N - (k + kb); if (rem <= 0) break;
        int i0 = k + kb;
        for (int i = i0; i < N; i++) {
            double *Ai = A + (size_t)i * N + k;
            for (int j = 0; j < kb; j++) {
                const double *Lj = A + (size_t)(k + j) * N + k;
                double s = Ai[j]; for (int t = 0; t < j; t++) s -= Ai[t] * Lj[t];
                Ai[j] = s / Lj[j];
            }
        }
        syrk_panel_6x8(A + (size_t)i0 * N + i0, N, A + (size_t)i0 * N + k, N, rem, kb, P6, P8);
    }
    free(P6); free(P8); return 1;
}

int main(void) {
    /* Test c=45 ODD with mu2 = 1.25, 1.35, 1.50 */
    double c = 45.0;
    int N_mid = 300;
    /* From earlier: Bw(45) ~ 5.747, a=1.9033 => N_top(mu2) ~ (a/2)*exp(pi/2 + 5.747 + mu2) */
    int N_tops[] = {5560, 6460};
    double mu2s[] = {1.35, 1.50};
    for (int ti = 0; ti < 2; ti++) {
        int N_top = N_tops[ti];
        double mu2 = mu2s[ti];
        int Z2 = (int)(1.5 * N_top);
        int dim = N_top - N_mid, K_ex = Z2 - N_top;
        double *S = malloc((Z2 + 1) * sizeof(double)), *D = malloc((Z2 + 1) * sizeof(double));
        compute_SD(c, Z2, S, D);
        double *B = aligned_alloc(32, ((size_t)dim * K_ex * sizeof(double) + 31) & ~31ULL);
        double *BB = aligned_alloc(32, ((size_t)dim * dim * sizeof(double) + 31) & ~31ULL);
        double *C = aligned_alloc(32, ((size_t)dim * dim * sizeof(double) + 31) & ~31ULL);
        for (int i = 0; i < dim; i++) {
            int m = N_mid + 1 + i; double *Bi = B + (size_t)i * K_ex;
            for (int j = 0; j < K_ex; j++) {
                int n = N_top + 1 + j; double sgn = ((n - m) & 1) ? -1.0 : 1.0;
                Bi[j] = -2.0 * sgn * (n * S[m] - m * S[n]) / (M_PI * ((double)n * n - (double)m * m));
            }
        }
        memset(BB, 0, (size_t)dim * dim * sizeof(double));
        double *P6 = aligned_alloc(32, 128ULL * dim * sizeof(double));
        double *P8 = aligned_alloc(32, 128ULL * dim * sizeof(double));
        for (int k = 0; k < K_ex; k += 128) {
            int kb = (K_ex - k < 128) ? (K_ex - k) : 128;
            syrk_panel_6x8(BB, dim, B + k, K_ex, dim, kb, P6, P8);
        }
        free(P6); free(P8);
        double lo = 0.0, hi = mu2;
        for (int it = 0; it < 7; it++) {
            double mu = 0.5 * (lo + hi), inv_gap = 1.0 / (mu2 - mu);
            for (int i = 0; i < dim; i++) {
                int n = N_mid + 1 + i;
                C[(size_t)i * dim + i] = D[n] - S[n] / (M_PI * n) - mu + inv_gap * BB[(size_t)i * dim + i];
                for (int j = 0; j < i; j++) {
                    int m = N_mid + 1 + j; double sgn = ((n - m) & 1) ? -1.0 : 1.0;
                    C[(size_t)i * dim + j] = -2.0 * sgn * (n * S[m] - m * S[n]) / (M_PI * ((double)n * n - (double)m * m))
                                             + inv_gap * BB[(size_t)i * dim + j];
                }
            }
            if (cholesky_6x8(C, dim, 128)) lo = mu; else hi = mu;
        }
        printf("c=45 ODD N_top=%d mu2=%.2f => max_mu ~ %.4f\n", N_top, mu2, lo);
        fflush(stdout);
        free(B); free(BB); free(C); free(S); free(D);
    }
    return 0;
}

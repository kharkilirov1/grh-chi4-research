#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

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

typedef double v4d __attribute__((vector_size(32)));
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
static int try_chol(double *A, int N) {
    int NB = 128;
    for (int k = 0; k < N; k += NB) {
        int kb = (N - k < NB) ? (N - k) : NB;
        if (!chol_panel(A, N, k, kb)) return 0;
        int rem = N - (k + kb);
        if (rem <= 0) break;
        for (int i = k + kb; i < N; i++) {
            double *Ai = A + (size_t)i * N + k;
            for (int j = 0; j < kb; j++) {
                const double *Lj = A + (size_t)(k + j) * N + k;
                double s = Ai[j];
                for (int t = 0; t < j; t++) s -= Ai[t] * Lj[t];
                Ai[j] = s / Lj[j];
            }
        }
        int i_start = k + kb;
        for (int i = i_start; i < N; i += 4) {
            int ib = (N - i < 4) ? (N - i) : 4;
            if (ib == 4) {
                const double *Li0 = A + (size_t)(i + 0) * N + k;
                const double *Li1 = A + (size_t)(i + 1) * N + k;
                const double *Li2 = A + (size_t)(i + 2) * N + k;
                const double *Li3 = A + (size_t)(i + 3) * N + k;
                double *A0 = A + (size_t)(i + 0) * N;
                double *A1 = A + (size_t)(i + 1) * N;
                double *A2 = A + (size_t)(i + 2) * N;
                double *A3 = A + (size_t)(i + 3) * N;
                int j = i_start;
                for (; j + 3 < i; j += 4) {
                    const double *Lj0 = A + (size_t)(j + 0) * N + k;
                    const double *Lj1 = A + (size_t)(j + 1) * N + k;
                    const double *Lj2 = A + (size_t)(j + 2) * N + k;
                    const double *Lj3 = A + (size_t)(j + 3) * N + k;
                    v4d c0 = {0,0,0,0}, c1 = {0,0,0,0}, c2 = {0,0,0,0}, c3 = {0,0,0,0};
                    for (int t = 0; t < kb; t++) {
                        v4d lj = {Lj0[t], Lj1[t], Lj2[t], Lj3[t]};
                        c0 += Li0[t] * lj; c1 += Li1[t] * lj; c2 += Li2[t] * lj; c3 += Li3[t] * lj;
                    }
                    for (int jj = 0; jj < 4; jj++) {
                        A0[j+jj] -= c0[jj]; A1[j+jj] -= c1[jj]; A2[j+jj] -= c2[jj]; A3[j+jj] -= c3[jj];
                    }
                }
                for (int ii = 0; ii < 4; ii++) {
                    const double *Li = A + (size_t)(i + ii) * N + k;
                    double *Aii = A + (size_t)(i + ii) * N;
                    for (int jj = j; jj <= i + ii; jj++) {
                        const double *Lj = A + (size_t)jj * N + k;
                        double s = 0.0;
                        for (int t = 0; t < kb; t++) s += Li[t] * Lj[t];
                        Aii[jj] -= s;
                    }
                }
            } else {
                for (int ii = 0; ii < ib; ii++) {
                    const double *Li = A + (size_t)(i + ii) * N + k;
                    double *Aii = A + (size_t)(i + ii) * N;
                    for (int jj = i_start; jj <= i + ii; jj++) {
                        const double *Lj = A + (size_t)jj * N + k;
                        double s = 0.0;
                        for (int t = 0; t < kb; t++) s += Li[t] * Lj[t];
                        Aii[jj] -= s;
                    }
                }
            }
        }
    }
    return 1;
}

static double min_diag_block(const double *S, const double *D, int is_odd, int n0, int dim) {
    double mn = 1e9;
    for (int i = 0; i < dim; i++) {
        int n = n0 + i;
        double d = is_odd ? (D[n] - S[n]/(M_PI*n)) : (D[n] + S[n]/(M_PI*n));
        if (d < mn) mn = d;
    }
    return mn;
}

int main(void) {
    double cs[] = {28.0, 61.0};
    int N_mids[] = {200, 300};
    for (int ci = 0; ci < 2; ci++) {
        double c = cs[ci];
        int Nmax = 2500;
        double *S = malloc((Nmax+1)*sizeof(double));
        double *D = malloc((Nmax+1)*sizeof(double));
        compute_SD(c, Nmax, S, D);
        for (int ni = 0; ni < 2; ni++) {
            int N_mid = N_mids[ni];
            int dim = 800;
            double *A = aligned_alloc(32, ((size_t)dim*dim*sizeof(double) + 31) & ~31ULL);
            for (int is_odd = 1; is_odd >= 0; is_odd--) {
                double lo = 0.0, hi = min_diag_block(S, D, is_odd, N_mid+1, dim);
                for (int it = 0; it < 16; it++) {
                    double mid = 0.5*(lo+hi);
                    for (int i = 0; i < dim; i++) {
                        int n = N_mid + 1 + i;
                        A[(size_t)i*dim+i] = (is_odd ? (D[n]-S[n]/(M_PI*n)) : (D[n]+S[n]/(M_PI*n))) - mid;
                        for (int j = i+1; j < dim; j++) {
                            int m = N_mid + 1 + j;
                            double sgn = ((n-m)&1) ? -1.0 : 1.0;
                            double val = is_odd ? -2.0*sgn*(n*S[m]-m*S[n])/(M_PI*((double)n*n-(double)m*m))
                                                : -2.0*sgn*(m*S[m]-n*S[n])/(M_PI*((double)n*n-(double)m*m));
                            A[(size_t)i*dim+j] = A[(size_t)j*dim+i] = val;
                        }
                    }
                    if (try_chol(A, dim)) lo = mid; else hi = mid;
                }
                printf("c=%4.1f N_mid=%3d sector=%4s: finite_lmin([%d..%d]) ~ %.5f (min_diag=%.5f)\n",
                       c, N_mid, is_odd ? "ODD" : "EVEN", N_mid+1, N_mid+dim, lo, min_diag_block(S, D, is_odd, N_mid+1, dim));
                fflush(stdout);
            }
            free(A);
        }
        free(S); free(D);
    }
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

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

static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }
static double von_mangoldt(int n) {
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            return (n == 1) ? log((double)p) : 0.0;
        }
    }
    return (n > 1) ? log((double)n) : 0.0;
}

int main(void) {
    double cs[] = {14.0, 28.0, 61.0};
    int M = 100;
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a;
        double *S = calloc(M + 1, sizeof(double)), *D = calloc(M + 1, sizeof(double));
        int J = 60;
        double alphas[64], c_pows[64];
        for (int j = 0; j < J; j++) { alphas[j] = 2.0 * j + 1.5; c_pows[j] = exp(-alphas[j] * two_a); }
        double log4pi = log(4.0 / M_PI), r0, i0, r1, i1;
        c_psi01(0.75, 0.0, &r0, &i0, &r1, &i1);
        double tail0 = 0.0;
        for (int j = 0; j < J; j++) tail0 += c_pows[j] / (alphas[j] * alphas[j]);
        double sumP0 = 0.0;
        for (int n = 3; n <= (int)floor(c); n += 2) {
            double lam = von_mangoldt(n);
            if (lam == 0.0) continue;
            sumP0 += 2.0 * (lam * chi4(n) / sqrt((double)n)) * (1.0 - log((double)n) / two_a);
        }
        D[0] = log4pi + r0 + r1 / (4.0 * a) - tail0 / a - sumP0;
        for (int m = 1; m <= M; m++) {
            double wm = m * M_PI / a, wm2 = wm * wm;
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
            for (int n = 3; n <= (int)floor(c); n += 2) {
                double lam = von_mangoldt(n);
                if (lam == 0.0) continue;
                double W = lam * chi4(n) / sqrt((double)n), y = log((double)n);
                sm_P += W * sin(wm * y);
                diag_P += 2.0 * W * (1.0 - y / two_a) * cos(wm * y);
            }
            S[m] = am + sm_P; D[m] = diag_arch - diag_P;
        }
        /* Check Cholesky on even (size M+1) and odd (size M) */
        for (int is_odd = 0; is_odd <= 1; is_odd++) {
            int K = is_odd ? M : (M + 1);
            double *A = calloc((size_t)K * K, sizeof(double));
            if (!is_odd) {
                A[0] = D[0];
                for (int n = 1; n <= M; n++) {
                    double sgn_n = (n & 1) ? -1.0 : 1.0;
                    A[n] = A[n * K] = -sgn_n * sqrt(2.0) * S[n] / (M_PI * n);
                    A[n * K + n] = D[n] + S[n] / (M_PI * n);
                    for (int m = n + 1; m <= M; m++) {
                        double sgn = ((n - m) & 1) ? -1.0 : 1.0;
                        A[n * K + m] = A[m * K + n] = -2.0 * sgn * ((double)m*S[m] - (double)n*S[n]) / (M_PI * ((double)n*n - (double)m*m));
                    }
                }
            } else {
                for (int n = 1; n <= M; n++) {
                    A[(n-1)*K + (n-1)] = D[n] - S[n] / (M_PI * n);
                    for (int m = n + 1; m <= M; m++) {
                        double sgn = ((n - m) & 1) ? -1.0 : 1.0;
                        A[(n-1)*K + (m-1)] = A[(m-1)*K + (n-1)] = -2.0 * sgn * ((double)n*S[m] - (double)m*S[n]) / (M_PI * ((double)n*n - (double)m*m));
                    }
                }
            }
            /* Reverse Cholesky at shift=0 */
            double *L = calloc((size_t)K * K, sizeof(double));
            int ok = 1;
            for (int i = 0; i < K && ok; i++) {
                double sd = A[(K-1-i)*K + (K-1-i)];
                for (int j = 0; j < i; j++) {
                    double s = A[(K-1-i)*K + (K-1-j)];
                    for (int k = 0; k < j; k++) s -= L[i*K+k] * L[j*K+k];
                    double lij = s / L[j*K+j];
                    L[i*K+j] = lij;
                    sd -= lij * lij;
                }
                if (!(sd > 0)) { ok = 0; printf("c=%.1f %s fail at rev i=%d: sd=%.3e\n", c, is_odd?"ODD":"EVEN", i, sd); }
                else L[i*K+i] = sqrt(sd);
            }
            if (ok) {
                /* Compute min eig bound via 1/||L^{-1}||_F^2 and inverse iteration for true lam0 */
                double *x = calloc(K, sizeof(double)), *y = calloc(K, sizeof(double));
                x[K-1] = 1.0;
                double ray = 0.0;
                for (int it = 0; it < 20; it++) {
                    /* Solve L y = x (in rev coords) */
                    for (int i = 0; i < K; i++) {
                        double s = x[i];
                        for (int k = 0; k < i; k++) s -= L[i*K+k] * y[k];
                        y[i] = s / L[i*K+i];
                    }
                    /* Solve L^T x_new = y */
                    for (int i = K-1; i >= 0; i--) {
                        double s = y[i];
                        for (int k = i+1; k < K; k++) s -= L[k*K+i] * x[k];
                        x[i] = s / L[i*K+i];
                    }
                    double nrm = 0; for (int i = 0; i < K; i++) nrm += x[i]*x[i]; nrm = sqrt(nrm);
                    for (int i = 0; i < K; i++) x[i] /= nrm;
                    /* Rayleigh quotient */
                    double num = 0;
                    for (int i = 0; i < K; i++) {
                        double row = 0;
                        for (int j = 0; j < K; j++) row += A[(K-1-i)*K + (K-1-j)] * x[j];
                        num += x[i] * row;
                    }
                    ray = num;
                }
                printf("c=%.1f %-4s lam0 = %.12e\n", c, is_odd?"ODD":"EVEN", ray);
                free(x); free(y);
            }
            free(A); free(L);
        }
        free(S); free(D);
    }
    return 0;
}

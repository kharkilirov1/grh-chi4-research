#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }
static int mobius(int n) {
    int mu = 1;
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            if ((n / p) % p == 0) return 0;
            mu = -mu; n /= p;
        }
    }
    if (n > 1) mu = -mu;
    return mu;
}

static void sym_eig_minmax(const double *A_in, int K, double *out_min, double *out_max) {
    double *B = malloc((size_t)K * K * sizeof(double));
    memcpy(B, A_in, (size_t)K * K * sizeof(double));
    double *v = malloc(K * sizeof(double)), *p = malloc(K * sizeof(double));
    double *d = malloc(K * sizeof(double)), *e = malloc(K * sizeof(double));
    for (int k = 0; k < K - 2; k++) {
        double *Bk = B + (size_t)k * K;
        double sigma = 0.0;
        for (int i = k + 1; i < K; i++) sigma += Bk[i] * Bk[i];
        if (sigma < 1e-30) { e[k] = 0.0; continue; }
        double alpha = sqrt(sigma);
        if (Bk[k + 1] > 0.0) alpha = -alpha;
        e[k] = alpha;
        double v1 = Bk[k + 1] - alpha, v_norm2 = sigma - Bk[k + 1] * Bk[k + 1] + v1 * v1;
        double beta = 2.0 / v_norm2;
        v[k + 1] = v1;
        for (int i = k + 2; i < K; i++) v[i] = Bk[i];
        for (int i = k + 1; i < K; i++) {
            const double *Bi = B + (size_t)i * K;
            double s = 0.0;
            for (int j = k + 1; j < K; j++) s += Bi[j] * v[j];
            p[i] = beta * s;
        }
        double dot_pv = 0.0;
        for (int i = k + 1; i < K; i++) dot_pv += p[i] * v[i];
        double gamma = 0.5 * beta * dot_pv;
        for (int i = k + 1; i < K; i++) p[i] -= gamma * v[i];
        for (int i = k + 1; i < K; i++) {
            double *Bi = B + (size_t)i * K;
            double vi = v[i], pi = p[i];
            for (int j = k + 1; j < K; j++) Bi[j] -= vi * p[j] + pi * v[j];
        }
    }
    if (K >= 2) e[K - 2] = B[(size_t)(K - 2) * K + (K - 1)];
    for (int i = 0; i < K; i++) d[i] = B[(size_t)i * K + i];
    double lo = 1e30, hi = -1e30;
    for (int i = 0; i < K; i++) {
        double r = (i > 0 ? fabs(e[i - 1]) : 0.0) + (i < K - 1 ? fabs(e[i]) : 0.0);
        if (d[i] - r < lo) lo = d[i] - r;
        if (d[i] + r > hi) hi = d[i] + r;
    }
    double a0 = lo, b0 = hi;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (a0 + b0);
        int neg = 0;
        double u = d[0] - mid;
        if (u <= 0.0) neg++;
        for (int i = 1; i < K; i++) {
            if (fabs(u) < 1e-30) u = (u >= 0 ? 1e-30 : -1e-30);
            u = (d[i] - mid) - (e[i - 1] * e[i - 1]) / u;
            if (u <= 0.0) neg++;
        }
        if (neg == 0) a0 = mid; else b0 = mid;
    }
    *out_min = 0.5 * (a0 + b0);
    a0 = lo; b0 = hi;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (a0 + b0);
        int neg = 0;
        double u = d[0] - mid;
        if (u <= 0.0) neg++;
        for (int i = 1; i < K; i++) {
            if (fabs(u) < 1e-30) u = (u >= 0 ? 1e-30 : -1e-30);
            u = (d[i] - mid) - (e[i - 1] * e[i - 1]) / u;
            if (u <= 0.0) neg++;
        }
        if (neg < K) a0 = mid; else b0 = mid;
    }
    *out_max = 0.5 * (a0 + b0);
    free(B); free(v); free(p); free(d); free(e);
}

int main(void) {
    /* Check L_c + L_c^* and B_c + B_c^* on the spatial grid N=500 (piecewise constant L^2[-a,a], exact shifts!)
       AND check the damped symbol 2 sum (1 - log n / (2a)) chi4(n)/sqrt(n) cos(xi log n) */
    double cs[] = {14.0, 28.0, 36.0, 61.0, 100.0};
    int N = 400;
    double *LplusL = malloc((size_t)N * N * sizeof(double));
    double *BplusB = malloc((size_t)N * N * sizeof(double));

    for (int ci = 0; ci < 5; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a, h = two_a / N;
        int c_int = (int)floor(c);
        memset(LplusL, 0, (size_t)N * N * sizeof(double));
        memset(BplusB, 0, (size_t)N * N * sizeof(double));
        for (int n = 1; n <= c_int; n += 2) {
            double cl = chi4(n) / sqrt((double)n);
            int mu = mobius(n);
            double cb = mu * cl;
            double shift = log((double)n) / h;
            int k0 = (int)floor(shift);
            double frac = shift - k0;
            for (int i = 0; i < N; i++) {
                int j1 = i - k0, j2 = i - k0 - 1;
                if (j1 >= 0 && j1 < N) {
                    LplusL[i * N + j1] += cl * (1.0 - frac);
                    LplusL[j1 * N + i] += cl * (1.0 - frac);
                    if (mu != 0) {
                        BplusB[i * N + j1] += cb * (1.0 - frac);
                        BplusB[j1 * N + i] += cb * (1.0 - frac);
                    }
                }
                if (j2 >= 0 && j2 < N) {
                    LplusL[i * N + j2] += cl * frac;
                    LplusL[j2 * N + i] += cl * frac;
                    if (mu != 0) {
                        BplusB[i * N + j2] += cb * frac;
                        BplusB[j2 * N + i] += cb * frac;
                    }
                }
            }
        }
        double lmin, lmax, bmin, bmax;
        sym_eig_minmax(LplusL, N, &lmin, &lmax);
        sym_eig_minmax(BplusB, N, &bmin, &bmax);

        /* Also check damped symbol on R: L_damp(xi) = 2 sum_{n<=c} (1 - log n / (2a)) chi4(n)/sqrt(n) cos(xi log n) */
        double min_ldamp = 1e30, min_bdamp = 1e30;
        for (int k = 0; k <= 50000; k++) {
            double xi = k * 0.02;
            double ld = 0.0, bd = 0.0;
            for (int n = 1; n <= c_int; n += 2) {
                double w = 2.0 * (1.0 - log((double)n) / two_a) * (chi4(n) / sqrt((double)n)) * cos(xi * log((double)n));
                if (n == 1) w = 2.0;
                ld += w;
                bd += mobius(n) * w;
            }
            if (ld < min_ldamp) min_ldamp = ld;
            if (bd < min_bdamp) min_bdamp = bd;
        }
        printf("c=%5.1f: grid eig(L+L^*)=[%+.5f,%+.5f] (damp sym min=%+.5f) | grid eig(B+B^*)=[%+.5f,%+.5f] (damp sym min=%+.5f)\n",
               c, lmin, lmax, min_ldamp, bmin, bmax, min_bdamp);
    }
    free(LplusL); free(BplusB);
    return 0;
}

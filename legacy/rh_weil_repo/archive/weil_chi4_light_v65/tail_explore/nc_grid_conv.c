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
    /* Wait: why did L_c + L_c^* stay > 0 even at c=300 on the grid?!
       Let's check if it stays > 0 at c=1000, or if it's ONLY because linear interpolation / grid size N=400 smoothes high frequencies!
       Let's test N=400 vs N=1200 AND test exact indicator shifts (nearest grid point) at c=61 and c=100! */
    double cs[] = {61.0, 100.0};
    int Ns[] = {400, 800, 1200};
    for (int ci = 0; ci < 2; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a;
        int c_int = (int)floor(c);
        for (int ni = 0; ni < 3; ni++) {
            int N = Ns[ni];
            double h = two_a / N;
            double *LplusL = calloc((size_t)N * N, sizeof(double));
            for (int n = 1; n <= c_int; n += 2) {
                double cl = chi4(n) / sqrt((double)n);
                int k0 = (int)llround(log((double)n) / h);
                for (int i = 0; i < N; i++) {
                    int j = i - k0;
                    if (j >= 0 && j < N) {
                        LplusL[i * N + j] += cl;
                        LplusL[j * N + i] += cl;
                    }
                }
            }
            double lmin, lmax;
            sym_eig_minmax(LplusL, N, &lmin, &lmax);
            printf("c=%5.1f, N=%4d (nearest shift): eig(L+L^*) = [%+.5f, %+.5f]\n", c, N, lmin, lmax);
            free(LplusL);
        }
    }
    return 0;
}

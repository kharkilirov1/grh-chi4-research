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

static double exact_Tn_elem(int n_int, double a, int M, int row, int col) {
    double y = log((double)n_int);
    if (y >= 2.0 * a) return 0.0;
    int is_odd_r = (row > M);
    int kr = (row == 0) ? 0 : (is_odd_r ? (row - M) : row);
    int is_odd_c = (col > M);
    int kc = (col == 0) ? 0 : (is_odd_c ? (col - M) : col);
    double L = 2.0 * a - y, halfL = 0.5 * L, mid = 0.5 * y;
    double norm = 1.0 / a;
    if (kr == 0) norm *= -1.0 / sqrt(2.0);
    if (kc == 0) norm *= -1.0 / sqrt(2.0);
    double wc = kc * M_PI / a, wr = kr * M_PI / a;
    #define INT_COS(A, B) ( (fabs(A) < 1e-13) ? (L * cos(B)) : (2.0 * sin((A)*halfL) * cos((A)*mid + (B)) / (A)) )
    #define INT_SIN(A, B) ( (fabs(A) < 1e-13) ? (L * sin(B)) : (2.0 * sin((A)*halfL) * sin((A)*mid + (B)) / (A)) )
    double val = 0.0;
    if (!is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_COS(wc + wr, -wc * y) + INT_COS(wc - wr, -wc * y));
    } else if (!is_odd_c && is_odd_r) {
        val = 0.5 * (INT_SIN(wr + wc, -wc * y) + INT_SIN(wr - wc, +wc * y));
    } else if (is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_SIN(wc + wr, -wc * y) + INT_SIN(wc - wr, -wc * y));
    } else {
        val = 0.5 * (INT_COS(wc - wr, -wc * y) - INT_COS(wc + wr, -wc * y));
    }
    return norm * val;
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
    /* Let's check:
       1. In continuous L^2[-a,a] at c=61, for a wavepacket f(t) = cos(364.36 * t) * g(t) where g is localized on [-0.15, 0.15] (or full [-a,a]):
          Why did Fourier M=350 (which includes omega=364.36!) STILL give eig(L+L^*) = +0.11258 > 0 at c=61,
          whereas Re(L_c(1/2 + i * 364.36)) = -1.288?!
          LET'S CHECK < (L_c + L_c^*) f, f > / ||f||^2 for f(t) = cos(364.36 * t) on [-a, a]!!
       2. Also check c=100 in Fourier M=250! */
    double cs[] = {61.0, 100.0};
    for (int ci = 0; ci < 2; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a;
        int c_int = (int)floor(c);
        double xi_best = 0.0, min_rq = 1e30;
        for (int k = 0; k <= 50000; k++) {
            double xi = k * 0.02;
            /* Exact Rayleigh quotient of f(t) = e^{i xi t} on [-a, a]:
               <L_c f, f> / ||f||^2 = sum_{n<=c} chi4(n)/sqrt(n) * (1 - log n/(2a)) * e^{-i xi log n}
               Wait: <L_c f, f> + <L_c^* f, f> = 2 * sum_{n<=c} (1 - log n/(2a)) chi4(n)/sqrt(n) cos(xi log n) !
               WAIT: Earlier in nc_spatial.c we printed EXACTLY that damped symbol:
                 c=61: damp sym min = +0.17101!
                 c=100: damp sym min = -0.00972!
               Aha!! For c=61, even on L^2[-a,a], the damped symbol of L_c + L_c^* is >= +0.17101 on [0, 1000]!!
               Wait: what if f(t) is supported on a subinterval [-eps, eps]? No, on [-eps, eps] only n <= e^{2 eps} fit, where Re L is near 2!
               Wait: what about M=250 at c=100? Let's check! */
            double ld = 0.0;
            for (int n = 1; n <= c_int; n += 2) {
                double w = 2.0 * (1.0 - log((double)n) / two_a) * (chi4(n) / sqrt((double)n)) * cos(xi * log((double)n));
                if (n == 1) w = 2.0;
                ld += w;
            }
            if (ld < min_rq) { min_rq = ld; xi_best = xi; }
        }
        printf("c=%5.1f: min_xi < (L+L^*) e^{i xi t}, e^{i xi t} > = %+.5f at xi=%.2f\n", c, min_rq, xi_best);

        int M = 250, N = 2 * M + 1;
        double *LplusL = calloc((size_t)N * N, sizeof(double));
        double *BplusB = calloc((size_t)N * N, sizeof(double));
        for (int n = 1; n <= c_int; n += 2) {
            double cl = chi4(n) / sqrt((double)n);
            int mu = mobius(n);
            double cb = mu * cl;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double t = exact_Tn_elem(n, a, M, i, j);
                    LplusL[i * N + j] += cl * t;
                    LplusL[j * N + i] += cl * t;
                    if (mu != 0) {
                        BplusB[i * N + j] += cb * t;
                        BplusB[j * N + i] += cb * t;
                    }
                }
            }
        }
        double lmin, lmax, bmin, bmax;
        sym_eig_minmax(LplusL, N, &lmin, &lmax);
        sym_eig_minmax(BplusB, N, &bmin, &bmax);
        printf("c=%5.1f, M=%d (omega_max=%.1f): eig(L+L^*)=[%+.5f,%+.5f], eig(B+B^*)=[%+.5f,%+.5f]\n",
               c, M, M * M_PI / a, lmin, lmax, bmin, bmax);
        free(LplusL); free(BplusB);
    }
    return 0;
}

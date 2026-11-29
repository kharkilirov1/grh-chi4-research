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
static double von_mangoldt(int n) {
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            return (n == 1) ? log((double)p) : 0.0;
        }
    }
    return (n > 1) ? log((double)n) : 0.0;
}

static void c_psi01(double x, double y, double *re0, double *im0, double *re1, double *im1) {
    static const double B2k[] = {
        1.0/6.0, -1.0/30.0, 1.0/42.0, -1.0/30.0, 5.0/66.0, -691.0/2730.0, 7.0/6.0
    };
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

/* Exact kernel of P_c on L^2[-a, a] discretized by N equal bins on [-a, a]:
   WAIT A SECOND!
   On L^2[-a, a], (P_c f)(t) = sum_{p^k <= c} W_{p^k} (f(t - y_k) + f(t + y_k)) !
   This is a sparse operator! At each t in [-a, a], it only connects t to t +- log(p^k)!
   Wait: for ANY prime power shifts, if we discretize [-a, a] into N = 1200 bins (t_j = -a + (j+0.5)*h),
   we can test ANY operator factorization / resolvent / SOS / eigenvalue on the FULL operator Q_c or P_c on L^2[-a, a]!
   Wait: let's also check what the EXACT operator norm ||P_c||_{L^2[-a, a]} is on the piecewise-constant grid N=2000!
   Wait: why did ||P_c||_2 equal 4.6634 on [1001, 1800] at c=61 in arch_prime_split.c?
   Let's check BOTH ||P_c||_{L^2[-a,a]} (on the whole space!) AND ||P_c|| on high-frequency modes!
*/
int main(void) {
    double cs[] = {14.0, 28.0, 61.0};
    int N = 1200;
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a;
        double h = two_a / N;
        int c_int = (int)floor(c);

        /* Build P_c on grid of N bins (using linear interpolation for shifts so it's symmetric!) */
        double *P = calloc((size_t)N * N, sizeof(double));
        for (int n = 3; n <= c_int; n += 2) {
            double lam = von_mangoldt(n);
            if (lam == 0.0) continue;
            double W = lam * chi4(n) / sqrt((double)n);
            double y = log((double)n);
            double shift = y / h;
            int k0 = (int)floor(shift);
            double frac = shift - k0;
            for (int i = 0; i < N; i++) {
                /* T_n: j = i - shift */
                int j1 = i - k0, j2 = i - k0 - 1;
                if (j1 >= 0 && j1 < N) {
                    P[(size_t)i * N + j1] += W * (1.0 - frac);
                    P[(size_t)j1 * N + i] += W * (1.0 - frac);
                }
                if (j2 >= 0 && j2 < N) {
                    P[(size_t)i * N + j2] += W * frac;
                    P[(size_t)j2 * N + i] += W * frac;
                }
            }
        }
        /* Power iteration for ||P_c||_2 on L^2[-a, a] */
        double *v = malloc(N * sizeof(double)), *w = malloc(N * sizeof(double));
        for (int i = 0; i < N; i++) v[i] = cos(0.73 * i) + 0.5 * sin(1.19 * i);
        double nrm = 0;
        for (int it = 0; it < 40; it++) {
            double s = 0; for (int i = 0; i < N; i++) s += v[i]*v[i]; s = 1.0/sqrt(s);
            for (int i = 0; i < N; i++) v[i] *= s;
            for (int i = 0; i < N; i++) {
                double acc = 0; const double *Pi = P + (size_t)i * N;
                for (int j = 0; j < N; j++) acc += Pi[j] * v[j];
                w[i] = acc;
            }
            nrm = 0; for (int i = 0; i < N; i++) nrm += w[i]*w[i]; nrm = sqrt(nrm);
            for (int i = 0; i < N; i++) v[i] = w[i];
        }
        printf("c=%.1f: ||P_c||_{{L^2[-a,a]}} (grid N=%d) = %.4f\n", c, N, nrm);
        free(P); free(v); free(w);
    }
    return 0;
}

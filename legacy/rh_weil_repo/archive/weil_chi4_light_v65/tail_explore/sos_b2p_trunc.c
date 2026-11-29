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

int main(void) {
    double cs[] = {14.0, 28.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c);
        int c_int = (int)floor(c);

        /* Evaluate |B_c(xi)|^2 * P_damp(xi) vs D_arch(xi) * |B_c(xi)|^2 for B_c truncated to n<=c */
        double max_b2p = -1e30, min_b2p = 1e30;
        double min_b2_q = 1e30, max_b2_q = -1e30;
        double min_ratio = 1e30;
        for (int k = 0; k <= 4000; k++) {
            double xi = 1.0 + k * 0.25;
            double complex b_trunc = 0.0;
            double p_damp = 0.0;
            for (int n = 1; n <= c_int; n += 2) {
                int mu = mobius(n), ch = chi4(n);
                if (mu != 0) b_trunc += (mu * ch / sqrt((double)n)) * cexp(-I * xi * log((double)n));
                double lam = von_mangoldt(n);
                if (lam > 0) p_damp += 2.0 * (lam * ch / sqrt((double)n)) * (1.0 - log((double)n) / (2.0 * a)) * cos(xi * log((double)n));
            }
            double b2 = cabs(b_trunc) * cabs(b_trunc);
            double r0, i0, r1, i1;
            c_psi01(0.75, 0.5 * xi, &r0, &i0, &r1, &i1);
            double d_arch = log(4.0 / M_PI) + r0 + r1 / (4.0 * a);
            double val = b2 * p_damp;
            if (val > max_b2p) max_b2p = val;
            if (val < min_b2p) min_b2p = val;
            double q_b2 = b2 * (d_arch - p_damp);
            if (q_b2 < min_b2_q) min_b2_q = q_b2;
            if (q_b2 > max_b2_q) max_b2_q = q_b2;
            if (xi > 20.0 && (d_arch - p_damp) < min_ratio) min_ratio = d_arch - p_damp;
        }
        printf("c=%.1f: |B_c(xi)|^2 * P_damp(xi) in [%.4f, %.4f], |B_c|^2*(D_arch-P_damp) in [%.4f, %.4f], min_{xi>20}(D_arch-P_damp)=%.4f\n",
               c, min_b2p, max_b2p, min_b2_q, max_b2_q, min_ratio);
    }
    return 0;
}

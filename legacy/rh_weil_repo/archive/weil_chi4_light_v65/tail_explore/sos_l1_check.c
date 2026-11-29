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
    /* Let's check:
       1) On L^2[-a, a], what is the EXACT operator norm and spectrum of
          Q_c, A_c, P_c, B^* Q_c B, B^{-1} Q_c (B^{-1})^*, and ALSO:
          What if we test on a high-precision grid or larger Fourier basis M=300?
       2) Wait: WHY did we check min(|B|^2 D_arch + 2 Re(B^* dB)) above and get -1.72?!
          WAIT A SECOND!
          In the scalar symbol calculation on R:
          On R, T_n has symbol e^{-i xi log n} (commutes with T_m^*!).
          Wait: on R, M_t is i d/dxi, which DOES NOT commute with B(xi)!
          In sos_symbol_identity.c, I replaced [M_t, B] with sum mu chi4 (log n) n^{-1/2} e^{-i xi log n},
          WHICH IS TRUE: [M_t, B] has symbol sum mu chi4 (log n) n^{-1/2} e^{-i xi log n} = + i B'(xi) (Wait: d/dxi e^{-i xi log n} = -i log n e^{-i xi log n}, so +i d/dxi gives +(log n) e^{-i xi log n}!).
          WAIT A SECOND!
          Let's check the sign!
          In sos_symbol_identity.c:
          B^*(xi) P_c(xi) B(xi) = - 2 Re( conj(B(xi)) * [M_t, B](xi) )  ON [-a,a],
          Wait: ON R, does B_trunc(xi) * Binv_trunc(xi) equal 1?
          NO!! On R, T_n does NOT vanish for n > c!!
          On R, B_trunc(xi) * Binv_trunc(xi) != 1 (there are cross-terms mn > c)!
          Let's check what happens on [-a, a] vs R, AND let's check:
          On L^2[-a, a], B * B^{-1} = I IS EXACT!
          Wait: WHY did B^T Q_c B on L^2[-a, a] (subspace [40..140] at c=61) have min_eig = +0.0648 (POSITIVE!)
          while on R, |B(xi)|^2 D_arch + 2 Re(conj(B) dB) was -1.7203?!
          Let's check the EXACT Fourier symbol of P_c on [-a,a] vs R, AND let's check ALL algebraic/SOS identities!
    */
    double cs[] = {14.0, 28.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c);
        int c_int = (int)floor(c);
        /* Check the L^1 norm of B, Binv, [M_t, B] vs operator norm on L^2[-a,a],
           AND check the Gram / SOS representation of B^* B, etc.!
        */
        double l1_B = 0, l1_Binv = 0, l1_dB = 0, l1_P = 0;
        for (int n = 1; n <= c_int; n += 2) {
            int ch = chi4(n), mu = mobius(n);
            double lam = von_mangoldt(n);
            double lgn = log((double)n);
            l1_Binv += fabs((double)ch) / sqrt((double)n);
            l1_B += fabs((double)(mu * ch)) / sqrt((double)n);
            l1_dB += fabs((double)(mu * ch)) * lgn / sqrt((double)n);
            if (lam > 0) l1_P += 2.0 * lam * (1.0 - lgn / (2.0 * a)) / sqrt((double)n);
        }
        printf("c=%.1f: L1 norms: ||B||_1=%.3f, ||Binv||_1=%.3f, ||[Mt,B]||_1=%.3f, ||P_damp||_1=%.3f\n",
               c, l1_B, l1_Binv, l1_dB, l1_P);
    }
    return 0;
}

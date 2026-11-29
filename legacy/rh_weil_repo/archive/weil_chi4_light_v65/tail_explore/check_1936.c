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

static int get_prime_powers(double c, PrimePower *pp, int max_pp) {
    static const int primes[] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71};
    int cnt = 0;
    for (int i = 0; i < (int)(sizeof(primes)/sizeof(primes[0])); i++) {
        int p = primes[i];
        if ((double)p > c) break;
        double lp = log((double)p);
        long long pk = p;
        int m = 1, cp = chi4(p), cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) {
                pp[cnt].pk = (int)pk; pp[cnt].y = m * lp; pp[cnt].W = lp * (double)cpm / sqrt((double)pk);
                cnt++;
            }
            pk *= p; m++; cpm *= cp;
        }
    }
    return cnt;
}

/* Check: for f supported on frequencies n > N in L^2[-a, a],
   what is the Plancherel / Fourier localization?
   Every e_n(t) = sin(n pi t / a)/sqrt(a) extended by 0 outside [-a, a] has Fourier transform
   concentrated around xi = +- n pi / a = +- omega_n, with width O(1/a)!
   Wait: why did min_eig(window) at n0=200 equal +1.31 (and at n0=1211 equal +2.31),
   even though at xi = 2959.32, -2 sum W_k cos(xi y_k) = -13.72?!
   Wait: xi = 2959.32 corresponds to n = xi * a / pi = 2959.32 * 2.0554 / pi = 1936!
   Let's check D[1936] and the window around n = 1936 at c = 61!! */
int main(void) {
    double c = 61.0;
    double a = 0.5 * log(c), two_a = 2.0 * a;
    PrimePower pp[64];
    int npp = get_prime_powers(c, pp, 64);

    /* Find min D[n] for n in [1, 60000] and compare with -2 sum W_k cos(omega_n y_k) */
    double min_D = 1e30; int min_Dn = -1;
    double min_D_1000 = 1e30; int min_Dn_1000 = -1;
    for (int n = 1; n <= 60000; n++) {
        double wm = n * M_PI / a;
        double r0, i0, r1, i1;
        c_psi01(0.75, 0.5 * wm, &r0, &i0, &r1, &i1);
        double darch = log(4.0/M_PI) + r0 + r1/(4.0*a);
        double dp = 0.0;
        for (int k = 0; k < npp; k++) {
            dp += -2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(wm * pp[k].y);
        }
        double Dn = darch + dp;
        if (n >= 200 && Dn < min_D) { min_D = Dn; min_Dn = n; }
        if (n >= 1000 && Dn < min_D_1000) { min_D_1000 = Dn; min_Dn_1000 = n; }
        if (n >= 1934 && n <= 1938) {
            double dp_nowt = 0;
            for (int k = 0; k < npp; k++) dp_nowt += -2.0 * pp[k].W * cos(wm * pp[k].y);
            printf("n=%d (wm=%.3f): D_arch=%.4f, dp_wt=%.4f, dp_nowt=%.4f, D=%.4f\n",
                   n, wm, darch, dp, dp_nowt, Dn);
        }
    }
    printf("c=61: min D[200..60000] = %.4f (@n=%d), min D[1000..60000] = %.4f (@n=%d)\n",
           min_D, min_Dn, min_D_1000, min_Dn_1000);
    return 0;
}

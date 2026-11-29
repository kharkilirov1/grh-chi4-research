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

/* Check WHY ||Q_prime||_2 = 4.66 even though -2 sum W_k cos(xi y_k) reached -13.72:
   Wait: on [-a, a], Q_prime is NOT translation on R; it is truncated to [-a, a], so for a fixed frequency n,
   the diagonal weight is (1 - y_k/(2a)), AND for off-diagonal, the Fourier transform of the cutoff 1_{[-a+y_k, a]}
   is concentrated near t in [-a, a]!
   Wait: if you evaluate the LOCAL t-dependent symbol:
     sigma_P(t, xi) = -sum_k W_k ( 1_{t - y_k >= -a} e^{-i xi y_k} + 1_{t + y_k <= a} e^{i xi y_k} )
   Wait: at t in [-a, a], the shift by y_k ONLY hits ONE of t - y_k or t + y_k if y_k > a, or BOTH if y_k < a,
   AND for a fixed t in [-a, a], the symbol is:
     M_P(t, xi) = -sum_{k: t-y_k in [-a,a]} W_k e^{-i xi y_k} - sum_{k: t+y_k in [-a,a]} W_k e^{i xi y_k} !!
   Wait: why did dp_wt = -3.29 while dp_nowt = -9.04 at n=1936?!
   Because (1 - y_k/(2a)) averages the indicator 1_{t - y_k >= -a} over t in [-a, a]!
   For y_k close to 2a (like p=59, 61, 53, 47, ... where y_k ~ 4.0 and 2a = 4.11!),
   (1 - y_k/(2a)) is ONLY ~0.03!!
   THAT'S WHY!!
   For large prime powers p <= c, y_k = log(p) is near 2a = log(c), so (1 - y_k/(2a)) IS TINY!!
   Wait: let's check sup_{xi} | sum_k 2 W_k (1 - y_k/(2a)) cos(xi y_k) |!! */
int main(void) {
    double cs[] = {28.0, 45.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        double a = 0.5 * log(c), two_a = 2.0 * a;
        PrimePower pp[64];
        int npp = get_prime_powers(c, pp, 64);

        double sum_wt_abs = 0.0;
        for (int k = 0; k < npp; k++) sum_wt_abs += 2.0 * fabs(pp[k].W) * (1.0 - pp[k].y / two_a);

        double max_abs_wt = 0.0, min_wt = 1e30;
        for (int s = 0; s <= 1000000; s++) {
            double xi = s * 0.005;
            double v = 0.0;
            for (int k = 0; k < npp; k++) {
                v += -2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(xi * pp[k].y);
            }
            if (fabs(v) > max_abs_wt) max_abs_wt = fabs(v);
            if (v < min_wt) min_wt = v;
        }
        printf("c=%.1f: sum 2|W_k|(1-y_k/(2a)) = %.4f, sup_{xi<=5000} |2 sum W_k (1-y/2a) cos| = %.4f, min = %.4f\n",
               c, sum_wt_abs, max_abs_wt, min_wt);
    }
    return 0;
}

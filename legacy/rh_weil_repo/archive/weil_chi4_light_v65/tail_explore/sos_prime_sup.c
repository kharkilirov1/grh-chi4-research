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
    /* Let's test if P_c on L^2[-a,a] (or Q_c) can be bounded WITHOUT triangle inequality over primes
       using a trigonometric/Dirichlet SOS for P_c itself!
       WAIT A SECOND!
       Look at P_c on L^2[-a, a]:
         (P_c f)(t) = sum_{3<=k<=c, k odd} W_k (f(t - y_k) + f(t + y_k))
       Can we write:
         M * I - P_c = sum_j R_j^* R_j + E   (with E >= 0 or small)?
       Wait: remember on L^2[-a, a], if R = sum_{n<=c} r_n T_n, then:
         R^* R = sum_{n, m} r_n r_m T_n^* T_m
       Notice T_n^* T_m shifts by log(n/m) (ratios), NOT log(nm) (products), and for n = m gives 1_{[-a, a - log n]} (NOT I)!
       Wait: what if R is on L^2(R) and we compress to L^2[-a, a]?
       On L^2(R):
         U_n^* U_m = U_{m/n} (unitary!), and U_n^* U_n = I!
         AND compression P_a (...) P_a preserves Loewner order!
         HOWEVER: on L^2(R), || sum W_k (U_k + U_k^*) ||_{L^2(R)} = sup_xi |2 sum W_k cos(xi log k)|:
         Let's check what sup_xi |2 sum W_k cos(xi log k)| is at c = 14, 28, 61 vs triangle inequality 2 sum |W_k|!
    */
    double cs[] = {14.0, 28.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c);
        int c_int = (int)floor(c);
        double tri_undamped = 0.0, tri_damped = 0.0;
        for (int n = 3; n <= c_int; n += 2) {
            double lam = von_mangoldt(n);
            if (lam == 0.0) continue;
            double W = fabs(lam * chi4(n) / sqrt((double)n));
            tri_undamped += 2.0 * W;
            tri_damped += 2.0 * W * (1.0 - log((double)n) / (2.0 * a));
        }
        double sup_undamped = 0.0, sup_damped = 0.0;
        for (int k = 0; k <= 100000; k++) {
            double xi = k * 0.02;
            double su = 0.0, sd = 0.0;
            for (int n = 3; n <= c_int; n += 2) {
                double lam = von_mangoldt(n);
                if (lam == 0.0) continue;
                double W = lam * chi4(n) / sqrt((double)n), y = log((double)n);
                double cs_v = cos(xi * y);
                su += 2.0 * W * cs_v;
                sd += 2.0 * W * (1.0 - y / (2.0 * a)) * cs_v;
            }
            if (fabs(su) > sup_undamped) sup_undamped = fabs(su);
            if (fabs(sd) > sup_damped) sup_damped = fabs(sd);
        }
        printf("c=%.1f: tri_undamped=%.4f, sup|P_undamped|=%.4f | tri_damped=%.4f, sup|P_damped|=%.4f\n",
               c, tri_undamped, sup_undamped, tri_damped, sup_damped);
    }
    return 0;
}

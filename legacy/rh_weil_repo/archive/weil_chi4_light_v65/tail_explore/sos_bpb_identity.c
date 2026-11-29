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
       1) What is the EXACT operator norm ||B||, ||B^{-1}||, ||P_c||, ||[M_t, B]|| on L^2[-a, a]?
       2) What is the EXACT difference between B^* P_c B and - B^* [M_t, B] - [M_t, B]^* B on L^2[-a, a]?
          Let's verify this on our exact pointwise grid (discretized piecewise-constant L^2[-a,a] OR exact continuous test functions)
          so there is ZERO Fourier truncation error!
       3) Wait: WHY did we want a factorization of Q_c on L^2[-a, a] that makes prime cancellation with A_c visible?
          Let's check ALL exact and approximate operator factorizations / commutators / resolvents of Q_c!
          Wait:
          (A) On L^2[-a, a], Q_c = A_c - P_c.
              Look at the Weil explicit formula on L^2[-a, a]:
              Why is Q_c >= 0?!
              Because for any f in L^2[-a, a], <Q_c f, f> = sum_gamma |F f(gamma)|^2 >= 0!
              Wait: in Q_c = A_c - P_c, A_c has NEGATIVE eigenvalues at low frequency (lam_min(A_c) = -0.632 at c=61!),
              while Q_c >= 0!! That means P_c is NEGATIVE on the low-frequency modes (it ADDS positivity to A_c at low frequency!),
              and at high frequency A_c ~ log(omega) grows while P_c is bounded!
              Wait: look at the symbol P_damp(xi) we computed:
              At c=61: P_damp(xi) in [-3.7859, +3.8624].
              Wait: why was ||P_c|| ~ 4.66 at c=61 in arch_prime_split.c while P_damp(xi) was in [-3.79, 3.86]?
              Let's check! And let's check if ANY algebraic combination with B, B^{-1}, (I + T_p), etc.
              gives a sharper bound on Q_c on the high-frequency tail, OR on the whole space!

       Let's test in C on a fine piecewise-constant L^2[-a, a] basis (N=800 bins) where shifts T_n are represented cleanly,
       AND also check exact matrix norms of B, B^{-1}, [M_t, B], B^* Q_c B, etc. in Fourier basis M=200!
    */
    double cs[] = {14.0, 28.0, 61.0};
    int N = 600;
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a;
        double h = two_a / N;
        int c_int = (int)floor(c);

        /* Test exact pointwise identity:
           Let u(t) be a smooth function on [-a, a].
           Let's verify:
           1. (B^* P_c B u)(t) = - (B^* [M_t, B] u)(t) - ([M_t, B]^* B u)(t)
           Wait: on L^2[-a,a], (T_n^* f)(t) = f(t + log n) * 1_{[-a, a]}(t + log n).
           So we can evaluate (B^* g)(t) = sum_{n<=c} mu(n) chi4(n) n^{-1/2} g(t + log n) 1_{t + log n <= a},
           and (P_c^+ g)(t) = sum_{k<=c} Lambda(k) chi4(k) k^{-1/2} g(t - log k) 1_{t - log k >= -a},
           and ((P_c^+)^* g)(t) = sum_{k<=c} Lambda(k) chi4(k) k^{-1/2} g(t + log k) 1_{t + log k <= a}!
           Wait: let's evaluate BOTH sides at 600 points t_j in [-a, a] for f(t) = cos(1.7 t) + 0.3 sin(2.9 t) + 0.5 t^2!
        */
        #define F_EVAL(x) (cos(1.7 * (x)) + 0.3 * sin(2.9 * (x)) + 0.5 * (x) * (x))
        double max_err_BPB = 0.0;
        double max_err_BinvPBinv = 0.0;

        /* Helper lambda via inline loops */
        for (int j = 0; j < N; j++) {
            double t = -a + (j + 0.5) * h;

            /* LHS1: (B^* P_c^+ B f)(t) + (B^* (P_c^+)^* B f)(t) */
            double lhs1 = 0.0, rhs1 = 0.0;
            for (int n = 1; n <= c_int; n += 2) {
                int mu_n = mobius(n);
                if (mu_n == 0) continue;
                double cn = mu_n * chi4(n) / sqrt((double)n);
                double s = t + log((double)n); /* B^* shifts by +log n */
                if (s < -a || s > a) continue;

                /* Compute (P_c^+ B f)(s) and ((P_c^+)^* B f)(s) */
                double pc_plus_bf = 0.0, pc_minus_bf = 0.0;
                for (int k = 3; k <= c_int; k += 2) {
                    double lam = von_mangoldt(k);
                    if (lam == 0.0) continue;
                    double wk = lam * chi4(k) / sqrt((double)k);
                    /* P_c^+ shifts by -log k */
                    double u1 = s - log((double)k);
                    if (u1 >= -a && u1 <= a) {
                        for (int m = 1; m <= c_int; m += 2) {
                            int mu_m = mobius(m);
                            if (mu_m == 0) continue;
                            double v = u1 - log((double)m);
                            if (v >= -a && v <= a)
                                pc_plus_bf += wk * (mu_m * chi4(m) / sqrt((double)m)) * F_EVAL(v);
                        }
                    }
                    /* (P_c^+)^* shifts by +log k */
                    double u2 = s + log((double)k);
                    if (u2 >= -a && u2 <= a) {
                        for (int m = 1; m <= c_int; m += 2) {
                            int mu_m = mobius(m);
                            if (mu_m == 0) continue;
                            double v = u2 - log((double)m);
                            if (v >= -a && v <= a)
                                pc_minus_bf += wk * (mu_m * chi4(m) / sqrt((double)m)) * F_EVAL(v);
                        }
                    }
                }
                lhs1 += cn * (pc_plus_bf + pc_minus_bf);

                /* RHS1: - B^* ([M_t, B] f)(t) - ([M_t, B]^* (B f))(t) */
                /* Term 1: - cn * ([M_t, B] f)(s) */
                double db_f_s = 0.0;
                for (int m = 1; m <= c_int; m += 2) {
                    int mu_m = mobius(m);
                    if (mu_m == 0) continue;
                    double v = s - log((double)m);
                    if (v >= -a && v <= a)
                        db_f_s += (mu_m * chi4(m) * log((double)m) / sqrt((double)m)) * F_EVAL(v);
                }
                rhs1 -= cn * db_f_s;
            }
            /* Term 2 of RHS1: - ([M_t, B]^* (B f))(t) */
            for (int n = 1; n <= c_int; n += 2) {
                int mu_n = mobius(n);
                if (mu_n == 0) continue;
                double cn_d = mu_n * chi4(n) * log((double)n) / sqrt((double)n);
                double s = t + log((double)n);
                if (s < -a || s > a) continue;
                double bf_s = 0.0;
                for (int m = 1; m <= c_int; m += 2) {
                    int mu_m = mobius(m);
                    if (mu_m == 0) continue;
                    double v = s - log((double)m);
                    if (v >= -a && v <= a)
                        bf_s += (mu_m * chi4(m) / sqrt((double)m)) * F_EVAL(v);
                }
                rhs1 -= cn_d * bf_s;
            }
            double err = fabs(lhs1 - rhs1);
            if (err > max_err_BPB) max_err_BPB = err;
        }
        printf("c=%.1f: ||B^* P_c B + (B^* [M_t, B] + [M_t, B]^* B)||_inf = %.3e\n", c, max_err_BPB);
    }
    return 0;
}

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
            mu = -mu;
            n /= p;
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

/* Test on real-space function space on [-a, a] using exact piecewise evaluation or fine grid!
   Wait: on a grid t_j = -a + (j + 0.5) * h, h = 2a / N,
   if we evaluate T_n f(t) = f(t - log n) * 1_{[-a,a]}(t - log n) by LINEAR/CUBIC interpolation
   (or for smooth test functions f, exact formula!), wait:
   If f is a smooth function, T_n f has a jump at -a + log n, so T_m T_n f has a jump at -a + log(mn).
   Even better: on a piecewise-constant grid of N = 4000 intervals, a shift by y = log n
   is approximated to O(h), OR we can evaluate exact L^2 inner products of smooth test functions
   f, g on [-a, a], OR we can check the exact matrix entries in Fourier space with larger M AND check why Check 5 differed!
*/

/* First, let's check on [-a,a] with an exact grid (piecewise constant basis on N bins) AND smooth test functions! */
int main(void) {
    double cs[] = {14.0, 28.0, 61.0};
    int N = 2000;

    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        double a = 0.5 * log(c);
        double two_a = 2.0 * a;
        double h = two_a / N;
        int c_int = (int)floor(c);

        printf("=== c = %.1f (a = %.6f, 2a = %.6f), Grid N=%d (h=%.6f) ===\n", c, a, two_a, N, h);

        /* Test functions: smooth basis of 6 functions (const, cos, sin, t, t^2, exp(t)) */
        double *t = malloc(N * sizeof(double));
        for (int j = 0; j < N; j++) t[j] = -a + (j + 0.5) * h;

        /* Apply T_n to a function given at grid points using nearest-bin or exact evaluation for B?
           Wait: for ANY linear operator built from shifts T_n (with weights c_n),
           we can compute (A f)(t) EXACTLY at any t in [-a, a] for a given smooth function f(t),
           without ANY grid discretization error!
           Wait: for B * M_t * B^{-1} f(t):
           (B^{-1} f)(t) = sum_{n<=c} chi4(n)/sqrt(n) f(t - log n) 1_{t - log n >= -a}.
           This is a finite linear combination of shifted pieces of f!
           Let's test this directly at arbitrary t points!
        */
        /* Let f(t) = cos(1.7 * t) + 0.3 * sin(2.9 * t) + 0.5 * t^2 */
        #define F_EVAL(x) (cos(1.7 * (x)) + 0.3 * sin(2.9 * (x)) + 0.5 * (x) * (x))

        /* Evaluate exact (T_3 T_5 f)(t) vs (T_5 T_3 f)(t) vs (T_15 f)(t) at 1000 points */
        double max_comm = 0.0, max_t15 = 0.0;
        for (int j = 0; j < N; j++) {
            double tj = t[j];
            /* T_3 (T_5 f)(tj) */
            double t1 = tj - log(3.0);
            double v35 = 0.0;
            if (t1 >= -a && t1 <= a) {
                double t2 = t1 - log(5.0);
                if (t2 >= -a && t2 <= a) v35 = F_EVAL(t2);
            }
            /* T_5 (T_3 f)(tj) */
            double s1 = tj - log(5.0);
            double v53 = 0.0;
            if (s1 >= -a && s1 <= a) {
                double s2 = s1 - log(3.0);
                if (s2 >= -a && s2 <= a) v53 = F_EVAL(s2);
            }
            /* T_15 f(tj) */
            double u1 = tj - log(15.0);
            double v15 = (u1 >= -a && u1 <= a) ? F_EVAL(u1) : 0.0;
            if (fabs(v35 - v53) > max_comm) max_comm = fabs(v35 - v53);
            if (fabs(v35 - v15) > max_t15) max_t15 = fabs(v35 - v15);
        }
        printf("  [Exact point eval] ||T3*T5 f - T5*T3 f||_inf = %.3e, ||T3*T5 f - T15 f||_inf = %.3e\n",
               max_comm, max_t15);

        /* Evaluate EXACT (B * B^{-1} f)(t) - f(t) at all grid points! */
        double max_bbinv = 0.0;
        double max_comm_mt = 0.0;
        for (int j = 0; j < N; j++) {
            double tj = t[j];
            /* First compute g(s) = (B^{-1} f)(s) and h(s) = (M_t B^{-1} f)(s) = s * g(s)
               Wait: (B g)(tj) = sum_{n<=c, odd} mu(n) chi4(n)/sqrt(n) g(tj - log n) 1_{tj - log n >= -a}.
               And g(tj - log n) = sum_{m<=c, odd} chi4(m)/sqrt(m) f(tj - log n - log m) 1_{tj - log n - log m >= -a}.
            */
            double bb_f = 0.0;
            double b_mt_binv_f = 0.0;
            double pc_plus_f = 0.0;

            for (int n = 1; n <= c_int; n += 2) {
                int mu_n = mobius(n);
                if (mu_n == 0) continue;
                double cn = mu_n * chi4(n) / sqrt((double)n);
                double s = tj - log((double)n);
                if (s < -a || s > a) continue;

                double g_s = 0.0;
                for (int m = 1; m <= c_int; m += 2) {
                    int cm_i = chi4(m);
                    if (cm_i == 0) continue;
                    double cm = cm_i / sqrt((double)m);
                    double u = s - log((double)m);
                    if (u < -a || u > a) continue;
                    g_s += cm * F_EVAL(u);
                }
                bb_f += cn * g_s;
                b_mt_binv_f += cn * (s * g_s);
            }

            /* Compare b_mt_binv_f - tj * F_EVAL(tj) with Pc+ f(tj) */
            for (int k = 1; k <= c_int; k += 2) {
                double lam = von_mangoldt(k);
                if (lam == 0.0) continue;
                double ck = lam * chi4(k) / sqrt((double)k);
                double u = tj - log((double)k);
                if (u >= -a && u <= a) pc_plus_f += ck * F_EVAL(u);
            }

            double e1 = fabs(bb_f - F_EVAL(tj));
            double e2 = fabs((b_mt_binv_f - tj * F_EVAL(tj)) - pc_plus_f);
            if (e1 > max_bbinv) max_bbinv = e1;
            if (e2 > max_comm_mt) max_comm_mt = e2;
        }
        printf("  [Exact point eval] ||B * B^{-1} f - f||_inf = %.3e\n", max_bbinv);
        printf("  [Exact point eval] ||(B M_t B^{-1} - M_t) f - P_c^+ f||_inf = %.3e\n\n", max_comm_mt);
        free(t);
    }
    return 0;
}

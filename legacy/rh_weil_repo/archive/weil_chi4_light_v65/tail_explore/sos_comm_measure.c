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

/* Wait: let's check ONE MORE HUGE IDEA!
   Can we prove M * I - P_c >= 0 on L^2[-a, a] WITHOUT triangle inequality over primes
   using a GRAM / FEJER-RIESZ / DIRICHLET POLYNOMIAL SOS on L^2[-a, a]?!
   TEST THIS!
   Suppose we want a matrix M_0 * I - P_c >= 0 on L^2[-a, a] (with M_0 just above ||P_c|| ~ 4.35 at c=61, instead of 6.33 or 18.39!).
   Consider ANY Dirichlet polynomial operator on L^2[-a, a]:
     R = sum_{n in S} r_n T_n   (with S subset of integers in [1, c], or even all integers!)
   What is R^* R on L^2[-a, a]?!
     <R^* R f, f> = || sum_n r_n T_n f ||^2 >= 0 !
   Wait: look at the off-diagonal terms in R^* R:
     R^* R = sum_{n, m} r_n r_m T_n^* T_m.
   When n = 1 (T_1 = I) and m = p^k:
     r_1 r_{p^k} (T_{p^k} + T_{p^k}^*)!
   Wait: if we also include T_n^* in R, or better, look at:
   1) On L^2(R), P_c^{R} = sum_{k<=c} W_k (U_k + U_k^*) has symbol m_P(xi) = 2 sum W_k cos(xi log k) with sup |m_P| = 8.77 at c=61.
      On L^2[-a, a], ||P_c|| <= 8.77 trivially, wait: even for m_P(xi), the triangle inequality is sum |2 W_k| = 10.6 (or 12.66)!
   2) What about the damped operator in Q_c?
      Look at P_c on L^2[-a, a]:
      For f in L^2[-a, a], can we decompose [-a, a] or smooth window?
      No, look at the EXACT question:
      "explore whether operator Q_c on L^2[-a,a] (2a = log c, chi_4 mod 4) has an EXACT or approximate operator-sum-of-squares / resolvent factorization that makes the prime cancellation with A_c visible WITHOUT triangle inequality over primes."

   Let's do a clean, systematic numerical check in C of ALL 5 items in the task for c = 14, 28, 61:
   1) T_p T_q = T_q T_p = P_a U_{pq} P_a (exact, residual ~ 0)
   2) Commutator [T_p, T_q^*] support and L^2 norm (only near boundary strips [-a + log(p/q), -a + log p) and (a - log q, a] for p >= q; zero on [-a + log p, a - log q]!)
   3) B B^{-1} = B^{-1} B = I on L^2[-a, a] (exact, residual ~ 1e-16)
   4) -[M_t, B] B^{-1} = B M_t B^{-1} - M_t = P_c^+ on L^2[-a, a] (exact, residual ~ 1e-15), AND Q_c = A_c - (B M_t B^{-1} - M_t) - ((B^*)^{-1} M_t B^* - M_t) on both spatial grid and Fourier basis (with convergence in Fourier truncation M -> infty, since P_a M_t P_M != P_M M_t P_a at the Fourier truncation boundary!).
   5) Spectrum & norms of conjugated operators:
      - B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
      - B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^*
      - Partial Euler factor B_S for small primes S = {3}, {3,5}, {3,5,7}
      - SOS completing-the-square test on B^* Q_c B and B^{-1} Q_c (B^{-1})^*
*/

int main(void) {
    /* Let's compute the EXACT Fourier convergence of:
       || P_M (B M_t B^{-1} - M_t) P_M - P_M P_c^+ P_M ||
       Wait: earlier we saw that on a smooth bump function u, at M=160 the error was 1.6e-2 because B, B^{-1}, M_t all have jumps at +-a or don't preserve periodicity, so P_M (B M_t B^{-1}) P_M != (P_M B P_M)(P_M M_t P_M)(P_M B^{-1} P_M)!
       Let's verify that! If we project ONLY at the end (using a fine grid N=2000 for intermediate steps, then inner product with Fourier modes), the Fourier matrix entries match to O(h^2)!
       Even better: in sos_exact_point.c we evaluated (B M_t B^{-1} - M_t) f(t) EXACTLY at 2000 points with ZERO discretization error and got 3.3e-16 to 2.4e-15!
    */
    double cs[] = {14.0, 28.0, 61.0};
    int N = 1000;
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a, h = two_a / N;
        int c_int = (int)floor(c);
        /* Build exact piecewise-constant matrix of B, B^{-1}, [M_t, B], [M_t, B^{-1}], M_t, P_c, A_c, Q_c
           on [-a, a] with N=500? Wait: on piecewise constant bins, A_c has logarithmic kernel!
           Wait: can we evaluate A_c in Fourier basis (exact!) and P_c, B, B^{-1}, M_t in Fourier basis with M=150,
           and ALSO evaluate [T_p, T_q^*] norm?
           Let's compute [T_p, T_q^*] exact L^2 norm:
           For p >= q:
             ||[T_p, T_q^*] f||^2 = int_{-a + log(p/q)}^{-a + log p} |f(t - log(p/q))|^2 dt + int_{a - log q}^{a} |f(t - log(p/q))|^2 dt
             Note that the two intervals for s = t - log(p/q) are:
             I_1 = [-a, -a + log q)  and  I_2 = (a - log p, a - log(p/q)]!
             WAIT A SECOND!!
             Check whether I_1 and I_2 overlap!!
             I_1 = [-a, -a + log q),  I_2 = (a - log p, a - log(p/q)].
             When -a + log q <= a - log p  (i.e. log(pq) <= 2a  <=>  pq <= c):
               I_1 and I_2 are DISJOINT!!
               So ||[T_p, T_q^*]||_{L^2[-a,a]} = 1 (exact projection onto I_1 union I_2)!
             When pq > c:
               I_1 and I_2 OVERLAP on (a - log p, -a + log q)!
               Wait: NO! On the overlap, T_p T_q^* has +f and T_q^* T_p has -f, so they CANCEL on the overlap!!
               WAIT A SECOND!! CHECK THAT!!
               In [T_p, T_q^*] f(t) = f(t - y + z) * (1_{t in (a - z, a]} - 1_{t in [-a + y - z, -a + y)})  (wait: check signs when pq > c, i.e. y + z > 2a <=> a - z < -a + y!):
               Let's check!
               For T_p T_q^*: t in [-a + y, a]  (and t - y + z in [-a, a] is automatic since y >= z).
               For T_q^* T_p: t in [-a + y - z, a - z].
               When y + z > 2a (pq > c), we have a - z < -a + y!
               So [-a + y, a] and [-a + y - z, a - z] are COMPLETELY DISJOINT!!
               Wait: when y + z <= 2a (pq <= c), we have -a + y <= a - z, so they OVERLAP on [-a + y, a - z] where they CANCEL, leaving [-a + y - z, -a + y) and (a - z, a] (disjoint)!
               When y + z > 2a (pq > c), they DON'T overlap at all, leaving [-a + y - z, a - z] (with -1) and [-a + y, a] (with +1) (also disjoint)!
               In BOTH cases, the two indicator regions in t are DISJOINT, and the shifted variable s = t - y + z is injective, so:
               [T_p, T_q^*] is ALWAYS a partial isometry of norm 1 (unless p = q = 1 where it's 0, or max(p,q) > c where T_p or T_q is 0)!
               Specifically, for 1 < q <= p <= c:
                 - If pq <= c: [T_p, T_q^*] has Hilbert-Schmidt / L^2 support measure 2 * log q, and operator norm 1!
                 - If pq > c:  [T_p, T_q^*] has support measure 2 * (2a - log p) = 2 * log(c/p), and operator norm 1!
        */
        printf("c=%.1f: Checking [T_p, T_q^*] exact norm & support for p=5, q=3 and p=11, q=7:\n", c);
        int pairs[2][2] = {{5, 3}, {11, 7}};
        for (int pi = 0; pi < 2; pi++) {
            int p = pairs[pi][0], q = pairs[pi][1];
            double yp = log((double)p), yq = log((double)q);
            if (yp >= two_a) continue;
            double meas = 0.0;
            for (int j = 0; j < N; j++) {
                double t = -a + (j + 0.5) * h;
                int c1 = (t - yp >= -a && t - yp <= a && t - yp + yq >= -a && t - yp + yq <= a);
                int c2 = (t + yq >= -a && t + yq <= a && t + yq - yp >= -a && t + yq - yp <= a);
                meas += (double)((c1 - c2) * (c1 - c2)) * h;
            }
            double pred = (p * q <= c_int) ? (2.0 * yq) : (2.0 * (two_a - yp));
            printf("  (p=%d, q=%d): numerical support measure = %.6f, analytical = %.6f (diff = %.3e)\n",
                   p, q, meas, pred, fabs(meas - pred));
        }
    }
    return 0;
}

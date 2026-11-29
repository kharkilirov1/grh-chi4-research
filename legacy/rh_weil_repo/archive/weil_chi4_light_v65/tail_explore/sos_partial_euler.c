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
    /* WAIT A SECOND!
       Look at what we observed:
       At c = 61:
       - Direct matrix Q_c on modes [1001..2000]: D_arch(1001) = 6.88, ||Q_prime||_2 = 4.66, ||Q_arch_off||_2 < pi/2 = 1.57.
         So Q_c >= (6.88 - 1.57 - 4.66) I = +0.65 I ALREADY WITHOUT B!
       - Wait: what happens if we test B^* Q_c B or B^{-1} Q_c (B^{-1})^* or an SOS / Wiener-Hopf / Fejer-Riesz factorization
         of Q_c OR P_c?!
       Wait: WHY did P_c have ||P_c||_2 = 4.66 on [1001..2000] while naive triangle inequality over primes gave 6.33 (or 18.39 in DivDiff)?!
       Wait: let's check BOTH:
       1) On L^2[-a, a], what IS the exact operator norm ||P_c||_2 (on the whole space and on high modes)?
          Earlier we saw P_damp(xi) = 2 sum_{k<=c} W_k (1 - y_k/(2a)) cos(xi y_k) had sup_xi |P_damp(xi)| = 4.6597 at c=61!
          Wait: WHY is sup_xi |P_damp(xi)| = 4.6597 so close to ||P_c||_2 = 4.6634?!
          BECAUSE on L^2[-a, a], the diagonal / Toeplitz part of P_c IS multiplication in frequency by P_damp(xi) (actually a symmetric Toeplitz matrix with symbol P_damp!),
          AND its Hilbert-type / boundary part is small at high frequency!!
       2) Wait: what about the FULL operator Q_c on L^2[-a, a]?
          Notice the prompt specifically asks:
          "explore whether operator Q_c on L^2[-a,a] (2a = log c, chi_4 mod 4) has an EXACT or approximate operator-sum-of-squares / resolvent factorization that makes the prime cancellation with A_c visible WITHOUT triangle inequality over primes."
       Let's check ALL candidate SOS / resolvent / algebraic factorizations of Q_c!
       Wait: what CAN an exact or approximate SOS / resolvent factorization of Q_c look like?
       Let's test:
       (a) Conjugation by B or B^{-1} or M_t-shifted versions:
           We proved EXACTLY:
             B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
             B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^*
           Wait: can we complete the square on EITHER of these?
           In B^* Q_c B:
             Let A_0 = A_c + alpha I (so A_0 > 0).
             B^* (Q_c + alpha I) B = (B + A_0^{-1} [M_t, B])^* A_0 (B + A_0^{-1} [M_t, B]) - [M_t, B]^* A_0^{-1} [M_t, B]
           Let's check numerically: does this make prime cancellation visible?
           Wait: at c=61, ||[M_t, B]||_op ~ 9, so [M_t, B]^* A_0^{-1} [M_t, B] has norm ~ 81 / A_0 ! That's HUGE and NEGATIVE!
           Why? Because [M_t, B] does NOT cancel with A_c inside the remainder term!
           Wait: WHAT IF we DON'T put A_0^{-1} on [M_t, B], i.e., what if we test
             (B + c_1 [M_t, B])^* ... or
             Q_c = R^* A_c R + E  or  B^* Q_c B = (something)^* (something) + E ?!
       (b) Wait: WHAT ABOUT RESOLVENT FACTORIZATION:
           Think about L(1/2 + i xi, chi_4) and L'/L(1/2 + i xi, chi_4)!
           Why is A_c(xi) - P_c(xi) > 0?
           Let's check the EXACT Fourier-space / L^2[-a, a] relation between B^* B, B^{-1} (B^{-1})^*, and Q_c!
           Wait: on R, what IS the minimum of |B_c(xi)|^2 * (D_arch(xi) - P_damp(xi)) vs the minimum of (D_arch(xi) - P_damp(xi))?!
           Wait: earlier in sos_b_peak_check.c:
           At c=61, on [100, 2100], min |B_c(xi)|^2 = 0.000209!
           Wait: if |B_c(xi)|^2 goes down to 0.000209, then ANY congruence B^* Q_c B has eigenvalues that drop to ~ 0.0002 * Q_c(xi) (or on [-a,a], min_eig(B^* B) = 0.13 because modes mix across xi)!
       (c) WAIT A SECOND!
           What about a BOUNDED / WELL-CONDITIONED factor F = I + R (or F = B * S^{-1} or resolvent (I + alpha B)^{-1} or (I + alpha P_c)?)?
           Wait: why did Q_c on L^2[-a, a] have ZERO eigenvalue (actually ~1e-15 at c=14, ~1e-13 at c=28, ~1e-7 at c=61 — wait: why did check_q_eigs.c get negative -2e-7 at c=61 with M=100?!)?
           HOLD ON!!
           In check_q_eigs.c, at c=61 with M=100, Cholesky failed with sd = -2e-7!
           WHY?! Because at c=61, M=100 is TOO SMALL for the matrix Q_c to be PD (in cert_chain_27_61.py, M_od = ceil(1.82 * 61) = 112, and lam0_ev ~ 1e-15, wait: why was sd = -2e-7 at rev i=89?!).
           Let's check! With M=150, is Q_c PD at c=61?!
           Wait: in cert_chain_27_61.py, Q_c is strictly PD ONLY because it uses double/arbitrary precision? NO: at c=61, the true smallest eigenvalue of Q_c on L^2[-a,a] is around 1e-16 or smaller, OR wait:
           Let's check the true smallest eigenvalues of Q_c at c = 14, 28, 61 in mpmath (50 digits)!
       (d) AND let's check whether the FULL Hilbert-space operator Q_c on L^2[-a, a] has an exact/approximate SOS factorization,
           such as:
           - What is Q_c - mu I on the tail n > N_mid?
           - Can we factor Q_c|_{n>N_mid} or Q_c itself using B, B^{-1}, or a truncated Euler product B_P (for small primes p <= P_0, e.g. p = 3, 5, 7)?!
           WAIT A SECOND!!
           WHAT HAPPENS IF WE USE B_{P_0} = prod_{p <= P_0} (I - chi4(p) p^{-1/2} T_p) FOR JUST A FEW SMALL PRIMES (e.g., p=3, 5, 7) instead of ALL primes <= c?!
           LET'S TEST THAT!!
           Think about it:
           For p = 3 (chi4(3) = -1): (I + 3^{-1/2} T_3) has condition number (1 + 1/sqrt(3))/(1 - 1/sqrt(3)) = 3.73 (bounded, independent of c!!).
           And for ANY finite set of primes S:
             B_S = prod_{p in S} (I - chi4(p) p^{-1/2} T_p),
             B_S^{-1} = prod_{p in S} (I - chi4(p) p^{-1/2} T_p)^{-1}  (truncated to n <= c, exact inverse on L^2[-a, a]!),
           satisfies:
             -[M_t, B_S] B_S^{-1} = P_S^+ = sum_{p in S, p^k <= c} (log p) chi4(p)^k p^{-k/2} T_{p^k} !!
           So conjugating by B_S REMOVES the biggest prime terms (p = 3, 5, 7, ...) from P_c WITHOUT blowing up the condition number of B_S!!
    */
    double cs[] = {14.0, 28.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c);
        int c_int = (int)floor(c);
        /* Compare sup |P_damp| with and without small primes removed,
           AND check the exact condition number of B_S for S = {3}, {3,5}, {3,5,7}, {all <= c}!
        */
        printf("=== c = %.1f ===\n", c);
        int P_lims[] = {0, 3, 5, 7, 13, 61};
        for (int pi = 0; pi < 6; pi++) {
            int plim = P_lims[pi];
            if (plim > c_int && plim != 61) continue;
            double max_rem_p = 0.0, min_bs = 1e30, max_bs = 0.0;
            for (int k = 0; k <= 4000; k++) {
                double xi = 1.0 + k * 0.25;
                double complex bs = 1.0;
                for (int p = 3; p <= plim && p <= c_int; p += 2) {
                    int is_p = 1;
                    for (int d = 3; d * d <= p; d += 2) if (p % d == 0) { is_p = 0; break; }
                    if (!is_p) continue;
                    bs *= (1.0 - chi4(p) * cpow((double)p, -0.5 - I * xi));
                }
                double p_rem = 0.0;
                for (int n = 3; n <= c_int; n += 2) {
                    double lam = von_mangoldt(n);
                    if (lam == 0.0) continue;
                    /* check if n is power of prime <= plim */
                    int tmp = n, p0 = 0;
                    for (int p = 3; p <= n; p += 2) if (tmp % p == 0) { p0 = p; break; }
                    if (p0 <= plim) continue;
                    p_rem += 2.0 * (lam * chi4(n) / sqrt((double)n)) * (1.0 - log((double)n) / (2.0 * a)) * cos(xi * log((double)n));
                }
                if (fabs(p_rem) > max_rem_p) max_rem_p = fabs(p_rem);
                if (cabs(bs) < min_bs) min_bs = cabs(bs);
                if (cabs(bs) > max_bs) max_bs = cabs(bs);
            }
            printf("  S={p<=%2d}: |B_S| in [%.4f, %.4f], sup |P_rem| = %.4f\n",
                   plim, min_bs, max_bs, max_rem_p);
        }
    }
    return 0;
}

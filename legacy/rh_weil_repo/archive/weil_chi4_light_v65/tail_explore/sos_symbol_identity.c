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
       Look at what just happened in sos_b2p_trunc.c:
       1) On R, when P_damp(xi) is positive and large (near a zero of B_inf(xi), i.e. near a zero of L_c(1/2+i xi)),
          |B_inf(xi)|^2 is VERY SMALL (because B_inf(xi) -> 0 at peaks of P_c!!)!
          Wait: specifically, in B^* P_c B on L^2[-a,a]:
          Remember we proved:
            B^* P_c B = - B^* [M_t, B] - ([M_t, B])^* B  (EXACTLY, with NO B^{-1}!)
          Wait: let's check BOTH sides!
          In the Toeplitz symbol on R, B(xi) = sum_{n<=c, odd} mu(n) chi4(n) n^{-1/2} e^{-i xi log n},
          and [M_t, B] has symbol i * B'(xi) (since M_t is i d/dxi, and [i d/dxi, e^{-i xi y}] = y e^{-i xi y}!).
          Wait: on L^2[-a, a], what IS the Toeplitz symbol of -B^* P_c B?!
          On R:
            B^*(xi) P_{full}(xi) B(xi) = - 2 Re( conj(B(xi)) * [M_t, B](xi) ) ? NO!
            Wait: on R, B_inf * B_inf^{-1} = 1, and [M_t, B_inf] B_inf^{-1} = - P_inf^+,
            so B_inf^* P_inf B_inf = B_inf^* (P_inf^+ + (P_inf^+)^*) B_inf
            = - B_inf^* [M_t, B_inf] - ([M_t, B_inf])^* B_inf   (Wait: ONLY if B_inf^* and B_inf commute? NO! B_inf^* is scalar in xi, so they commute on R!!).
            WAIT A SECOND!!
            For the TRUNCATED B_c = sum_{n<=c} mu(n) chi4(n) n^{-1/2} T_n:
            On L^2[-a, a], T_n = 0 for n > c, so B_c = B_inf EXACTLY on L^2[-a, a]!
            WAIT A SECOND!
            DOES B_c^* P_c B_c EQUAL - B_c^* [M_t, B_c] - ([M_t, B_c])^* B_c ON L^2[-a, a]?!
            WAIT A SECOND! Check that carefully!
            P_c^+ = B M_t B^{-1} - M_t = - [M_t, B] B^{-1}.
            Multiply on the right by B:
              P_c^+ B = - [M_t, B] !!
            Take adjoint:
              B^* (P_c^+)^* = - ([M_t, B])^* !!
            WAIT A SECOND!
            In B^* P_c B = B^* P_c^+ B + B^* (P_c^+)^* B:
              B^* P_c^+ B     = - B^* [M_t, B] !
              B^* (P_c^+)^* B = - ([M_t, B])^* B !
            NO B^{-1} APPEARS AT ALL!!
            Wait: check if that's true on L^2[-a, a]!!
            In B^* (P_c^+ B): P_c^+ B = -[M_t, B], so B^* P_c^+ B = - B^* [M_t, B] !
            In (B^* (P_c^+)^*) B: B^* (P_c^+)^* = (P_c^+ B)^* = - [M_t, B]^*, so B^* (P_c^+)^* B = - [M_t, B]^* B !
            SO ON L^2[-a, a], EXACTLY:
              B^* P_c B = - ( B^* [M_t, B] + [M_t, B]^* B ) !!
            AND THEREFORE:
              B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B !!
            WAIT A SECOND!!
            Check the signs!
            Let D_B := [M_t, B] = sum_{n<=c, odd} mu(n) chi4(n) (log n) n^{-1/2} T_n.
            Then:
              [M_t, B] B^{-1} = - P_c^+  (Wait: let's check sign! [M_t, T_n] = +(log n) T_n.
              Wait: B = sum mu chi4 n^{-1/2} T_n.
              [M_t, B] = sum mu chi4 (log n) n^{-1/2} T_n.
              And sum_{d|n} mu(d) log(d) = - Lambda(n) !!
              SO [M_t, B] B^{-1} = - sum_{n<=c} Lambda(n) chi4(n) n^{-1/2} T_n = - P_c^+ !!
              So P_c^+ = - [M_t, B] B^{-1} = B M_t B^{-1} - M_t.
              Wait: check! B M_t B^{-1} - M_t = (B M_t - M_t B) B^{-1} = - [M_t, B] B^{-1} = + P_c^+. YES!
              Therefore:
                P_c^+ B = - [M_t, B]
                B^* (P_c^+)^* = - [M_t, B]^*
              Therefore:
                B^* P_c B = B^* P_c^+ B + B^* (P_c^+)^* B = - B^* [M_t, B] - [M_t, B]^* B.
              And since Q_c = A_c - P_c:
                B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B  !!

       WAIT A SECOND!
       Can we write B^* Q_c B as a SUM OF SQUARES or a clean positivity expression?
       Look at B^* Q_c B:
       Write B^* A_c B + B^* D_B + D_B^* B  where D_B = [M_t, B]!
       Notice:
         (B + A_c^{-1} D_B)^* A_c (B + A_c^{-1} D_B) - D_B^* A_c^{-1} D_B  (if A_c > 0!)
       WAIT A SECOND!
       On the high-frequency tail (n > N_mid), A_c > 0! In fact A_c >= D_arch(N_mid) - pi/2!
       AND even better: what is the size of || D_B || or || [M_t, B] ||?!
       WAIT: [M_t, B] = sum_{n<=c} mu(n) chi4(n) (log n) n^{-1/2} T_n !
       On L^2[-a, a], ||T_n|| = 1, and in Fourier space, D_B(xi) = sum_{n<=c} mu(n) chi4(n) (log n) n^{-1/2} e^{-i xi log n}!
       Wait: what is the maximum of |D_B(xi)| vs |B(xi)|?!
       Let's check in C right now! Wait: ALSO check the OTHER side:
       What about (B^{-1})^* Q_c B^{-1} or B^{-1} Q_c (B^{-1})^*?!
       Let's check BOTH:
       For B^{-1}:
         Q_c = A_c - P_c = A_c + [M_t, B] B^{-1} + (B^{-1})^* [M_t, B]^*
         Wait: what is [M_t, B^{-1}]?
         B^{-1} = sum_{n<=c, odd} chi4(n) n^{-1/2} T_n.
         [M_t, B^{-1}] = sum_{n<=c, odd} chi4(n) (log n) n^{-1/2} T_n !
         And B [M_t, B^{-1}] = - [M_t, B] B^{-1} = + P_c^+ ! (Because B B^{-1} = I => [M_t, B] B^{-1} + B [M_t, B^{-1}] = 0!)
         SO:
           B^{-1} P_c (B^{-1})^* = B^{-1} B [M_t, B^{-1}] (B^{-1})^* + ...
           = [M_t, B^{-1}] (B^{-1})^* + B^{-1} [M_t, B^{-1}]^* !!
         And therefore:
           B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^* !!
       AND MORE GENERALLY, for ANY Dirichlet mollifier M = sum_{n<=c} m_n T_n:
         Wait: M^* P_c M = ... if M = B, P_c^+ B = -[M_t, B] (no B^{-1}!).
         What if M = B^{-1}? Then (B^{-1})^* P_c^+ B^{-1} STILL has B^{-1} on the left? No:
         B^{-1} P_c^+ = B^{-1} B [M_t, B^{-1}] = [M_t, B^{-1}] (no B!).
         Wait: why did [M_t, B] and [M_t, B^{-1}] appear?
         BECAUSE:
         1) If you conjugate Q_c by B (i.e. B^* Q_c B):
            B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
         2) If you conjugate Q_c by (B^{-1})^* (i.e. B^{-1} Q_c (B^{-1})^*):
            B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^*
         3) WAIT A SECOND!! WHAT ABOUT A POLYNOMIAL / RATIONAL COMBINATION, OR RESOLVENT?!
            Wait: why did A_c + 2 M_t appear earlier?
            Let's look at:
              Q_c = A_c - (B M_t B^{-1} - M_t) - ((B^*)^{-1} M_t B^* - M_t)
                  = (A_c + 2 M_t) - B M_t B^{-1} - (B^*)^{-1} M_t B^* !!
            WAIT A SECOND!
            Look at the symbol of B(xi) on R:
              If we only look at the PRIME OPERATOR P_c(xi) vs A_c(xi):
              Why did |B_c(xi)|^2 * (D_arch(xi) - P_damp(xi)) have minimum 0.0000 at c=61?!
              Because at the zeros of B_c(xi), |B_c(xi)|^2 -> 0!!
              Wait: at c=61, DOES B_c(xi) have zeros near the real axis (i.e. |B_c(xi)| gets tiny)?!
              Let's check min |B_c(xi)|, max |B_c(xi)|, and also what happens for:
              - B^* Q_c B
              - B^{-1} Q_c (B^{-1})^*
              - (B + alpha I) or resolvent (I + lambda P_c) or SOS!
    */
    double cs[] = {14.0, 28.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c);
        int c_int = (int)floor(c);
        double min_b = 1e30, max_b = 0.0;
        double min_binv = 1e30, max_binv = 0.0;
        double max_db = 0.0, max_dbinv = 0.0;
        double min_sym_B = 1e30, min_sym_Binv = 1e30;
        for (int k = 0; k <= 4000; k++) {
            double xi = 10.0 + k * 0.25;
            double complex b = 0.0, binv = 0.0, db = 0.0, dbinv = 0.0;
            for (int n = 1; n <= c_int; n += 2) {
                int mu = mobius(n), ch = chi4(n);
                double lgn = log((double)n);
                double complex ph = cexp(-I * xi * lgn);
                double cinv = ch / sqrt((double)n);
                binv += cinv * ph;
                dbinv += cinv * lgn * ph;
                if (mu != 0) {
                    b += mu * cinv * ph;
                    db += mu * cinv * lgn * ph;
                }
            }
            double r0, i0, r1, i1;
            c_psi01(0.75, 0.5 * xi, &r0, &i0, &r1, &i1);
            double d_arch = log(4.0 / M_PI) + r0 + r1 / (4.0 * a);

            /* Symbol of B^* Q_c B on R (approx with P_sym undamped vs damped):
               Wait: on R, B^* A_c B has symbol |B|^2 D_arch,
               and B^* [M_t, B] + [M_t, B]^* B has symbol 2 Re( conj(B) * db ) !
               Let's check |B|^2 D_arch + 2 Re(conj(B) * db) AND |Binv|^2 D_arch - 2 Re(Binv * conj(dbinv))!
            */
            double symB = cabs(b)*cabs(b) * d_arch + 2.0 * creal(conj(b) * db);
            double symBinv = cabs(binv)*cabs(binv) * d_arch - 2.0 * creal(binv * conj(dbinv));
            if (cabs(b) < min_b) min_b = cabs(b);
            if (cabs(b) > max_b) max_b = cabs(b);
            if (cabs(binv) < min_binv) min_binv = cabs(binv);
            if (cabs(binv) > max_binv) max_binv = cabs(binv);
            if (cabs(db) > max_db) max_db = cabs(db);
            if (cabs(dbinv) > max_dbinv) max_dbinv = cabs(dbinv);
            if (symB < min_sym_B) min_sym_B = symB;
            if (symBinv < min_sym_Binv) min_sym_Binv = symBinv;
        }
        printf("c=%.1f:\n", c);
        printf("  |B(xi)| in [%.4f, %.4f], |Binv(xi)| in [%.4f, %.4f]\n", min_b, max_b, min_binv, max_binv);
        printf("  max |dB| = %.4f, max |dBinv| = %.4f\n", max_db, max_dbinv);
        printf("  min(|B|^2 D_arch + 2 Re(B^* dB)) = %.4f\n", min_sym_B);
        printf("  min(|Binv|^2 D_arch - 2 Re(Binv dBinv^*)) = %.4f\n\n", min_sym_Binv);
    }
    return 0;
}

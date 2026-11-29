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
    /* Let's test if Q_c or B^* Q_c B or B^{-1} Q_c (B^{-1})^* has an EXACT or APPROXIMATE
       sum-of-squares / positive-cancellation structure, AND check the exact commutator [M_t, B],
       AND check the exact relation between Q_c, A_c, B, B^{-1} on the high-frequency tail!

       WAIT A SECOND!
       Look at what we found in sos_all_conj.c at c = 61:
       On modes [60..120]:
         Q_c           : eig in [ 0.2...,  8.7...]
         B^T Q_c B     : eig in [ 0.0759, 49.9801]  | B^T A_c B: [0.5795, 28.7035] | -B^T P_c B: [-1.6021, 21.7814]
         B^-1 Q_c B^-T : eig in [ 0.4499, 13.3235]  | B^-1 A_c B^-T: [0.6962, 35.1606] | -B^-1 P_c B^-T: [-24.0575, 1.1980]

       WAIT A SECOND!! LOOK AT THE TWO SIGNS OF P_c UNDER B vs B^{-1}!!
       - Under B^T (.) B:
         -B^T P_c B has eigenvalues in [-1.60, +21.78] (almost POSITIVE!)
         Its negative part is ONLY -1.60, whereas -P_c itself had negative part -4.31!
       - Under B^{-1} (.) B^{-T}:
         -B^{-1} P_c B^{-T} has eigenvalues in [-24.06, +1.20] (almost NEGATIVE!)
         Wait: YET B^{-1} Q_c B^{-T} STILL had min_eig = +0.450 (whereas B^{-1} A_c B^{-T} - 24.06 would be -23.36!!)!
       THAT MEANS:
         In B^{-1} Q_c B^{-T} = B^{-1} A_c B^{-T} - B^{-1} P_c B^{-T}:
         B^{-1} A_c B^{-T} has HUGE positive eigenvalues (up to 35.16!) PRECISELY WHERE B^{-1} P_c B^{-T} is large positive (up to 24.06)!!
         And WHY?!
         Because B^{-1}(xi) = L_c(1/2 + i xi) is LARGE where P_c(xi) is POSITIVE (peaks of L_c), OR wait:
         Look at B^{-1} Q_c B^{-T} upper bound:
           Q_c <= 8.7 (at modes 60..120), while B^{-1} B^{-T} has eigenvalues up to ~7.7, yet B^{-1} Q_c B^{-T} has MAX eigenvalue ONLY 13.32 (even though B^{-1} A_c B^{-T} has 35.16 and B^{-1} P_c B^{-T} has 24.06)!!
           35.16 - 24.06 = 11.10 ~ 13.32!
         THEY CANCEL!!
         In B^{-1} Q_c B^{-T}, A_c and P_c CANCELLED at the peaks of B^{-1} (where P_c > 0 and A_c ~ log xi),
         leaving max_eig(B^{-1} Q_c B^{-T}) = 13.32 (smaller than BOTH 35.16 and 24.06)!
         AND in B^T Q_c B:
         -B^T P_c B has min_eig ONLY -1.60 (not -4.31), because where P_c > 0, |B(xi)|^2 is SMALL!!

       WAIT A SECOND!
       Look closely at WHY -1.60 happened in -B^T P_c B:
       In B^T Q_c B = B^T A_c B + B^T [M_t, B] + [M_t, B]^T B:
       1) On the interval [-a, a], Q_c >= mu * I  <=>  B^T Q_c B >= mu * B^T B  <=>  B^{-1} Q_c B^{-T} >= mu * B^{-1} B^{-T}.
       2) Wait: why did B^T A_c B have min_eig = 0.5795 while B^T (-P_c) B had min_eig = -1.6021?
          Wait: 0.5795 - 1.6021 = -1.02 < 0, so a triangle/Weyl split of B^T Q_c B into (B^T A_c B) + (B^T [M_t, B] + h.c.) STILL gives negative -1.02 on [60..120]!
          What about for higher N (say N = 500, 1000, 2000)?
          Let's check the asymptotic behavior as xi -> infty of:
            lambda_min( B^T Q_c B ) vs lambda_min( B^T A_c B ) + lambda_min( - B^T P_c B ) !
          Wait: as xi -> infty:
            B^T A_c B ~ (log xi) * B^T B !
            At c = 61, min_eig(B^T B) = 0.12977 !
            So for B^T A_c B to beat -1.6021, we need (log xi) * 0.12977 > 1.6021 => log xi > 12.3 => xi > 220,000 !!
          WHOA!! Wait: check if min_eig(-B^T P_c B) stays bounded (~ -1.6) as xi -> infty!
          Let's check on R what sup_xi (|B_c(xi)|^2 * P_damp(xi)) is for c = 14, 28, 61!
          Earlier in sos_b2p_trunc.c we got:
            c = 14: sup(|B_c|^2 * P_damp) = 2.1822   (while min |B_c|^2 = 0.00014!)
            c = 28: sup(|B_c|^2 * P_damp) = 4.0314   (while min |B_c|^2 = 0.00032!)
            c = 61: sup(|B_c|^2 * P_damp) = 6.4377   (while min |B_c|^2 = 0.00003!)
          Notice WHY that happened!
          Wait: at the point xi_0 where B_c(xi_0) is tiny (|B_c|^2 = 0.00003), A_c(xi_0) * |B_c(xi_0)|^2 is ALSO tiny (0.00003 * log xi_0)!
          So if B^T (-P_c) B is negative (-1.60) somewhere, is it negative at a DIFFERENT xi than where |B|^2 is 0.00003?
          Let's check!! On R, compute min_xi ( |B_c(xi)|^2 * (D_arch(xi) - P_damp(xi)) ) vs min_xi( |B_c(xi)|^2 * D_arch(xi) ) + min_xi( -|B_c(xi)|^2 * P_damp(xi) )!
    */
    double cs[] = {14.0, 28.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c);
        int c_int = (int)floor(c);
        double min_b2_d = 1e30, max_b2_p = -1e30;
        double xi_at_max_b2p = 0, d_at_max_b2p = 0, b2_at_max_b2p = 0;
        for (int k = 0; k <= 20000; k++) {
            double xi = 100.0 + k * 0.1;
            double complex b = 0.0;
            double p_damp = 0.0;
            for (int n = 1; n <= c_int; n += 2) {
                int mu = mobius(n), ch = chi4(n);
                double lgn = log((double)n);
                if (mu != 0) b += (mu * ch / sqrt((double)n)) * cexp(-I * xi * lgn);
                double lam = von_mangoldt(n);
                if (lam > 0) p_damp += 2.0 * (lam * ch / sqrt((double)n)) * (1.0 - lgn / (2.0 * a)) * cos(xi * lgn);
            }
            double b2 = cabs(b) * cabs(b);
            double b2p = b2 * p_damp;
            if (b2p > max_b2_p) {
                max_b2_p = b2p;
                xi_at_max_b2p = xi;
                b2_at_max_b2p = b2;
                double r0, i0, r1, i1;
                c_psi01(0.75, 0.5 * xi, &r0, &i0, &r1, &i1);
                d_at_max_b2p = log(4.0 / M_PI) + r0 + r1 / (4.0 * a);
            }
            if (b2 < min_b2_d) min_b2_d = b2;
        }
        printf("c=%.1f: min |B_c|^2 = %.6f | max(|B_c|^2 * P_damp) = %.4f (at xi=%.1f, |B_c|^2=%.4f, D_arch=%.4f)\n",
               c, min_b2_d, max_b2_p, xi_at_max_b2p, b2_at_max_b2p, d_at_max_b2p);
    }
    return 0;
}

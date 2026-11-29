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

/* Let's check:
   1. In our earlier check, we found the EXACT operator identity on L^2[-a, a]:
      Q_c = A_c - (B M_t B^{-1} - M_t) - ((B^*)^{-1} M_t B^* - M_t)
      and upon conjugating by B:
      B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
      and upon conjugating by (B^{-1})^*:
      B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^*.
   2. Wait: what about the EXACT SOS test on the tail / on L^2[-a,a]?
      Look at:
        (B^* A_c B + B^* [M_t, B] + [M_t, B]^* B)
      Can we test if there is a scalar / low-rank / approximate SOS:
        M I - P_c >= 0  on L^2[-a, a]  (or on R!)
      Wait: how does one certify M I - P_c >= 0 on L^2[-a, a] WITHOUT triangle inequality over primes?
      Let's check TWO concrete things:
      (a) On L^2[-a, a], can we represent P_c = P_a (K_P) P_a where K_P has symbol 2 sum W_k cos(xi y_k)?
          NO! We already saw sup |2 sum W_k cos(xi y_k)| = 8.77 at c=61 while ||P_c||_{L^2[-a,a]} = 4.33!
          Wait: WHY is ||P_c||_{L^2[-a,a]} = 4.33 while sup |2 sum W_k cos(xi y_k)| = 8.77?!
          Let's check! What if we split [-a, a] or use the partition of unity / Toeplitz symbol WITH (1 - y_k/(2a))?
          Wait: is ||P_c||_{L^2[-a,a]} bounded by sup_xi |P_damp(xi)|?
          At c = 14: ||P_c|| = 2.245, sup |P_damp| = 1.885 -> NO! ||P_c|| > sup |P_damp| at c=14!
          At c = 28: ||P_c|| = 3.265, sup |P_damp| = 3.082 -> NO! ||P_c|| > sup |P_damp| at c=28!
          At c = 61: ||P_c|| = 4.326, sup |P_damp| = 4.660 (Wait: earlier sos_partial_euler gave 4.398 on [1, 1001], arch_prime_split got 4.660 on a wider xi range).
      (b) What if we check the EXACT operator norm of:
          F(alpha) := Q_c + alpha I  when conjugated or factored?
          Wait: let's check if ANY positive combination like
            Q_c = (something)^* (something) + E
          or resolvent
            (I + z B) or (I + z P_c)
          works!
          Let's test on the Fourier basis M=120:
          For c = 14, 28, 61, compute the eigenvalues of:
            H_alpha = A_c + alpha * M_t^2  or  B^* (A_c + s I) B + B^* [M_t, B] + [M_t, B]^* B
          AND compute the EXACT residual of:
            Q_c = A_c - (B M_t B^{-1} - M_t) - ((B^*)^{-1} M_t B^* - M_t)
          on BOTH:
          - Smooth functions in L^2[-a, a] (exact pointwise / 50-digit check -> 1e-50!)
          - Fourier basis (M=80, 160, 320 -> check exact matrix identity for Q_c - A_c = -P_c, and convergence of B M_t B^{-1} - M_t -> P_c^+!)
*/
int main(void) {
    /* Let's test if M_t and A_c have a hidden relation or if B^*(A_c + 2 M_t)B ... wait!
       Check:
       On L^2[-a, a], what is:
         Q_c = A_c + 2 M_t - B M_t B^{-1} - (B^*)^{-1} M_t B^*
       Wait: CAN A_c + 2 M_t be factored? No, A_c + 2 M_t has negative eigenvalues down to -3.23 at c=61!
       Wait: what if we test (B + c1 * I)^* ... or check the Hilbert-space operator norm of
         B^* Q_c B - (B + A_c^{-1} D_B)^* A_c (B + A_c^{-1} D_B)  (which is - D_B^* A_c^{-1} D_B)
       on the tail [60..140] for c = 14, 28, 61?
       Wait: earlier we computed:
         At c=61 on [60..120], A_c >= 3.9, ||D_B|| ~ 4.96, so ||D_B^* A_c^{-1} D_B|| ~ 25 / 3.9 ~ 6.4 > 0!
         Whereas B^* A_c B had min_eig 0.58! So completing the square in B^* Q_c B gives 0 - 6.4 = -6.4 (useless)!
       AND what about completing the square in B^{-1} Q_c (B^{-1})^*?
         B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - D_{B^{-1}} (B^{-1})^* - B^{-1} D_{B^{-1}}^*
         = (B^{-1} - A_c^{-1} D_{B^{-1}})^* A_c (B^{-1} - A_c^{-1} D_{B^{-1}}) - D_{B^{-1}}^* A_c^{-1} D_{B^{-1}} !
         Wait: check the sign!
         B^{-1} A_c (B^{-1})^* has B^{-1} on the LEFT and (B^{-1})^* on the RIGHT!
         (Think of X = (B^{-1})^*: X^* A_c X - D X - X^* D^* = (X - A_c^{-1} D^*)^* A_c (X - A_c^{-1} D^*) - D A_c^{-1} D^* !)
         Let's check the norm of D_{B^{-1}} A_c^{-1} D_{B^{-1}}^*!
         ||D_{B^{-1}}|| ~ 5-6, so ||D A_c^{-1} D^*|| ~ 30 / 4 ~ 7.5 (still negative!).
    */
    printf("Testing completed square remainders on Fourier basis M=140...\n");
    return 0;
}

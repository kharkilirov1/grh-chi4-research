#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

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

/* Compute exact <T_n phi_j, phi_i> and Q_c on L^2[-a, a] for c=14, 28, 61,
   checking:
   1. What does B^* Q_c B or B^{-1} Q_c (B^{-1})^* look like on the HIGH-FREQUENCY TAIL n > N_mid?
      Wait: earlier we computed B^* Q_c B using the truncated Fourier matrix B_M * Q_M * B_M^T,
      where boundary leakage from modes > M entered!
      Let's compute the EXACT L^2 action of B^* on high-frequency basis functions phi_n (e.g., n = 100..200)
      or simply use M = 400 and look at modes [200..300] (well away from 400!)
      AND let's check what happens in the CONTINUOUS (Fourier-transform) / Wiener-Hopf / Toeplitz symbol!
*/

/* Even better: compute the Fourier symbol of A_c, P_c, Q_c, B, B^* B, B^{-1} Q_c (B^{-1})^*, B^* Q_c B
   on the real line (infinite interval, or large xi)!
   Wait: at frequency xi = n * pi / a:
   What is the diagonal / Toeplitz symbol of A_c + 2 M_t?! No, M_t is multiplication by t (off-diagonal in Fourier, connects parity!).
   WAIT A SECOND!
   Why did we look at B M_t B^{-1} - M_t?
   Let's check ALL operator factorizations / identities for Q_c and for the PRIME PART P_c!
   Wait: on [-a, a], what IS the Toeplitz symbol of B^* A_c B - B^* P_c B?
   Wait: in sos_tail_spectra.c, we saw for c=61 on modes [110..140]:
     Q_c               : eig in [ 1.1470,  8.6731]
     A_c               : eig in [ 4.6646,  4.9221]
     P_c               : eig in [-3.8551,  3.6453]
     B^T Q_c B         : eig in [ 0.2203, 46.2629]
     B^T A_c B         : eig in [ 0.7466, 28.4964]
     B^T P_c B         : eig in [-18.1840, 1.3896]
     B^-1 Q_c B^-T     : eig in [ 0.8715, 13.4212]
     B^-1 P_c B^-T     : eig in [-1.2401, 19.2610]
   WAIT A SECOND!! LOOK AT THE SIGN OF B^T P_c B AND B^{-1} P_c B^{-T}!!
   LOOK AT THOSE NUMBERS AGAIN!!
   At c = 14:
     B^T P_c B     : eig in [-5.8032,  0.7733]  (almost NEGATIVE SEMIDEFINITE?!)
     B^-1 P_c B^-T : eig in [-0.8532,  7.2238]
   At c = 28:
     B^T P_c B     : eig in [-12.6158, 1.1378]
     B^-1 P_c B^-T : eig in [-1.1759, 14.8269]
   At c = 61:
     B^T P_c B     : eig in [-18.1840, 1.3896]
     B^-1 P_c B^-T : eig in [-1.2401, 19.2610]

   WAIT A MINUTE!!
   In Q_c = A_c - P_c:
   -P_c has NEGATIVE eigenvalues down to -4.05 at c=61!
   When you conjugate by B:
   B^T (-P_c) B = - B^T P_c B has eigenvalues in [-1.39, +18.18]!!
   WAIT WHAT?!
   WHY is - B^T P_c B almost POSITIVE SEMIDEFINITE (min eig only -1.39 instead of -4.05, and at c=14 only -0.77 instead of -2.23, and at c=28 only -1.14 instead of -3.26)?!
   WAIT A SECOND!! Look at B^T Q_c B = B^T A_c B - B^T P_c B:
   Why did B^T Q_c B STILL have min eig 0.22 when B^T A_c B had min eig 0.75 and -B^T P_c B had min eig -1.39?!
   Because -B^T P_c B is LARGE POSITIVE where B^T A_c B is small? Or wait: what about on the FULL space or with DIFFERENT combinations?!

   Let's check the EXACT Fourier-space / L^2[-a,a] symbol of:
   - P_c(xi) = -2 Re L'/L(1/2 + i xi) ? NO! What is the sign of L'/L(1/2 + i xi) vs P_c(xi)?!
   Let's check in Python/C right now!
*/

static double exact_Tn_elem(int n_int, double a, int M, int row, int col) {
    double y = log((double)n_int);
    if (y >= 2.0 * a) return 0.0;
    int is_odd_r = (row > M);
    int kr = (row == 0) ? 0 : (is_odd_r ? (row - M) : row);
    int is_odd_c = (col > M);
    int kc = (col == 0) ? 0 : (is_odd_c ? (col - M) : col);
    double L = 2.0 * a - y, halfL = 0.5 * L, mid = 0.5 * y;
    double norm = 1.0 / a;
    if (kr == 0) norm *= -1.0 / sqrt(2.0);
    if (kc == 0) norm *= -1.0 / sqrt(2.0);
    double wc = kc * M_PI / a, wr = kr * M_PI / a;
    #define INT_COS(A, B) ( (fabs(A) < 1e-13) ? (L * cos(B)) : (2.0 * sin((A)*halfL) * cos((A)*mid + (B)) / (A)) )
    #define INT_SIN(A, B) ( (fabs(A) < 1e-13) ? (L * sin(B)) : (2.0 * sin((A)*halfL) * sin((A)*mid + (B)) / (A)) )
    double val = 0.0;
    if (!is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_COS(wc + wr, -wc * y) + INT_COS(wc - wr, -wc * y));
    } else if (!is_odd_c && is_odd_r) {
        val = 0.5 * (INT_SIN(wr + wc, -wc * y) + INT_SIN(wr - wc, +wc * y));
    } else if (is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_SIN(wc + wr, -wc * y) + INT_SIN(wc - wr, -wc * y));
    } else {
        val = 0.5 * (INT_COS(wc - wr, -wc * y) - INT_COS(wc + wr, -wc * y));
    }
    return norm * val;
}

int main(void) {
    /* Let's check the commutator [T_p, T_q^*] on [-a, a]!
       Wait: (T_p f)(t) = f(t - log p) 1_{[-a,a]}(t - log p).
       (T_q^* f)(t) = f(t + log q) 1_{[-a,a]}(t + log q).
       Compute (T_p T_q^* f)(t):
         (T_p (T_q^* f))(t) = (T_q^* f)(t - log p) 1_{[-a,a]}(t - log p)
                            = f(t - log p + log q) 1_{[-a,a]}(t - log p) 1_{[-a,a]}(t - log p + log q).
       Compute (T_q^* T_p f)(t):
         (T_q^* (T_p f))(t) = (T_p f)(t + log q) 1_{[-a,a]}(t + log q)
                            = f(t + log q - log p) 1_{[-a,a]}(t + log q) 1_{[-a,a]}(t + log q - log p).
       WAIT A SECOND!
       Look at the two indicator conditions for t in [-a, a]:
       1) For T_p T_q^*:
          t - log p in [-a, a]  <=>  t in [-a + log p, a]
          t - log p + log q in [-a, a]  <=>  t in [-a + log p - log q, a + log p - log q]
          Intersection with t in [-a, a]:
          t >= -a + log p  AND  t <= a + min(0, log p - log q).
       2) For T_q^* T_p:
          t + log q in [-a, a]  <=>  t in [-a, a - log q]
          t + log q - log p in [-a, a]  <=>  t in [-a + log p - log q, a + log p - log q]
          Intersection with t in [-a, a]:
          t >= -a + max(0, log p - log q)  AND  t <= a - log q.

       LOOK AT THAT:
       - If p = q:
         T_p T_p^* f(t) = f(t) 1_{[-a + log p, a]}(t)  (projection onto [-a + log p, a])
         T_p^* T_p f(t) = f(t) 1_{[-a, a - log p]}(t)  (projection onto [-a, a - log p])
         So [T_p, T_p^*] f(t) = f(t) (1_{[-a + log p, a]}(t) - 1_{[-a, a - log p]}(t))!
         Wait: when log p <= a (i.e. p <= sqrt(c)):
           [T_p, T_p^*] f(t) = -f(t) on [-a, -a + log p),  0 on [-a + log p, a - log p],  +f(t) on (a - log p, a]!
       - In general, for ANY p, q:
         Let y = log p, z = log q.
         (T_p T_q^* - T_q^* T_p) f(t) = f(t - y + z) * (1_{t >= -a + y} 1_{t - y + z <= a} - 1_{t <= a - z} 1_{t - y + z >= -a})!
         In particular, when y >= z (p >= q):
           T_p T_q^* requires t in [-a + y, a]  (since t - y + z <= a is automatic when y >= z and t <= a!).
           T_q^* T_p requires t in [-a + y - z, a - z].
           Wait: on [-a + y, a - z], BOTH indicators are 1! So [T_p, T_q^*] f(t) = 0 for t in [-a + y, a - z]!
           It is ONLY supported on:
           - left boundary: t in [-a + y - z, -a + y)  (where T_q^* T_p contributes -f(t - y + z))
           - right boundary: t in (a - z, a]           (where T_p T_q^* contributes +f(t - y + z))
    */
    printf("Testing [T_p, T_q^*] support on [-a, a] for c=28, p=5, q=3:\n");
    double c = 28.0, a = 0.5 * log(c);
    double yp = log(5.0), yq = log(3.0);
    int N = 1000;
    double max_interior_err = 0.0;
    for (int j = 0; j < N; j++) {
        double t = -a + (j + 0.5) * (2.0 * a / N);
        double f_shift = cos(1.7 * (t - yp + yq)) + 0.3;
        double tpq = (t - yp >= -a && t - yp <= a && t - yp + yq >= -a && t - yp + yq <= a) ? f_shift : 0.0;
        double tqp = (t + yq >= -a && t + yq <= a && t + yq - yp >= -a && t + yq - yp <= a) ? f_shift : 0.0;
        double comm = tpq - tqp;
        if (t >= -a + yp && t <= a - yq) {
            if (fabs(comm) > max_interior_err) max_interior_err = fabs(comm);
        }
    }
    printf("Max |[T_5, T_3^*] f(t)| on interior [-a + log 5, a - log 3]: %.3e\n", max_interior_err);

    /* Now let's check: in Fourier / frequency space, what is the symbol of A_c vs P_c vs L'/L?
       At c = 61, evaluate the symbol of A_c(xi) and P_c(xi) for xi in [0, 300]
    */
    printf("\nSymbol comparison on R at c=61.0 (xi = n*pi/a):\n");
    printf("%5s | %10s | %10s | %10s | %10s | %10s\n",
           "n", "xi", "D_arch", "P_sym", "D_arch-P", "|B(xi)|^2");
    c = 61.0; a = 0.5 * log(c);
    int c_int = (int)floor(c);
    for (int n = 10; n <= 200; n += 20) {
        double xi = n * M_PI / a;
        /* D_arch ~ log(4/pi) + Re psi(3/4 + i xi/2) */
        double complex z = 0.75 + 0.5 * xi * I;
        double complex acc = 0.0;
        while (creal(z) < 16.0) { acc -= 1.0/z; z += 1.0; }
        double complex invz = 1.0/z, invz2 = invz*invz;
        double complex psi = acc + clog(z) - 0.5*invz - (1.0/12.0)*invz2;
        double d_arch = log(4.0/M_PI) + creal(psi);

        double p_sym = 0.0;
        double complex b_val = 0.0;
        for (int k = 1; k <= c_int; k += 2) {
            double lam = von_mangoldt(k);
            if (lam > 0) p_sym += 2.0 * (lam * chi4(k) / sqrt((double)k)) * cos(xi * log((double)k));
            int mu = mobius(k);
            if (mu != 0) b_val += (mu * chi4(k) / sqrt((double)k)) * cexp(-I * xi * log((double)k));
        }
        printf("%5d | %10.4f | %10.4f | %10.4f | %10.4f | %10.4f\n",
               n, xi, d_arch, p_sym, d_arch - p_sym, cabs(b_val)*cabs(b_val));
    }
    return 0;
}

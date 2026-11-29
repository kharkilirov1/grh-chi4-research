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

static void compute_SD(double c, int Nmax, double *S, double *D, double *a_out, PrimePower *pp, int *npp_out) {
    double a = 0.5 * log(c), two_a = 2.0 * a;
    int npp = get_prime_powers(c, pp, 64);
    *a_out = a; *npp_out = npp;
    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) { alphas[j] = 2.0 * j + 1.5; c_pows[j] = exp(-alphas[j] * two_a); }
    double log4pi = log(4.0 / M_PI);
    for (int m = 1; m <= Nmax; m++) {
        double wm = m * M_PI / a, wm2 = wm * wm;
        double r0, i0, r1, i1;
        c_psi01(0.75, 0.5 * wm, &r0, &i0, &r1, &i1);
        double ts = 0.0, tc = 0.0;
        for (int j = 0; j < J; j++) {
            double al = alphas[j], al2 = al * al, denom = al2 + wm2;
            ts += c_pows[j] * wm / denom;
            tc += c_pows[j] * (al2 - wm2) / (denom * denom);
        }
        double am = 0.5 * i0 - ts;
        double diag_arch = log4pi + r0 + r1 / (4.0 * a) - tc / a;
        double sm_P = 0.0, diag_P = 0.0;
        for (int k = 0; k < npp; k++) {
            double ang = wm * pp[k].y;
            sm_P += pp[k].W * sin(ang);
            diag_P += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(ang);
        }
        S[m] = am + sm_P;
        D[m] = diag_arch - diag_P;
    }
}

/* Check the exact Toeplitz symbol of the prime part:
   Wait: for a single prime power (W, theta = pi y / a in (0, 2*pi)):
   The quadratic form on [-a, a] for odd basis e_n(t) = sin(n pi t / a)/sqrt(a) is:
     -W * [ 2(1 - theta/(2*pi)) cos(n theta)  on diag,
            (sin(m theta) - sin(n theta))/(pi (n - m))  off-diag (without (-1)^{n-m}, or with (-1)^{n-m} in u_n=(-1)^n c_n) ]
   Let's check the EXACT Fourier series of the Toeplitz symbol of:
     (sin(m th) - sin(n th)) / (pi (n - m))
   WAIT A SECOND!
   sin(m th) - sin(n th) = 2 cos((n+m)th/2) sin((m-n)th/2).
   That's NOT Toeplitz! Wait: why did SPEC say:
     "Divided-difference part of sin(omega_n y_k): Toeplitz, symbol bounded by max(theta, 2pi-theta), theta = pi y_k/a."
   Aha! Let's check what operator on L^2(T) has matrix elements:
     -2 (1 - th/(2pi)) cos(n th)  (diag) +  (sin(m th) - sin(n th)) / (pi (n - m))  (offdiag)!
   Notice:
     (sin(m th) - sin(n th)) / (pi (n - m)) = -(1/pi) int_0^th cos( (m-n)? NO, cos(m x) * ... )
     Wait:
       int_{-a}^a f(t) * [ delta(t - y) + ... ] ?
     No! Compute <sin(n pi t/a), f(t - y)> on [0, a] or [-a, a]!
     On [-a, a], if you extend odd/even and translate by y:
       <e_n, T_y e_m> = (1/a) int_{-a}^a sin(n pi t/a) sin(m pi (t - y)/a) dt  (if extended periodically? No, truncated to [-a, a]!)
     Wait: if truncated to [-a, a]:
       (1/a) int_{-a+y}^a sin(n pi t/a) sin(m pi (t - y)/a) dt
       HAS cos(n th) on the diagonal with weight (1 - y/(2a)), AND off-diagonal (sin(m th) - sin(n th))/(n-m)!!
     LET'S CHECK THAT!
     Wait: in the Weil explicit formula, the prime-power contribution to Q(f) is:
       -2 sum_k W_k Re int_{-a}^a f(t) \overline{f(t - y_k)} dt !!
       (where f is supported on [-a, a], so f(t - y_k) is 0 if t - y_k < -a, i.e. t < -a + y_k!)
     WAIT A SECOND!
     For ANY real/complex function f in L^2[-a, a]:
       | int_{-a}^a f(t) f(t - y_k) dt | <= ||f||_{L^2[-a,a]}^2 !!
     NO! Wait: is that true?! YES, by Cauchy-Schwarz on L^2[-a, a], because f is supported on [-a, a]!!
     Let's check the constant in SPEC.md:
       D_m = diag_arch - sum_k 2 W_k (1 - y_k/(2a)) cos(omega_m y_k)
       Look at the factor: 2 W_k (1 - y_k/(2a)) cos(omega_m y_k)!
       For m=0 (constant function f(t) = 1/sqrt(2a) on [-a,a]):
       int_{-a+y_k}^a (1/(2a)) dt = (2a - y_k)/(2a) = 1 - y_k/(2a)!!
       And the coefficient in D_0 is -2 W_k (1 - y_k/(2a))!
     SO IN L^2[-a, a], THE ENTIRE PRIME SUM (BOTH DIAGONAL cos AND OFF-DIAGONAL Hankel + DivDiff) IS JUST THE TRANSLATION OPERATOR:
       (f, P f) = - sum_k 2 W_k * int_{-a+y_k}^a f(t) f(t - y_k) dt !!
     WAIT A SECOND! Let's verify this numerically in C on [1001, 1800] and [1, 200]!
     If that's true, then ||P||_{L^2} <= 2 sum_k |W_k|? Wait: for c=61, 2 sum_k |W_k| = 23.74!
     Wait: why did we get ||Q_prime_full||_2 = 4.64 at c=61 instead of 23.74?!
     BECAUSE chi4(p) HAS ALTERNATING SIGNS, AND for high-frequency f = sum_{n > N} c_n e_n(t),
     you can integrate by parts or group prime powers, OR check the symbol of P(t) + arch(t)!!
     Even better: what IS the L^2[-a, a] operator of the ARCHIMEDEAN part on high frequencies n > N?
     D_n^{arch} ~ log(2n/a)!
     Wait: if you have a Sobolev/logarithmic symbol log(n) - sum_k 2 W_k T_{y_k},
     for a single prime power, ||2 W_k T_{y_k}||_2 <= 2 |W_k|,
     so WITHOUT any chi4 cancellation, ||Q_prime|| <= 2 sum_k |W_k| = 23.74 (still > log(2*1000/a) = 6.9!).
     Aha! THAT'S why you MUST capture the chi4 sign cancellations (either via finite windows / Schur / banded Cholesky / Toeplitz symbol) to keep N ~ hundreds instead of N ~ e^{24}!!
*/
int main(void) {
    /* Let's verify the EXACT identity: Q_prime = sum_k (-2 W_k) * translation(y_k) on [-a, a]! */
    double c = 61.0;
    double a = 0.5 * log(c);
    PrimePower pp[64];
    int npp = get_prime_powers(c, pp, 64);

    /* Compare (1) direct L^2 norm of T_{y_k} vs (2) Q_prime matrix norm on [1, 400] and [1000, 1400] */
    /* Also check: what is the min eigenvalue of the Toeplitz symbol of the prime part?
       Wait: on L^2[-a, a], f(t) = sum_n c_n sin(n pi t/a) / sqrt(a) (odd).
       What is (f, P f) when f only has frequencies n > N?
       On high frequencies, D_n^{arch} ~ log(2n/a).
       How does Q_prime act on f?
       For f(t) = sum_n c_n (-1)^n sin(n pi t / a)/sqrt(a),
       f(t - y_k) shifts by y_k.
       In Fourier space, a localized wavepacket around frequency n has P ~ sum_k (-2 W_k) cos(n omega_1 y_k) ??
       WAIT A SECOND!
       Look at the matrix Q_{nm} at c=61 in our window scan!
       At n0 = 200: min_Qnn_od = 2.348, odd_min = 1.310 -> difference is ONLY 1.04!!
       At n0 = 492: min_Qnn_od = 2.999, odd_min = 1.766 -> difference is ONLY 1.23!!
       At n0 = 1211: min_Qnn_od = 3.083, odd_min = 2.308 -> difference is ONLY 0.77!!
       HOLD ON!!
       Why is min_eig(window) ONLY ~0.8 to 1.2 BELOW min(Q_nn), even though ||Q_prime||_2 = 4.64?!
       Let's check the ACTUAL spectrum of Q_arch vs Q_prime on [1001, 1800]!
    */
    int Nmax = 3000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    compute_SD(c, Nmax, S, D, &a, pp, &npp);

    /* Print Q_nn, D_arch(n), D_prime(n) at the worst diagonal indices in [200, 2000] */
    double min_q = 1e30; int min_n = -1;
    for (int n = 200; n <= 2000; n++) {
        if (D[n] < min_q) { min_q = D[n]; min_n = n; }
    }
    printf("c=61 min D[200..2000] = %.4f at n=%d\n", min_q, min_n);
    for (int n = min_n - 3; n <= min_n + 3; n++) {
        double wm = n * M_PI / a;
        double dp = 0.0;
        for (int k = 0; k < npp; k++) dp += -2.0 * pp[k].W * (1.0 - pp[k].y / (2.0 * a)) * cos(wm * pp[k].y);
        printf("  n=%d: D=%.4f (D_arch=%.4f, D_prime=%.4f), S=%.4f\n", n, D[n], D[n] - dp, dp, S[n]);
    }
    free(S); free(D);
    return 0;
}

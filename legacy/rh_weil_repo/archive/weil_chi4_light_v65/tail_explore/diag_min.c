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

static void compute_SD(double c, int Nmax, double *S, double *D, double *a_out) {
    double a = 0.5 * log(c), two_a = 2.0 * a;
    *a_out = a;
    PrimePower pp[64];
    int npp = get_prime_powers(c, pp, 64);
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

/* Test a RIGOROUSLY computable IMS variant:
   Instead of IMS directly on Q (where E_far has 1/m entries),
   what if we decompose Q|_{n>N} = Q_arch|_{n>N} + Q_prime|_{n>N},
   OR what if we use a Toeplitz/Hankel decomposition where:
     Q|_{n>N} = (Q_diag_arch + Q_prime_diag + Q_prime_divdiff) + Hankel!
   No, wait: what if we use IMS on Q_diag + Q_prime_local, OR what is the exact IMS error norm if we bound:
     ||E||_2 <= ||E_near||_Schur + ||E_far||_2 ??
   Wait: can we bound ||E_far||_2 rigorously?
   For |km - kn| >= 2, E_{nm} = Q_{nm}.
   In fact, E_far = Q - sum_r chi_r Q chi_r (for near) ... wait:
   If you have E_far with entries Q_{nm} * 1_{|km - kn| >= 2}:
   Wait: Q_{nm} = Hankel(S) + DivDiff(S)!
   For DivDiff(S), the kernel is (S_m - S_n)/(pi(n-m)), which for |m - n| >= delta * n IS NOT smaller in l^2 than the full Hilbert transform!
   HOWEVER, look at ||E||_2 in diag_bounds.c:
     ||E||_2 = 0.852 (c=28), 0.957 (c=45), 1.073 (c=61)!!
   Why was ||E||_2 ONLY 1.073?!
   Because E is a COMMUTATOR [chi, Q], NOT Q_far!
   Wait: for a smooth partition of unity chi_r(n), E_{nm} = -1/2 sum_r (chi_r(n) - chi_r(m))^2 Q_{nm}:
   For ANY Hankel-like or Toeplitz-like kernel K(n-m) ~ c_k / (n-m),
   the commutator sum_r chi_r(n) [K, chi_r] has operator norm O(max |chi'| * ||K||)? No:
   sum_r (chi_r(n) - chi_r(m))^2 = 2 - 2 sum_r chi_r(n) chi_r(m).
   For a SINGLE prime power (S_n = W_k sin(n th_k)), what is the true l^2 norm of E^{(k)} vs Schur norm?!
   And what if we check:
   1) What is the ACTUAL min_eig of T_N = Q|_{n>N} on a finite prefix [N+1, N+6000] vs [N+1, N+3000]?
   2) How does Q_{n>N} behave in the asymptotic regime (large n)?
*/
int main(void) {
    /* Let's check exact min_eig of [N+1, N+400] for N=200, 400, 600, 800, 1000, 1200, 1500, 2000 at c=28, 45, 61
       just to have crisp numbers, and verify where inf_{n>N} Q_nn and min_eig sit. */
    int Nmax = 6000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    double a;
    double cs[] = {28.0, 45.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        compute_SD(c, Nmax, S, D, &a);
        printf("c=%.1f:\n", c);
        int Ns[] = {200, 300, 400, 600, 800, 1000, 1100, 1500, 2000};
        for (int ni = 0; ni < 9; ni++) {
            int N = Ns[ni];
            double min_d_od = 1e30, min_d_ev = 1e30;
            for (int n = N + 1; n <= Nmax; n++) {
                double qod = D[n] - S[n]/(M_PI*n);
                double qev = D[n] + S[n]/(M_PI*n);
                if (qod < min_d_od) min_d_od = qod;
                if (qev < min_d_ev) min_d_ev = qev;
            }
            printf("  N=%4d: min_{[N+1,6000]} Q_nn (od=%.4f, ev=%.4f)\n", N, min_d_od, min_d_ev);
        }
    }
    free(S); free(D);
    return 0;
}

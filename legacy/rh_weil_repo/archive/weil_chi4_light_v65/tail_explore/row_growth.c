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

/* Compute exact Hilbert-Schmidt norm ||E_far||_HS on [N0+1, Nmax] and see how IMS behaves if:
   (1) Far off-diagonal E_far (non-adjacent windows) is bounded by Hilbert-Schmidt norm sqrt(sum E_nm^2)
       OR Hankel+Toeplitz bound;
   (2) Adjacent windows E_near is bounded by Schur test!
   Wait: let's compute BOTH ||E_near||_Schur and ||E_far||_HS (plus analytic tail > Nmax)!!
   Why? Because for |km - kn| >= 2, m >= ratio * n (or n >= ratio * m), so:
   E_{nm}^2 <= 4 (S_n^2 / m^2 + ...) ~ O(1/m^2) for m >= ratio*n!
   Wait: sum_{n > N0} sum_{m > ratio * n} 4 S_bound^2 / (pi^2 m^2) ~ sum_{n > N0} 4 S_bound^2 / (pi^2 ratio n) -> STILL diverges!
   Aha! Let's check what DOES converge in l^2 for E_{nm}!
   In l^2, why was ||E||_2 = 1.07 (small and finite!) while ||E||_Schur was 18?
   Because E_{nm} = (-1)^{n-m} [ ... ], and (-1)^{n-m} / (n+m) is a HILBERT matrix (norm <= pi, NOT finite HS, NOT finite Schur)!
   WAIT A SECOND!
   Read that again!!
   For distant windows, E_{nm} = Q_{nm} = -2 (-1)^{n-m} (n S_m - m S_n) / (pi (n^2 - m^2))!
   Its l^1 Schur row sum diverges (like log n), AND its Hilbert-Schmidt norm diverges (like log n),
   YET its l^2 operator norm is O(1) (~1.07 at c=61) because it is the sum of a Hilbert matrix + a Toeplitz/Hilbert-transform matrix!!
*/
int main(void) {
    int Nmax = 60000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    double a;
    compute_SD(61.0, Nmax, S, D, &a);

    /* Let's check exact row sum of |Q_{nm}| for n = 5000 vs n = 50000 as m goes to 60000,
       to see the slow log growth of Candidate (a) row sum */
    for (int n = 500; n <= 50000; n *= 2) {
        double r_od = 0.0, r_ev = 0.0;
        double Sn = S[n];
        for (int m = n - 499; m <= 60000; m++) {
            if (m <= 500 || m == n) continue;
            double denom = M_PI * ((double)n * (double)n - (double)m * (double)m);
            r_od += fabs(2.0 * ((double)n * S[m] - (double)m * Sn) / denom);
            r_ev += fabs(2.0 * ((double)m * S[m] - (double)n * Sn) / denom);
        }
        printf("c=61 n=%5d: Q_nn=%.3f, S_n=%.3f, trunc_row_od=%.3f, trunc_row_ev=%.3f\n",
               n, D[n] - Sn/(M_PI*n), Sn, r_od, r_ev);
    }
    free(S); free(D);
    return 0;
}

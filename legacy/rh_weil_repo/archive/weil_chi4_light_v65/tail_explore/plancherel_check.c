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

/* Check candidate (a') / (b') / (c'):
   Wait: why does the window min_eig grow like log(n) - O(1), with actual min_eig at c=61:
   N=200: 1.31, N=600: 1.90, N=1100: 2.31?
   Let's check TWO things:
   1. In Candidate (c) IMS: what if the partition of unity chi_r has CONSTANT-plus-growing width,
      AND we compute the ACTUAL operator norm ||E||_2 vs Schur bound?
      Wait: why did IMS Schur bound give 4.8 to 18.8?
      Because in IMS, the far-from-diagonal part of Q_{nm} is ~ 2(-1)^{n-m} S_n / (pi m), which is NOT small in l^1!
      Wait: what if in Candidate (b) SPLIT, instead of bounding DivDiff by sum_k |W_k| max(th, 2pi-th)/pi,
      we examine the ACTUAL Toeplitz symbol of Q_prime (diag_P + DivDiff_P) OR how Q_prime behaves on [-a, a]?!
   2. Wait: let's check the EXACT Fourier/Toeplitz symbol of the prime part on [-a, a]!
      Earlier we saw:
      (f, Q_prime f) = -sum_k 2 W_k Re int_{-a+y_k}^a f(t) f(t - y_k) dt.
      What if we decompose the Toeplitz/convolution part on [-a, a] into a smooth window or check the
      symbol of D_diag_arch - P?
      Wait: in t-space on [-a, a], Q_a is a pseudodifferential operator:
      D_n^{arch} ~ log(2n/a) is diagonal in n, and Q_prime is a sum of shifts in t!
      On the subspace n > N:
      Wait: why did ||Q_prime||_2 on [1001, 1800] equal ONLY 4.64 at c=61 (whereas sum|W|=11.87 and 2 sum|W|=23.74)?!
      Let's check if ||Q_prime||_2 on ALL of [1, 1800] is also ~4.64 or larger!
      Wait: if ||Q_prime||_2 on L^2[-a, a] is <= 4.7 (rigorously!), then D_arch(n) - 4.7 > 0.5 when D_arch(n) > 5.2,
      which happens at N ~ 200!!
      HOLD EVERYTHING!!
      READ THAT AGAIN!!
      Let's check what ||Q_prime||_2 IS on L^2[-a, a] (all modes n=0..3000) AND why it is ~4.64 instead of 23.74!!
      Wait: on L^2[-a, a], Q_prime is:
        (f, P f) = -sum_k 2 W_k int_{-a+y_k}^a f(t) f(t - y_k) dt  (or even + odd combined)!
      Wait: for f(t) in L^2[-a, a], let g(t) = f(t) (odd or even).
      (f, P f) = int_{-a}^a f(t) * (sum_k -W_k [ f(t - y_k) 1_{t-y_k >= -a} + f(t + y_k) 1_{t+y_k <= a} ]) dt !
      That's a CONVOLUTION on [-a, a] with the signed measure:
        mu_P(y) = -sum_k W_k (delta(y - y_k) + delta(y + y_k)) !!
      By Plancherel on R (extending f by 0 outside [-a, a]!!):
        (f, P f) = (1/(2*pi)) int_{-infty}^{infty} |f_hat(xi)|^2 * M_P(xi) dxi !!
      where
        M_P(xi) = -sum_k 2 W_k cos(xi y_k) !!
      THEREFORE, FOR EVERY f in L^2[-a, a] (EVEN AND ODD SECTORS, ALL n >= 0):
        ||P||_{L^2[-a, a] -> L^2[-a, a]} <= sup_{xi in R} | sum_k 2 W_k cos(xi y_k) | !!
      WAIT A SECOND!! IS THAT TRUE?!
      Let's check sup_{xi in R} | sum_k 2 W_k cos(xi y_k) | at c = 28, 45, 61 RIGHT NOW!!
*/
int main(void) {
    int Nmax = 3000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    PrimePower pp[64]; int npp; double a;

    double cs[] = {28.0, 45.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        compute_SD(c, Nmax, S, D, &a, pp, &npp);
        /* Scan xi in [0, 5000] with step 0.005 to find max |sum_k 2 W_k cos(xi y_k)| and min/max of -sum_k 2 W_k cos(xi y_k) */
        double max_abs = 0.0, min_val = 1e30, max_val = -1e30;
        double xi_at_min = 0.0;
        for (int s = 0; s <= 1000000; s++) {
            double xi = s * 0.005;
            double val = 0.0;
            for (int k = 0; k < npp; k++) {
                val += -2.0 * pp[k].W * cos(xi * pp[k].y);
            }
            if (fabs(val) > max_abs) max_abs = fabs(val);
            if (val < min_val) { min_val = val; xi_at_min = xi; }
            if (val > max_val) max_val = val;
        }
        /* Also check on finite xi <= 100000 */
        printf("c=%.1f (npp=%d): sup_{xi<=5000} |2 sum W_k cos(xi y_k)| = %.4f, min(-2 sum W_k cos) = %.4f (@xi=%.2f), max = %.4f\n",
               c, npp, max_abs, min_val, xi_at_min, max_val);
        /* Wait: what is ||P||_2 on [1, 1000] odd and even? Let's check D_arch(N) + min_val vs 0.5! */
        double diag_arch_at_N[6] = {0};
        int check_Ns[] = {100, 200, 300, 500, 1000, 1500};
        for (int ni = 0; ni < 6; ni++) {
            int n = check_Ns[ni];
            double wm = n * M_PI / a;
            double r0, i0, r1, i1;
            c_psi01(0.75, 0.5 * wm, &r0, &i0, &r1, &i1);
            double darch = log(4.0/M_PI) + r0 + r1/(4.0*a);
            printf("    N=%4d: D_arch=%.4f | D_arch + min_P(xi<=5000) = %.4f\n", n, darch, darch + min_val);
        }
    }
    free(S); free(D);
    return 0;
}

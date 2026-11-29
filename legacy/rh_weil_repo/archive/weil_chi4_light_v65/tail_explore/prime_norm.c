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

/* Measure:
   1) Exact Toeplitz symbol min_{phi} [ -sum_k 2 W_k (1-y_k/(2a)) cos(phi...) ]?
      WAIT! In Q, the prime contribution is:
      Q_prime = Toeplitz_matrix(symbol F_prime(phi)) + Hankel_prime!
      Let's check F_prime(phi) = sum_k W_k * [ ... ] by evaluating on [0, 2*pi] (10000 grid points)!
   2) Also test Hankel_prime ||H_prime||_2 with Hilbert inequality on Hankel(S_m + S_n) vs Hankel(S_m + S_n) using weighted Cauchy-Schwarz or L^2 norm!
   3) Also check a TWO-SCALE IMS / Schur-banded decomposition:
      What if instead of IMS on Q directly, we test:
      - Banded Schur / IMS ONLY on the localized part? Wait: Q_nm has O(1/|n-m|) decay ONLY from D_n's off-diag? NO!
      The O(1/m) decay of Q_{nm} at fixed n is ONLY in the Hankel part -(S_m + S_n)/(pi(n+m)) + (S_m - S_n)/(pi(n-m)) -> -2 S_n / (pi m)!!
      Wait: why did IMS E_{nm} have a huge far term? Because |Q_{nm}| ~ 2 |S_n| / (pi m)!
      When you split Q = Q_finite_N + ... wait: for ANY partition of unity, sum_r chi_r(n) chi_r(m) - 1 = -1 when |n-m| is large,
      so E_{nm} = Q_{nm} for distant windows! And Q_{nm} = 2(-1)^{n-m} S_n / (pi m) + O(1/m^2), which is NOT Schur-summable in l^1 (1/m diverges),
      EVEN THOUGH its l^2 operator norm is TINY (||E||_2 ~ 1.07 at c=61)!
      Let's check BOTH:
      (i) Can the Toeplitz symbol of the prime part be bounded directly (analytically!)?
      (ii) What is the Hilbert-Schmidt / l^2 norm of the far-IMS error E_far if we use the Hilbert-type / Toeplitz-type structure of Q_nm?!
*/
int main(void) {
    int Nmax = 60000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    PrimePower pp[64]; int npp; double a;

    double cs[] = {28.0, 45.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        compute_SD(c, Nmax, S, D, &a, pp, &npp);
        printf("\n=== c = %.1f (a=%.5f, npp=%d) ===\n", c, a, npp);

        /* Compute exact prime Toeplitz symbol on phi in [-pi, pi]:
           Wait: for odd basis sin(n*pi*t/a) or even cos(n*pi*t/a), what is the exact Toeplitz symbol of
           diag_P(n) + divdiff_P(n, m)?
           Let's compute the exact quadratic form of the prime term on [-a, a]:
           From SPEC.md:
           D_n^{P} = -sum_k 2 W_k (1 - y_k/(2a)) cos(omega_n y_k)
           divdiff_P(n, m) = -(-1)^{n-m} sum_k W_k (sin(omega_m y_k) - sin(omega_n y_k)) / (pi (n - m))
           Note (-1)^{n-m} * (sin(m th) - sin(n th)) / (pi(n-m)) = (-1)^{n-m+1} * (sin(m th) - sin(n th)) / (pi(m-n))
           Wait: in basis e_n(t) = (-1)^n sin(n pi t / a) / sqrt(a) (Wait: (-1)^n eliminates (-1)^{n-m}!).
           Let f(t) = sum_n c_n (-1)^n e_n(t) where c_n are coefficients.
           In the (-1)^n-twisted Fourier basis phi in [-pi, pi] (so c_n corresponds to (-1)^n e^{i n phi}, i.e., shift phi -> phi + pi):
           Wait: cos(n th_k) = cos(n (th_k)) -> shift by pi gives (-1)^n cos(n th_k)? No, diagonal has NO (-1)^{n-m} because n=m!
           So with u_n = (-1)^n c_n:
             sum_{n,m} c_n c_m (-1)^{n-m} M_{nm} = sum_{n,m} u_n u_m M_{nm}!
           And what is M_{nm} for prime power k (with th_k = pi y_k / a in (0, 2*pi))?
             M_{nn}^{(k)} = -2 W_k (1 - th_k/(2*pi)) cos(n th_k)
             M_{nm}^{(k)} = -W_k (sin(m th_k) - sin(n th_k)) / (pi (n - m))  [wait: check sign!
               Q_{nm}^{odd} = -2 (-1)^{n-m} (n S_m - m S_n) / (pi (n^2 - m^2))
                            = -(-1)^{n-m}/pi * [ (S_m+S_n)/(n+m) + (S_m-S_n)/(n-m) ].
               For S_n^{(k)} = W_k sin(n th_k):
                 -(S_m - S_n)/(pi(n-m)) = +W_k (sin(m th_k) - sin(n th_k)) / (pi (m - n))!
               Let's check at n -> m (l'Hopital):
                 +W_k * th_k * cos(n th_k) / pi !!
               Add M_{nn}^{(k)} = -2 W_k (1 - th_k/(2 pi)) cos(n th_k):
                 total diagonal if we include l'Hopital limit is:
                 W_k cos(n th_k) * [ -2 + th_k/pi - th_k/pi ] = -2 W_k cos(n th_k) !!
             ]
           WAIT A SECOND!! Look at that:
             -2 W_k (1 - th_k/(2*pi)) = -2 W_k + W_k th_k / pi !!
             So M_{nn}^{(k)} + (l'Hopital limit of divdiff at m=n) = -2 W_k cos(n th_k) !!
           Wait: let's check the ACTUAL min/max eigenvalue of Q_prime = diag_P + divdiff_P on [1001, 2000]
           vs the Toeplitz symbol and vs -2 sum|W_k|!
        */
        int n0 = 1001, K = 800;
        double *P = calloc((size_t)K * K, sizeof(double));
        double *H = calloc((size_t)K * K, sizeof(double));
        double *v = malloc(K * sizeof(double));
        double *w = malloc(K * sizeof(double));

        for (int i = 0; i < K; i++) {
            int n = n0 + i;
            double wn = n * M_PI / a;
            double dp = 0.0, sp = 0.0;
            for (int k = 0; k < npp; k++) {
                dp += -2.0 * pp[k].W * (1.0 - pp[k].y / (2.0 * a)) * cos(wn * pp[k].y);
                sp += pp[k].W * sin(wn * pp[k].y);
            }
            P[(size_t)i * K + i] = dp;
            for (int j = i + 1; j < K; j++) {
                int m = n0 + j;
                double wm = m * M_PI / a;
                double sm = 0.0;
                for (int k = 0; k < npp; k++) sm += pp[k].W * sin(wm * pp[k].y);
                double sign = ((n - m) & 1) ? -1.0 : 1.0;
                double dd = -sign * (sm - sp) / (M_PI * (double)(n - m));
                double hk = -sign * (sm + sp) / (M_PI * (double)(n + m));
                P[(size_t)i * K + j] = P[(size_t)j * K + i] = dd;
                H[(size_t)i * K + j] = H[(size_t)j * K + i] = hk;
            }
        }
        /* Power iteration for spectral norm of P, H, and P+H */
        double norms[3];
        double *mats[3] = {P, H, NULL};
        for (int mi = 0; mi < 3; mi++) {
            if (mi == 2) { for (size_t z = 0; z < (size_t)K * K; z++) P[z] += H[z]; }
            double *M = (mi < 2) ? mats[mi] : P;
            for (int i = 0; i < K; i++) v[i] = sin(0.37 * (i + 1)) + 0.5 * cos(1.13 * (i + 1));
            double nrm = 0;
            for (int it = 0; it < 30; it++) {
                double s = 0; for (int i = 0; i < K; i++) s += v[i]*v[i]; s = 1.0/sqrt(s);
                for (int i = 0; i < K; i++) v[i] *= s;
                for (int i = 0; i < K; i++) {
                    double acc = 0; const double *Mi = M + (size_t)i * K;
                    for (int j = 0; j < K; j++) acc += Mi[j] * v[j];
                    w[i] = acc;
                }
                nrm = 0; for (int i = 0; i < K; i++) nrm += w[i]*w[i]; nrm = sqrt(nrm);
                for (int i = 0; i < K; i++) v[i] = w[i];
            }
            norms[mi] = nrm;
        }
        printf("  ||Q_prime_toep||_2 = %.4f | ||H_prime||_2 = %.4f | ||Q_prime_full||_2 = %.4f\n",
               norms[0], norms[1], norms[2]);

        /* Check what the Toeplitz symbol of P actually is in [-a, a]!
           On [-a, a], the prime potential is a Dirac comb V_P(t) = -sum_k 2 W_k (delta(t - y_k) + ...)?
           Wait: in [-a, a], Q has matrix elements <e_n, W e_m>.
           If V(t) is multiplication by a function or convolution, wait:
           cos(n pi y / a) is the Fourier coefficient of delta(t - y)!
           Its symbol at frequency phi (corresponding to position t in [-a, a]) is NOT smooth, it's a sum of cos(n th_k),
           Wait: in the t-basis on [-a, a], the prime part of the Weil quadratic form is:
           -sum_k W_k * [ ... ] — in t-space, it is a sum of translation operators f(t) -> f(t +/- y_k)!!
           Specifically, for f in L^2[-a, a], translation by y_k has L^2 norm <= 1!
           Wait: if the prime part is just translation by y_k on [-a, a], its TOTAL operator norm on L^2[-a, a]
           is bounded by sum_k 2 |W_k|? Let's check: sum_k |W_k| for c=61 is 11.87!
           Yet ||Q_prime_full||_2 on [1001, 1800] was much smaller! Let's check why:
           For fixed window, high-frequency Fourier modes sin(n pi t / a) oscillate, and translations
           by y_k mix modes n and m? NO! Translation by y_k on [-a, a] (with Dirichlet/Neumann cutoff)
           is STILL a bounded operator of norm <= 2 |W_k|! Why was ||Q_prime_full||_2 smaller?
           Because chi4(p) has alternating signs, AND on high frequencies, the symbol is sum_k W_k ...!
        */
        free(P); free(H); free(v); free(w);
    }
    free(S); free(D);
    return 0;
}

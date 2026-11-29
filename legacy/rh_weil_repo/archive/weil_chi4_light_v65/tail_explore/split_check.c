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
        acc0 -= invz;
        acc1 += invz * invz;
        z += 1.0;
    }
    double complex logz = clog(z);
    double complex invz = 1.0 / z;
    double complex invz2 = invz * invz;
    double complex pow_inv = invz2;
    double complex s0 = logz - 0.5 * invz;
    double complex s1 = invz + 0.5 * invz2;
    for (int k = 1; k <= 7; k++) {
        double b = B2k[k - 1];
        s0 -= (b / (2.0 * k)) * pow_inv;
        pow_inv *= invz;
        s1 += b * pow_inv;
        pow_inv *= invz;
    }
    double complex p0 = acc0 + s0;
    double complex p1 = acc1 + s1;
    *re0 = creal(p0); *im0 = cimag(p0);
    *re1 = creal(p1); *im1 = cimag(p1);
}

typedef struct { int pk; double y; double W; } PrimePower;

static int chi4(int n) {
    if ((n & 1) == 0) return 0;
    return (n % 4 == 1) ? 1 : -1;
}

static int get_prime_powers(double c, PrimePower *pp, int max_pp) {
    static const int primes[] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71};
    int nprimes = sizeof(primes)/sizeof(primes[0]);
    int cnt = 0;
    for (int i = 0; i < nprimes; i++) {
        int p = primes[i];
        if ((double)p > c) break;
        double lp = log((double)p);
        long long pk = p;
        int m = 1, cp = chi4(p), cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) {
                pp[cnt].pk = (int)pk;
                pp[cnt].y = m * lp;
                pp[cnt].W = lp * (double)cpm / sqrt((double)pk);
                cnt++;
            }
            pk *= p; m++; cpm *= cp;
        }
    }
    return cnt;
}

static void compute_SD(double c, int Nmax, double *S, double *D,
                       double *out_sum_abs_W, double *out_sum_theta, double *out_a) {
    double a = 0.5 * log(c);
    double two_a = 2.0 * a;
    PrimePower pp[64];
    int npp = get_prime_powers(c, pp, 64);

    double sum_abs_W = 0.0, sum_theta = 0.0;
    for (int k = 0; k < npp; k++) {
        double aw = fabs(pp[k].W);
        sum_abs_W += aw;
        double th = M_PI * pp[k].y / a;
        double mth = fmax(th, 2.0 * M_PI - th) / M_PI;
        sum_theta += aw * mth;
    }
    *out_sum_abs_W = sum_abs_W;
    *out_sum_theta = sum_theta;
    *out_a = a;

    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) {
        alphas[j] = 2.0 * j + 1.5;
        c_pows[j] = exp(-alphas[j] * two_a);
    }
    double log4pi = log(4.0 / M_PI);

    for (int m = 1; m <= Nmax; m++) {
        double wm = m * M_PI / a;
        double wm2 = wm * wm;
        double r0, i0, r1, i1;
        c_psi01(0.75, 0.5 * wm, &r0, &i0, &r1, &i1);
        double tail_sin = 0.0, tail_cos = 0.0;
        for (int j = 0; j < J; j++) {
            double al = alphas[j], al2 = al * al, denom = al2 + wm2;
            tail_sin += c_pows[j] * wm / denom;
            tail_cos += c_pows[j] * (al2 - wm2) / (denom * denom);
        }
        double am = 0.5 * i0 - tail_sin;
        double diag_arch = log4pi + r0 + r1 / (4.0 * a) - tail_cos / a;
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

/* Test a tightened hybrid / operator-split bound at c=28, 45, 61:
   Wait: why did (b) give 43.7 for c=61 when actual min_eig is 1.31 at N=200?!
   1) In Q_a^{odd}, Q = D_diag - H_arch - T_prime_divdiff - H_prime?
      Actually: D_n = log(2n/a) + O(1/n^2) - sum_k 2 W_k (1 - y_k/(2a)) cos(omega_n y_k),
      and the Toeplitz symbol of the PRIME part (both diagonal cos AND offdiag sin divided-diff)
      is NOT positive + negative! Wait:
      In the continuous operator on [-a, a], the prime sum is:
        sum_k 2 W_k * [ -(1 - y_k/(2a)) cos(omega_n y_k) ... ]
      Wait: in the Fourier basis on [-a,a], each prime power k gives a CONSTANT-SIGN or BOUNDED operator
      of norm <= 2 |W_k| (NOT 2|W_k| on diag + 2|W_k| offdiag)!
      Let's check the ACTUAL spectral norm of:
        (i) The full offdiag T_N on [N+1, N+3000]
        (ii) The Hankel part (S_m+S_n)/(pi(n+m)) on [N+1, N+3000]
        (iii) The divided-difference part (S_m-S_n)/(pi(n-m)) on [N+1, N+3000]
        (iv) The arch-only operator Q_arch (no primes, just D_arch and a_n) vs prime operator Q_prime!
*/
static double spectral_norm_power(const double *M, int K, double *v, double *w) {
    for (int i = 0; i < K; i++) v[i] = sin(0.37 * (i + 1)) + 0.5 * cos(1.13 * (i + 1));
    double nrm = 0.0;
    for (int it = 0; it < 25; it++) {
        double s = 0.0;
        for (int i = 0; i < K; i++) s += v[i] * v[i];
        s = 1.0 / sqrt(s);
        for (int i = 0; i < K; i++) v[i] *= s;
        for (int i = 0; i < K; i++) {
            const double *Mi = M + (size_t)i * K;
            double acc = 0.0;
            for (int j = 0; j < K; j++) acc += Mi[j] * v[j];
            w[i] = acc;
        }
        nrm = 0.0;
        for (int i = 0; i < K; i++) nrm += w[i] * w[i];
        nrm = sqrt(nrm);
        for (int i = 0; i < K; i++) v[i] = w[i];
    }
    return nrm;
}

int main(void) {
    int Nmax = 60000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    int K = 1500;
    double *H = malloc((size_t)K * K * sizeof(double));
    double *T = malloc((size_t)K * K * sizeof(double));
    double *v = malloc(K * sizeof(double));
    double *w = malloc(K * sizeof(double));

    double cs[] = {28.0, 45.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        double sum_abs_W, sum_theta, a;
        compute_SD(c, Nmax, S, D, &sum_abs_W, &sum_theta, &a);

        /* Check at N = 1000, block [1001, 2500] */
        int n0 = 1001;
        for (int i = 0; i < K; i++) {
            int n = n0 + i;
            H[(size_t)i * K + i] = 0.0;
            T[(size_t)i * K + i] = 0.0;
            for (int j = i + 1; j < K; j++) {
                int m = n0 + j;
                double sign = ((n - m) & 1) ? -1.0 : 1.0;
                double hval = -sign * (S[m] + S[n]) / (M_PI * (double)(n + m));
                double tval = -sign * (S[m] - S[n]) / (M_PI * (double)(n - m));
                H[(size_t)i * K + j] = H[(size_t)j * K + i] = hval;
                T[(size_t)i * K + j] = T[(size_t)j * K + i] = tval;
            }
        }
        double norm_H = spectral_norm_power(H, K, v, w);
        double norm_T = spectral_norm_power(T, K, v, w);
        /* Also check combined H+T (offdiag of Q_odd) */
        for (size_t idx = 0; idx < (size_t)K * K; idx++) H[idx] += T[idx];
        double norm_off = spectral_norm_power(H, K, v, w);

        /* Also check single prime power p=3: W_3 sin(n th_3) in T: check norm of (-1)^{n-m}(sin(n th)-sin(m th))/(pi(n-m)) */
        PrimePower pp[64];
        int npp = get_prime_powers(c, pp, 64);
        double th3 = M_PI * pp[0].y / a;
        for (int i = 0; i < K; i++) {
            int n = n0 + i;
            T[(size_t)i * K + i] = 0.0;
            for (int j = i + 1; j < K; j++) {
                int m = n0 + j;
                double sign = ((n - m) & 1) ? -1.0 : 1.0;
                double tval = -sign * (sin(m * th3) - sin(n * th3)) / (M_PI * (double)(n - m));
                T[(size_t)i * K + j] = T[(size_t)j * K + i] = tval;
            }
        }
        double norm_sin3 = spectral_norm_power(T, K, v, w);

        printf("c=%.1f: ||Hankel||_2=%.4f (bound %.4f) | ||DivDiff||_2=%.4f (bound %.4f) | ||Offdiag||_2=%.4f\n",
               c, norm_H, 2.0*(M_PI/4.0 + sum_abs_W), norm_T, sum_theta, norm_off);
        printf("  single prime p=3: th=%.4f, bound max(th,2pi-th)/pi=%.4f, actual ||M_3||_2=%.4f\n",
               th3, fmax(th3, 2*M_PI-th3)/M_PI, norm_sin3);
    }
    free(S); free(D); free(H); free(T); free(v); free(w);
    return 0;
}

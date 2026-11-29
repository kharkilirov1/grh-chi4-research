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

/* Compute operator norm of Q_prime's Toeplitz symbol? Wait:
   Even simpler! Why did Q_prime have ||Q_prime_full||_2 = 4.64 at c=61, while D_prime reached -3.44?
   Wait: check the Toeplitz symbol of the prime part!
   Wait: in Q_prime, diag is -sum_k 2 W_k (1 - th_k/(2pi)) cos(n th_k) (which depends on n!),
   and off-diag is (-1)^{n-m} sum_k W_k (sin(m th_k) - sin(n th_k)) / (pi (m - n)).
   Because the diagonal oscillates with n (cos(n th_k)), it's NOT a Toeplitz matrix in frequency space—
   it IS a multiplication-plus-translation operator in t-space on [-a, a]!
   Let's check: in t-space on [-a, a], what is the operator norm of the ARCHIMEDEAN-MINUS-PRIME tail,
   OR what is the operator norm of E_ims if we split E_ims into:
   - E_near (adjacent windows, bounded by Schur test)
   - E_far (non-adjacent windows):
     Wait: for non-adjacent windows, E_{nm} = Q_{nm}.
     Can we bound E_far using Hankel + DivDiff (split) on the far part, OR is there a finite Schur bound if we DON'T use chi_r?
   NO, wait: even if you bound E_far by Hankel + DivDiff, Hankel + DivDiff ALONE has norm ~43.7 (analytic) or ~4.5 (true l^2)!
   Why did true ||E||_2 equal 1.07 on [1001, 6000]?
   Let's check! In split_check, ||Hankel||_2 = 0.40, ||DivDiff||_2 = 4.48, ||Offdiag||_2 = 4.48.
   AND for E_ims, we kill the near-diagonal entries of DivDiff (where |n-m| is small!),
   leaving ONLY the far-from-diagonal entries where |n - m| >= 0.25 * n!
   AND what is the operator norm of (S_m - S_n)/(pi(n-m)) when restricted to |n - m| >= delta * n?!
   Wait: a Hilbert transform kernel 1/(pi(n-m)) restricted to |n-m| >= delta * n has norm O(log(1/delta))!
   Wait: why did ||E||_2 equal ONLY 1.07?! Let's check ||E_far||_2 vs ||E_near||_2 and also check weighted Schur test w_n = 1/sqrt(n)?!
   WAIT A SECOND!
   TRY WEIGHTED SCHUR TEST FOR Q_{nm} AND E_{nm}:
   In standard Schur test with weights u_n:
     ||M||_2 <= max_n (1/u_n) sum_m |M_{nm}| u_m !
   If |Q_{nm}| ~ 2 |S_n| / (pi m) for m >> n, with u_m = 1 (unweighted), sum_m 1/m DIVERGES!
   With u_m = m^{-1/2} (say u_n = n^{-alpha} with alpha in (0, 1), e.g. alpha = 1/2):
     (1/u_n) sum_{m > R n} (1/m) u_m = n^{1/2} sum_{m > R n} m^{-3/2} = O(1) !!
   IT CONVERGES FOR EVERY n AND IS O(1) INDEPENDENT OF n_max -> infinity !!
   LET'S TEST WEIGHTED SCHUR TEST u_n = n^{-1/2} ON BOTH (a) CRUDE AND (c) IMS!!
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
        printf("\n=== c = %.1f ===\n", c);

        /* Test weighted Schur test u_n = n^{-0.5} on E_ims (N0=1000, ratio=1.50) */
        int N0 = 1000;
        double ratio = 1.50;
        int b[100], R = 0;
        b[0] = N0 + 1;
        double bf = (double)(N0 + 1);
        while (R < 90) { bf *= ratio; int nb = (int)round(bf); if (nb <= b[R]) nb = b[R]+1; b[++R] = nb; if (nb >= Nmax) break; }
        int *k_idx = malloc((Nmax + 1) * sizeof(int));
        double *c1 = malloc((Nmax + 1) * sizeof(double));
        double *c2 = malloc((Nmax + 1) * sizeof(double));
        for (int r = 0; r < R; r++) {
            int lo = b[r], hi = (b[r+1] < Nmax) ? b[r+1] : Nmax;
            double denom = (double)(b[r+1] - b[r]);
            for (int n = lo; n <= hi; n++) {
                double t = (double)(n - b[r]) / denom;
                k_idx[n] = r; c1[n] = cos(0.5*M_PI*t); c2[n] = sin(0.5*M_PI*t);
            }
        }
        double max_wE_od = 0, max_wE_ev = 0;
        int max_n_od = -1;
        for (int r = 0; r < R && b[r] < Nmax; r++) {
            int pts[3] = { b[r], (b[r] + (b[r+1]<Nmax?b[r+1]:Nmax))/2, b[r]+10 };
            for (int pi = 0; pi < 3; pi++) {
                int n = pts[pi];
                if (n <= N0 || n > Nmax) continue;
                int kn = k_idx[n];
                double c1n = c1[n], c2n = c2[n], Sn = S[n], sqn = sqrt((double)n);
                double ro = 0, re = 0;
                for (int m = N0 + 1; m <= Nmax; m++) {
                    if (m == n) continue;
                    int km = k_idx[m];
                    double dot = 0;
                    if (km == kn) dot = c1n*c1[m] + c2n*c2[m];
                    else if (km == kn + 1) dot = c2n*c1[m];
                    else if (kn == km + 1) dot = c1n*c2[m];
                    double dsh = 1.0 - dot;
                    if (dsh <= 0) continue;
                    double denom = M_PI * ((double)n*n - (double)m*m);
                    double wfac = sqn / sqrt((double)m);
                    ro += dsh * wfac * fabs(2.0 * ((double)n*S[m] - (double)m*Sn) / denom);
                    re += dsh * wfac * fabs(2.0 * ((double)m*S[m] - (double)n*Sn) / denom);
                }
                if (ro > max_wE_od) { max_wE_od = ro; max_n_od = n; }
                if (re > max_wE_ev) max_wE_ev = re;
            }
        }
        printf("  Weighted Schur (u_n = n^{-1/2}) on E_ims (N0=1000, r=1.50): odd=%.4f (@n=%d), even=%.4f\n",
               max_wE_od, max_n_od, max_wE_ev);

        /* Also test weighted Schur on CRUDE offdiag (N=1000, N=10000, N=50000) */
        int cNs[] = {1000, 10000, 50000};
        for (int ci2 = 0; ci2 < 3; ci2++) {
            int N = cNs[ci2];
            double min_m_od = 1e30, max_r_od = 0;
            int step = (Nmax - N > 2000) ? (Nmax - N)/40 : 1;
            for (int n = N + 1; n <= Nmax; n += step) {
                double ro = 0, Sn = S[n], sqn = sqrt((double)n);
                for (int m = N + 1; m <= Nmax; m++) {
                    if (m == n) continue;
                    double denom = M_PI * ((double)n*n - (double)m*m);
                    ro += (sqn / sqrt((double)m)) * fabs(2.0 * ((double)n*S[m] - (double)m*Sn) / denom);
                }
                double qod = D[n] - Sn/(M_PI*n);
                if (ro > max_r_od) max_r_od = ro;
                if (qod - ro < min_m_od) min_m_od = qod - ro;
            }
            printf("  Weighted Schur CRUDE N=%5d: max_wrow_od=%.3f, min(Q_nn - wrow)=%.3f\n",
                   N, max_r_od, min_m_od);
        }
        free(k_idx); free(c1); free(c2);
    }
    free(S); free(D);
    return 0;
}

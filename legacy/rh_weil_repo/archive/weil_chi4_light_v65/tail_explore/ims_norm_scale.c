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

/* Test what happens if you do Candidate (b) + finite block:
   Wait: why did Candidate (b) fail?
   Because:
     1) Hankel bound used 2 * sup|S| = 25.3 (true ||Hankel||_2 = 0.40!).
        If you rewrite (S_m + S_n)/(pi(n+m)) = (S_m - pi/4 + ...)? No,
        EVEN WITHOUT chi4 cancellation, ||Hankel||_2 on n > N is tiny ONLY if S_n cancels? No:
        for (S_m + S_n)/(pi(n+m)), if S_n = W sin(n th), then (D_S H + H D_S)/pi has norm <= 2 * sup|S| * ||H||/pi!
        Why was ||Hankel||_2 = 0.40 instead of 25.3?
        Because H_{nm} = 1/(n+m) is positive, whereas Q_{nm} has (-1)^{n-m} (which maps H to (-1)^{n-m}/(n+m), STILL norm <= pi),
        AND S_n oscillates rapidly with n, so D_S * H * D_S or (D_S H + H D_S) cancels when S_n averages to pi/4!
        Indeed, average of S_n is pi/4 -> arch part has norm <= pi/2 = 1.57, and prime part has small Fourier overlap with low-mode Hilbert vector!
     2) DivDiff bound used sum_k |W_k| * max(th_k, 2pi-th_k)/pi = 18.39 (true ||DivDiff||_2 = 4.48!).
   AND what if you combine BOTH:
     - Suppose you split Q_{nm} into:
       (1) Arch part + Prime part, OR
       (2) Banded / finite-N_top hybrid:
           What if we check: for c = 61, how big is ||Q_prime||_2 on [N+1, M_hi] for N = 300, 600, 1100?
           AND what is the minimum eigenvalue of D_arch + Q_prime on [N+1, M_hi] vs the true Q on [N+1, M_hi]?
   Wait: also check if the EXACT operator norm of E_ims on [N0+1, 20000] stays ~1.07 or grows with M_hi! */
int main(void) {
    int Nmax = 20000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    double a;
    compute_SD(61.0, Nmax, S, D, &a);

    /* Check if ||E||_2 on [1001, M_hi] grows with M_hi = 3000, 6000, 12000 (on sample or direct)!
       Wait: M_hi = 12000 matvec is 1.2e8 ops, 15 power iters = 1.8e9 ops ~ 1.5s! */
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
    int M_his[] = {3000, 6000, 12000};
    for (int mi = 0; mi < 3; mi++) {
        int M_hi = M_his[mi];
        int dim = M_hi - N0;
        double *v = malloc(dim * sizeof(double));
        double *w = malloc(dim * sizeof(double));
        for (int i = 0; i < dim; i++) v[i] = sin(0.37*(i+1)) + 0.5*cos(1.13*(i+1));
        double rq = 0;
        for (int it = 0; it < 15; it++) {
            double s = 0; for (int i = 0; i < dim; i++) s += v[i]*v[i]; s = 1.0/sqrt(s);
            for (int i = 0; i < dim; i++) v[i] *= s;
            for (int i = 0; i < dim; i++) {
                int n = N0 + 1 + i, kn = k_idx[n];
                double c1n = c1[n], c2n = c2[n], Sn = S[n], acc = 0.0;
                for (int j = 0; j < dim; j++) {
                    if (j == i) continue;
                    int m = N0 + 1 + j, km = k_idx[m];
                    double dot = 0.0;
                    if (km == kn) dot = c1n*c1[m] + c2n*c2[m];
                    else if (km == kn + 1) dot = c2n*c1[m];
                    else if (kn == km + 1) dot = c1n*c2[m];
                    double dsh = 1.0 - dot;
                    if (dsh <= 0.0) continue;
                    double sign = ((n - m) & 1) ? -1.0 : 1.0;
                    double qnm = -2.0 * sign * ((double)n*S[m] - (double)m*Sn) / (M_PI*((double)n*n - (double)m*m));
                    acc += (-dsh * qnm) * v[j];
                }
                w[i] = acc;
            }
            double n2 = 0; for (int i = 0; i < dim; i++) n2 += w[i]*w[i];
            rq = sqrt(n2);
            for (int i = 0; i < dim; i++) v[i] = w[i];
        }
        printf("c=61 IMS ||E||_2 on [1001, %5d] (odd): %.4f\n", M_hi, rq);
        free(v); free(w);
    }
    free(k_idx); free(c1); free(c2); free(S); free(D);
    return 0;
}

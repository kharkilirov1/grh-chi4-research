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

/* Test a potential RIGOROUS hybrid bound:
   What is the actual min_eig of the Toeplitz symbol of (arch + prime) on high modes?
   Wait: on L^2[-a, a], Q_{nm} restricted to n > N:
   What if we compute:
   (1) Exact min_{theta in [0, 2*pi]} of the Toeplitz symbol of Q_prime?
       Wait: earlier we computed ||Q_prime_toep||_2 = 4.64 at c=61 on [1001, 1800].
       Why did Q_prime_toep have norm 4.64 while Plancherel multiplier M_P(xi) = -2 sum W_k cos(xi y_k) had min -13.72?!
       BECAUSE in Plancherel, cos(xi y_k) does NOT have the (1 - y_k/(2a)) cutoff?
       NO! In Plancherel on [-a, a], int_{-a+y_k}^a f(t) f(t-y_k) dt IS exact,
       and at xi = 2959.32, why wasn't ||Q_prime_toep||_2 = 13.72 on [1001, 1800]?!
       BECAUSE a vector supported on [1001, 1800] is NOT a plane wave e^{i xi t} on [-a, a] with xi = 2959.32?
       WAIT: 1936 * pi / a = 2959.04! n=1936 wasn't in [1001, 1800]!!
       Let's check ||Q_prime||_2 on [1500, 2300] (which CONTAINS n=1936)!! */
int main(void) {
    int Nmax = 3000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    double a;
    PrimePower pp[64]; int npp = get_prime_powers(61.0, pp, 64);
    compute_SD(61.0, Nmax, S, D, &a);

    int n0 = 1500, K = 800;
    double *P = calloc((size_t)K * K, sizeof(double));
    double *v = malloc(K * sizeof(double));
    double *w = malloc(K * sizeof(double));
    double two_a = 2.0 * a;
    for (int i = 0; i < K; i++) {
        int n = n0 + i; double wn = n * M_PI / a;
        double dp = 0, sp = 0;
        for (int k = 0; k < npp; k++) {
            dp += -2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(wn * pp[k].y);
            sp += pp[k].W * sin(wn * pp[k].y);
        }
        P[(size_t)i * K + i] = dp;
        for (int j = i + 1; j < K; j++) {
            int m = n0 + j; double wm = m * M_PI / a;
            double sm = 0;
            for (int k = 0; k < npp; k++) sm += pp[k].W * sin(wm * pp[k].y);
            double sign = ((n - m) & 1) ? -1.0 : 1.0;
            double val = -sign * ((sm - sp)/(M_PI*(double)(n-m)) + (sm + sp)/(M_PI*(double)(n+m)));
            P[(size_t)i * K + j] = P[(size_t)j * K + i] = val;
        }
    }
    for (int i = 0; i < K; i++) v[i] = sin(0.37*(i+1)) + 0.5*cos(1.13*(i+1));
    double nrm = 0;
    for (int it = 0; it < 30; it++) {
        double s = 0; for (int i = 0; i < K; i++) s += v[i]*v[i]; s = 1.0/sqrt(s);
        for (int i = 0; i < K; i++) v[i] *= s;
        for (int i = 0; i < K; i++) {
            double acc = 0; const double *Pi = P + (size_t)i * K;
            for (int j = 0; j < K; j++) acc += Pi[j] * v[j];
            w[i] = acc;
        }
        nrm = 0; for (int i = 0; i < K; i++) nrm += w[i]*w[i]; nrm = sqrt(nrm);
        for (int i = 0; i < K; i++) v[i] = w[i];
    }
    printf("c=61 ||Q_prime||_2 on [1500, 2299] = %.4f\n", nrm);
    free(P); free(v); free(w); free(S); free(D);
    return 0;
}

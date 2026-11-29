#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>
#include <immintrin.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

static const double B2k[] = {1.0/6.0,-1.0/30.0,1.0/42.0,-1.0/30.0,5.0/66.0,-691.0/2730.0,7.0/6.0};
static void c_psi01(double x, double y, double *re0, double *im0, double *re1, double *im1) {
    double complex z = x + I * y, acc0 = 0.0, acc1 = 0.0;
    while (creal(z) < 16.0) { double complex invz = 1.0/z; acc0 -= invz; acc1 += invz*invz; z += 1.0; }
    double complex logz = clog(z), invz = 1.0/z, invz2 = invz*invz, pow_inv = invz2;
    double complex s0 = logz - 0.5*invz, s1 = invz + 0.5*invz2;
    for (int k = 1; k <= 7; k++) { double b = B2k[k-1]; s0 -= (b/(2.0*k))*pow_inv; pow_inv*=invz; s1 += b*pow_inv; pow_inv*=invz; }
    *re0 = creal(acc0+s0); *im0 = cimag(acc0+s0); *re1 = creal(acc1+s1); *im1 = cimag(acc1+s1);
}
typedef struct { int pk; double y; double W; } PrimePower;
static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }
static int get_pp(double c, PrimePower *pp, int max_pp) {
    static const int primes[] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71};
    int cnt = 0;
    for (int i = 0; i < (int)(sizeof(primes)/sizeof(primes[0])); i++) {
        int p = primes[i]; if ((double)p > c) break;
        double lp = log((double)p); long long pk = p; int m = 1, cp = chi4(p), cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) { pp[cnt].pk = (int)pk; pp[cnt].y = m*lp; pp[cnt].W = lp*cpm/sqrt((double)pk); cnt++; }
            pk *= p; m++; cpm *= cp;
        }
    }
    return cnt;
}
static void compute_SD(double c, int Nmax, double *S, double *D) {
    double a = 0.5*log(c), two_a = 2.0*a;
    PrimePower pp[64]; int npp = get_pp(c, pp, 64);
    int J = 60; double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) { alphas[j] = 2.0*j + 1.5; c_pows[j] = exp(-alphas[j]*two_a); }
    double log4pi = log(4.0/M_PI);
    S[0]=0.0; D[0]=0.0;
    for (int m = 1; m <= Nmax; m++) {
        double wm = m*M_PI/a, wm2 = wm*wm, r0, i0, r1, i1;
        c_psi01(0.75, 0.5*wm, &r0, &i0, &r1, &i1);
        double ts = 0.0, tc = 0.0;
        for (int j = 0; j < J; j++) {
            double al = alphas[j], al2 = al*al, denom = al2+wm2;
            ts += c_pows[j]*wm/denom; tc += c_pows[j]*(al2-wm2)/(denom*denom);
        }
        double am = 0.5*i0 - ts, diag_arch = log4pi + r0 + r1/(4.0*a) - tc/a;
        double sm_P = 0.0, diag_P = 0.0;
        for (int k = 0; k < npp; k++) {
            double ang = wm*pp[k].y;
            sm_P += pp[k].W*sin(ang); diag_P += 2.0*pp[k].W*(1.0 - pp[k].y/two_a)*cos(ang);
        }
        S[m] = am + sm_P; D[m] = diag_arch - diag_P;
    }
}
static int chol_simple(double *A, int N) {
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < i; j++) {
            double s = A[(size_t)i*N+j];
            for (int k = 0; k < j; k++) s -= A[(size_t)i*N+k]*A[(size_t)j*N+k];
            A[(size_t)i*N+j] = s / A[(size_t)j*N+j];
        }
        double sd = A[(size_t)i*N+i];
        for (int k = 0; k < i; k++) sd -= A[(size_t)i*N+k]*A[(size_t)i*N+k];
        if (!(sd > 0.0)) return 0;
        A[(size_t)i*N+i] = sqrt(sd);
    }
    return 1;
}

int main(void) {
    double c = 61.0;
    int Zmax = 35000;
    double *S = malloc((Zmax+1)*sizeof(double)), *D = malloc((Zmax+1)*sizeof(double));
    compute_SD(c, Zmax, S, D);

    int W = 600;
    double *BB = malloc((size_t)W*W*sizeof(double));
    double *A = malloc((size_t)W*W*sizeof(double));

    int base_N[] = {19680, 20690, 21750, 22860, 25270};
    double mu2s[] = {1.25, 1.30, 1.35, 1.40, 1.50};

    for (int ti = 0; ti < 5; ti++) {
        /* Scan 40 candidates around base_N[ti] to pick best cut minimizing b_N^2 */
        int best_N = base_N[ti];
        double best_score = 1e9;
        for (int N = base_N[ti]; N <= base_N[ti] + 60; N++) {
            double Sm = S[N];
            double bb = 0.0;
            for (int n = N + 1; n <= N + 200; n++) {
                double b = -2.0 * (((n-N)&1)?-1.0:1.0) * (n*Sm - N*S[n]) / (M_PI*((double)n*n-(double)N*N));
                bb += b*b;
            }
            double qmm = D[N] - Sm/(M_PI*N);
            double sc = bb / (qmm > 1.0 ? qmm : 1.0);
            if (sc < best_score) { best_score = sc; best_N = N; }
        }
        int N_top = best_N;
        int m0 = N_top - W + 1;
        memset(BB, 0, (size_t)W*W*sizeof(double));
        for (int n = N_top + 1; n <= N_top + 4000; n++) {
            double Sn = S[n];
            double b[600];
            for (int i = 0; i < W; i++) {
                int m = m0 + i;
                b[i] = -2.0 * (((n-m)&1)?-1.0:1.0) * (n*S[m] - m*Sn) / (M_PI*((double)n*n-(double)m*m));
            }
            for (int i = 0; i < W; i++) for (int j = 0; j <= i; j++) BB[(size_t)i*W+j] += b[i]*b[j];
        }
        double lo = 0.0, hi = mu2s[ti];
        for (int it = 0; it < 14; it++) {
            double mu = 0.5*(lo+hi), ig = 1.0/(mu2s[ti] - mu);
            for (int i = 0; i < W; i++) {
                int n = m0 + i;
                A[(size_t)i*W+i] = D[n] - S[n]/(M_PI*n) - mu - ig*BB[(size_t)i*W+i];
                for (int j = 0; j < i; j++) {
                    int m = m0 + j;
                    A[(size_t)i*W+j] = -2.0*(((n-m)&1)?-1.0:1.0)*(n*S[m]-m*S[n])/(M_PI*((double)n*n-(double)m*m))
                                       - ig*BB[(size_t)i*W+j];
                }
            }
            if (chol_simple(A, W)) lo = mu; else hi = mu;
        }
        printf("c=61 ODD mu2=%.2f N_top=%d (best cut): boundary[600] max_mu ~ %.4f\n", mu2s[ti], N_top, lo);
        fflush(stdout);
    }
    free(BB); free(A); free(S); free(D);
    return 0;
}

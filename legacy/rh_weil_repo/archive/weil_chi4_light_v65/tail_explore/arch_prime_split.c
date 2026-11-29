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

/* Test a potential Candidate (b') = Toeplitz/Arch + Hankel bound:
   Wait: why did Candidate (b) fail?
   Because Candidate (b) put ALL prime terms into |W_k| with NO chi4 cancellation:
     ||Hankel|| <= 2 * sup|S| = 25.3 (true = 0.40!)
     ||DivDiff|| <= sum |W_k| max(th, 2pi-th)/pi = 18.39 (true = 4.48!)
   AND Candidate (b) subtracted that from inf_{n>N} D_n = inf (D_arch - D_prime) (so D_prime was subtracted a SECOND time!).
   Wait: in the actual operator Q_a on [-a, a]:
     Q_a = Q_arch + Q_prime.
   For Q_prime on [N+1, infinity):
     In prime_norm.c, ||Q_prime||_2 on [1001, 1800] was 4.64, and on [1500, 2299] was 4.66!
     Wait: at c=61, inf_{n>1000} D_arch(n) = 6.88, and ||Q_prime||_2 ~ 4.66, and ||H_arch||_2 <= pi/2 = 1.57!
     6.88 - 1.57 - 4.66 = +0.65 > 0.5 at N ~ 1000!!
   HOLD ON!! LET'S CHECK THAT!
   What is ||Q_prime||_2 + ||Q_arch_offdiag||_2 on [N+1, N+2000] for N=300, 600, 1000, 1100, 1500,
   AND WHY was ||Q_prime||_2 ~ 4.66 at c=61?!
   Wait: earlier in check_weighted_prime.c, we got:
     c=28: sup_xi |2 sum W_k (1 - y_k/(2a)) cos(xi y_k)| = 3.3795  (while ||Q_prime||_2 = 3.6559!)
     c=45: sup_xi |2 sum W_k (1 - y_k/(2a)) cos(xi y_k)| = 4.2621  (while ||Q_prime||_2 = 4.4225!)
     c=61: sup_xi |2 sum W_k (1 - y_k/(2a)) cos(xi y_k)| = 4.6597  (while ||Q_prime||_2 = 4.6634!)
   THAT'S NOT A COINCIDENCE!!
   Look at those numbers:
     c=28: 3.38 vs 3.66
     c=45: 4.26 vs 4.42
     c=61: 4.66 vs 4.66
   Let's check why!! And let's check D_arch(N) - ||Q_arch_offdiag||_2 - ||Q_prime||_2 on [N+1, N+2000]!
*/
int main(void) {
    int Nmax = 4000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    double cs[] = {28.0, 45.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a;
        compute_SD(c, Nmax, S, D, &a);
        PrimePower pp[64]; int npp = get_prime_powers(c, pp, 64);
        double two_a = 2.0 * a;

        /* Check true Q_arch_offdiag norm (using S_n = a_n) on [1001, 2000] */
        int n0 = 1001, K = 1000;
        double *Qa = calloc((size_t)K * K, sizeof(double));
        double *Qp = calloc((size_t)K * K, sizeof(double));
        double *v = malloc(K * sizeof(double)), *w = malloc(K * sizeof(double));
        double *am = malloc((n0 + K + 1) * sizeof(double));
        for (int n = n0; n < n0 + K; n++) {
            double wm = n * M_PI / a, r0, i0, r1, i1;
            c_psi01(0.75, 0.5 * wm, &r0, &i0, &r1, &i1);
            am[n] = 0.5 * i0; /* tail_sin is ~1e-10 */
        }
        for (int i = 0; i < K; i++) {
            int n = n0 + i; double wn = n * M_PI / a;
            double dp = 0, sp = 0;
            for (int k = 0; k < npp; k++) {
                dp += -2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(wn * pp[k].y);
                sp += pp[k].W * sin(wn * pp[k].y);
            }
            Qp[(size_t)i * K + i] = dp;
            for (int j = i + 1; j < K; j++) {
                int m = n0 + j; double wm = m * M_PI / a, sm = 0;
                for (int k = 0; k < npp; k++) sm += pp[k].W * sin(wm * pp[k].y);
                double sign = ((n - m) & 1) ? -1.0 : 1.0;
                double qp = -2.0 * sign * (n * sm - m * sp) / (M_PI * ((double)n*n - (double)m*m));
                double qa = -2.0 * sign * (n * am[m] - m * am[n]) / (M_PI * ((double)n*n - (double)m*m));
                Qp[(size_t)i * K + j] = Qp[(size_t)j * K + i] = qp;
                Qa[(size_t)i * K + j] = Qa[(size_t)j * K + i] = qa;
            }
        }
        double norm_qa = 0, norm_qp = 0;
        for (int pass = 0; pass < 2; pass++) {
            double *M = (pass == 0) ? Qa : Qp;
            for (int i = 0; i < K; i++) v[i] = sin(0.37*(i+1)) + 0.5*cos(1.13*(i+1));
            double nrm = 0;
            for (int it = 0; it < 25; it++) {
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
            if (pass == 0) norm_qa = nrm; else norm_qp = nrm;
        }
        double wm0 = 1001 * M_PI / a, r0, i0, r1, i1;
        c_psi01(0.75, 0.5 * wm0, &r0, &i0, &r1, &i1);
        double darch_1001 = log(4.0/M_PI) + r0 + r1/(4.0*a);
        printf("c=%.1f at N=1000: D_arch(1001)=%.4f, ||Q_arch_off||_2=%.4f (bound pi/2=1.5708), ||Q_prime||_2=%.4f => D_arch - pi/2 - ||Q_prime|| = %.4f\n",
               c, darch_1001, norm_qa, norm_qp, darch_1001 - 0.5*M_PI - norm_qp);
        free(Qa); free(Qp); free(v); free(w); free(am);
    }
    free(S); free(D);
    return 0;
}

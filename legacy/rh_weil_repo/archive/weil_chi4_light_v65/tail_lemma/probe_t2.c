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
static int get_pp(double c, PrimePower *pp, int max_pp) {
    static const int primes[] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71};
    int cnt = 0;
    for (int i = 0; i < (int)(sizeof(primes)/sizeof(primes[0])); i++) {
        int p = primes[i];
        if ((double)p > c) break;
        double lp = log((double)p);
        long long pk = p;
        int m = 1, cp = chi4(p), cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) { pp[cnt].pk = (int)pk; pp[cnt].y = m * lp; pp[cnt].W = lp * cpm / sqrt((double)pk); cnt++; }
            pk *= p; m++; cpm *= cp;
        }
    }
    return cnt;
}

static void compute_SD(double c, int Nmax, double *S, double *D) {
    double a = 0.5 * log(c), two_a = 2.0 * a;
    PrimePower pp[64];
    int npp = get_pp(c, pp, 64);
    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) { alphas[j] = 2.0 * j + 1.5; c_pows[j] = exp(-alphas[j] * two_a); }
    double log4pi = log(4.0 / M_PI);
    S[0] = 0.0; D[0] = 0.0;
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

typedef double v4d __attribute__((vector_size(32)));
static int chol_panel(double *A, int lda, int n0, int bs) {
    for (int i = 0; i < bs; i++) {
        double *Ai = A + (size_t)(n0 + i) * lda + n0;
        for (int j = 0; j < i; j++) {
            double *Aj = A + (size_t)(n0 + j) * lda + n0;
            double s = Ai[j];
            for (int k = 0; k < j; k++) s -= Ai[k] * Aj[k];
            Ai[j] = s / Aj[j];
        }
        double sd = Ai[i];
        for (int k = 0; k < i; k++) sd -= Ai[k] * Ai[k];
        if (!(sd > 0.0)) return 0;
        Ai[i] = sqrt(sd);
    }
    return 1;
}
static int try_chol(double *A, int N) {
    int NB = 128;
    for (int k = 0; k < N; k += NB) {
        int kb = (N - k < NB) ? (N - k) : NB;
        if (!chol_panel(A, N, k, kb)) return 0;
        int rem = N - (k + kb);
        if (rem <= 0) break;
        for (int i = k + kb; i < N; i++) {
            double *Ai = A + (size_t)i * N + k;
            for (int j = 0; j < kb; j++) {
                const double *Lj = A + (size_t)(k + j) * N + k;
                double s = Ai[j];
                for (int t = 0; t < j; t++) s -= Ai[t] * Lj[t];
                Ai[j] = s / Lj[j];
            }
        }
        int i_start = k + kb;
        for (int i = i_start; i < N; i += 4) {
            int ib = (N - i < 4) ? (N - i) : 4;
            if (ib == 4) {
                const double *Li0 = A + (size_t)(i + 0) * N + k;
                const double *Li1 = A + (size_t)(i + 1) * N + k;
                const double *Li2 = A + (size_t)(i + 2) * N + k;
                const double *Li3 = A + (size_t)(i + 3) * N + k;
                double *A0 = A + (size_t)(i + 0) * N;
                double *A1 = A + (size_t)(i + 1) * N;
                double *A2 = A + (size_t)(i + 2) * N;
                double *A3 = A + (size_t)(i + 3) * N;
                int j = i_start;
                for (; j + 3 < i; j += 4) {
                    const double *Lj0 = A + (size_t)(j + 0) * N + k;
                    const double *Lj1 = A + (size_t)(j + 1) * N + k;
                    const double *Lj2 = A + (size_t)(j + 2) * N + k;
                    const double *Lj3 = A + (size_t)(j + 3) * N + k;
                    v4d c0 = {0,0,0,0}, c1 = {0,0,0,0}, c2 = {0,0,0,0}, c3 = {0,0,0,0};
                    for (int t = 0; t < kb; t++) {
                        v4d lj = {Lj0[t], Lj1[t], Lj2[t], Lj3[t]};
                        c0 += Li0[t] * lj; c1 += Li1[t] * lj; c2 += Li2[t] * lj; c3 += Li3[t] * lj;
                    }
                    for (int jj = 0; jj < 4; jj++) {
                        A0[j+jj] -= c0[jj]; A1[j+jj] -= c1[jj]; A2[j+jj] -= c2[jj]; A3[j+jj] -= c3[jj];
                    }
                }
                for (int ii = 0; ii < 4; ii++) {
                    const double *Li = A + (size_t)(i + ii) * N + k;
                    double *Aii = A + (size_t)(i + ii) * N;
                    for (int jj = j; jj <= i + ii; jj++) {
                        const double *Lj = A + (size_t)jj * N + k;
                        double s = 0.0;
                        for (int t = 0; t < kb; t++) s += Li[t] * Lj[t];
                        Aii[jj] -= s;
                    }
                }
            } else {
                for (int ii = 0; ii < ib; ii++) {
                    const double *Li = A + (size_t)(i + ii) * N + k;
                    double *Aii = A + (size_t)(i + ii) * N;
                    for (int jj = i_start; jj <= i + ii; jj++) {
                        const double *Lj = A + (size_t)jj * N + k;
                        double s = 0.0;
                        for (int t = 0; t < kb; t++) s += Li[t] * Lj[t];
                        Aii[jj] -= s;
                    }
                }
            }
        }
    }
    return 1;
}

int main(void) {
    double c = 28.0;
    int N_mid = 300;
    double mu2 = 1.5;
    int N_top = 1080; /* mu2(1080) ~ 1.50 */
    int Z2 = 2 * N_top;
    int dim = N_top - N_mid;
    double *S = malloc((Z2 + 1) * sizeof(double));
    double *D = malloc((Z2 + 1) * sizeof(double));
    compute_SD(c, Z2, S, D);

    /* Build B12_exact^T B12_exact for n in (N_top, Z2] */
    int K_ex = Z2 - N_top;
    double *BB = calloc((size_t)dim * dim, sizeof(double));
    double *Bcol = malloc((size_t)dim * sizeof(double));
    for (int n = N_top + 1; n <= Z2; n++) {
        double Sn = S[n];
        for (int i = 0; i < dim; i++) {
            int m = N_mid + 1 + i;
            double sgn = ((n - m) & 1) ? -1.0 : 1.0;
            Bcol[i] = -2.0 * sgn * (n * S[m] - m * Sn) / (M_PI * ((double)n * n - (double)m * m));
        }
        for (int i = 0; i < dim; i++) {
            double bi = Bcol[i];
            for (int j = 0; j <= i; j++) BB[(size_t)i * dim + j] += bi * Bcol[j];
        }
    }
    for (int i = 0; i < dim; i++) for (int j = i + 1; j < dim; j++) BB[(size_t)i * dim + j] = BB[(size_t)j * dim + i];

    double *A = aligned_alloc(32, ((size_t)dim * dim * sizeof(double) + 31) & ~31ULL);
    double mu_vals[] = {1.0, 1.1, 1.2, 1.3, 1.4};
    for (int mi = 0; mi < 5; mi++) {
        double mu = mu_vals[mi];
        double inv_gap = 1.0 / (mu2 - mu);
        for (int i = 0; i < dim; i++) {
            int n = N_mid + 1 + i;
            A[(size_t)i * dim + i] = D[n] - S[n] / (M_PI * n) - mu - inv_gap * BB[(size_t)i * dim + i];
            for (int j = i + 1; j < dim; j++) {
                int m = N_mid + 1 + j;
                double sgn = ((n - m) & 1) ? -1.0 : 1.0;
                double val = -2.0 * sgn * (n * S[m] - m * S[n]) / (M_PI * ((double)n * n - (double)m * m))
                             - inv_gap * BB[(size_t)i * dim + j];
                A[(size_t)i * dim + j] = A[(size_t)j * dim + i] = val;
            }
        }
        int pd = try_chol(A, dim);
        printf("c=28 ODD N_mid=300 N_top=%d mu2=%.2f mu=%.2f: PD=%s\n", N_top, mu2, mu, pd ? "YES" : "NO");
    }
    free(A); free(BB); free(Bcol); free(S); free(D);
    return 0;
}

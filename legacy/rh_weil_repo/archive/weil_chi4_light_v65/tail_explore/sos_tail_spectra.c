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

static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }
static int mobius(int n) {
    int mu = 1;
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            if ((n / p) % p == 0) return 0;
            mu = -mu; n /= p;
        }
    }
    if (n > 1) mu = -mu;
    return mu;
}
static double von_mangoldt(int n) {
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            return (n == 1) ? log((double)p) : 0.0;
        }
    }
    return (n > 1) ? log((double)n) : 0.0;
}

static double exact_Tn_elem(int n_int, double a, int M, int row, int col) {
    double y = log((double)n_int);
    if (y >= 2.0 * a) return 0.0;
    int is_odd_r = (row > M);
    int kr = (row == 0) ? 0 : (is_odd_r ? (row - M) : row);
    int is_odd_c = (col > M);
    int kc = (col == 0) ? 0 : (is_odd_c ? (col - M) : col);
    double L = 2.0 * a - y, halfL = 0.5 * L, mid = 0.5 * y;
    double norm = 1.0 / a;
    if (kr == 0) norm *= -1.0 / sqrt(2.0);
    if (kc == 0) norm *= -1.0 / sqrt(2.0);
    double wc = kc * M_PI / a, wr = kr * M_PI / a;
    #define INT_COS(A, B) ( (fabs(A) < 1e-13) ? (L * cos(B)) : (2.0 * sin((A)*halfL) * cos((A)*mid + (B)) / (A)) )
    #define INT_SIN(A, B) ( (fabs(A) < 1e-13) ? (L * sin(B)) : (2.0 * sin((A)*halfL) * sin((A)*mid + (B)) / (A)) )
    double val = 0.0;
    if (!is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_COS(wc + wr, -wc * y) + INT_COS(wc - wr, -wc * y));
    } else if (!is_odd_c && is_odd_r) {
        val = 0.5 * (INT_SIN(wr + wc, -wc * y) + INT_SIN(wr - wc, +wc * y));
    } else if (is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_SIN(wc + wr, -wc * y) + INT_SIN(wc - wr, -wc * y));
    } else {
        val = 0.5 * (INT_COS(wc - wr, -wc * y) - INT_COS(wc + wr, -wc * y));
    }
    return norm * val;
}

static void build_Q_full(double c, int M, int include_primes, double *Q) {
    int N = 2 * M + 1;
    memset(Q, 0, (size_t)N * N * sizeof(double));
    double a = 0.5 * log(c), two_a = 2.0 * a;
    double *S = calloc(M + 1, sizeof(double));
    double *D = calloc(M + 1, sizeof(double));
    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) { alphas[j] = 2.0 * j + 1.5; c_pows[j] = exp(-alphas[j] * two_a); }
    double log4pi = log(4.0 / M_PI);
    double r0, i0, r1, i1;
    c_psi01(0.75, 0.0, &r0, &i0, &r1, &i1);
    double tail0 = 0.0;
    for (int j = 0; j < J; j++) tail0 += c_pows[j] / (alphas[j] * alphas[j]);
    double sumP0 = 0.0;
    if (include_primes) {
        for (int n = 3; n <= (int)floor(c); n += 2) {
            double lam = von_mangoldt(n);
            if (lam == 0.0) continue;
            sumP0 += 2.0 * (lam * chi4(n) / sqrt((double)n)) * (1.0 - log((double)n) / two_a);
        }
    }
    D[0] = log4pi + r0 + r1 / (4.0 * a) - tail0 / a - sumP0;
    for (int m = 1; m <= M; m++) {
        double wm = m * M_PI / a, wm2 = wm * wm;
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
        if (include_primes) {
            for (int n = 3; n <= (int)floor(c); n += 2) {
                double lam = von_mangoldt(n);
                if (lam == 0.0) continue;
                double W = lam * chi4(n) / sqrt((double)n);
                double y = log((double)n);
                sm_P += W * sin(wm * y);
                diag_P += 2.0 * W * (1.0 - y / two_a) * cos(wm * y);
            }
        }
        S[m] = am + sm_P;
        D[m] = diag_arch - diag_P;
    }
    Q[0] = D[0];
    for (int n = 1; n <= M; n++) {
        double sgn_n = (n & 1) ? -1.0 : 1.0;
        double q0n = -sgn_n * sqrt(2.0) * S[n] / (M_PI * n);
        Q[0 * N + n] = Q[n * N + 0] = q0n;
        Q[n * N + n] = D[n] + S[n] / (M_PI * n);
        for (int m = n + 1; m <= M; m++) {
            double sgn = ((n - m) & 1) ? -1.0 : 1.0;
            double val = -2.0 * sgn * ((double)m * S[m] - (double)n * S[n]) / (M_PI * ((double)n * n - (double)m * m));
            Q[n * N + m] = Q[m * N + n] = val;
        }
    }
    for (int n = 1; n <= M; n++) {
        int rn = M + n;
        Q[rn * N + rn] = D[n] - S[n] / (M_PI * n);
        for (int m = n + 1; m <= M; m++) {
            int rm = M + m;
            double sgn = ((n - m) & 1) ? -1.0 : 1.0;
            double val = -2.0 * sgn * ((double)n * S[m] - (double)m * S[n]) / (M_PI * ((double)n * n - (double)m * m));
            Q[rn * N + rm] = Q[rm * N + rn] = val;
        }
    }
    free(S); free(D);
}

static void matmul(int N, const double *A, const double *B, double *C) {
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double s = 0.0;
            for (int k = 0; k < N; k++) s += A[i * N + k] * B[k * N + j];
            C[i * N + j] = s;
        }
    }
}

static double min_eig_symmetric(const double *A_in, int K) {
    double *B = malloc((size_t)K * K * sizeof(double));
    memcpy(B, A_in, (size_t)K * K * sizeof(double));
    double *v = malloc(K * sizeof(double)), *p = malloc(K * sizeof(double));
    double *d = malloc(K * sizeof(double)), *e = malloc(K * sizeof(double));
    for (int k = 0; k < K - 2; k++) {
        double *Bk = B + (size_t)k * K;
        double sigma = 0.0;
        for (int i = k + 1; i < K; i++) sigma += Bk[i] * Bk[i];
        if (sigma < 1e-30) { e[k] = 0.0; continue; }
        double alpha = sqrt(sigma);
        if (Bk[k + 1] > 0.0) alpha = -alpha;
        e[k] = alpha;
        double v1 = Bk[k + 1] - alpha, v_norm2 = sigma - Bk[k + 1] * Bk[k + 1] + v1 * v1;
        double beta = 2.0 / v_norm2;
        v[k + 1] = v1;
        for (int i = k + 2; i < K; i++) v[i] = Bk[i];
        for (int i = k + 1; i < K; i++) {
            const double *Bi = B + (size_t)i * K;
            double s = 0.0;
            for (int j = k + 1; j < K; j++) s += Bi[j] * v[j];
            p[i] = beta * s;
        }
        double dot_pv = 0.0;
        for (int i = k + 1; i < K; i++) dot_pv += p[i] * v[i];
        double gamma = 0.5 * beta * dot_pv;
        for (int i = k + 1; i < K; i++) p[i] -= gamma * v[i];
        for (int i = k + 1; i < K; i++) {
            double *Bi = B + (size_t)i * K;
            double vi = v[i], pi = p[i];
            for (int j = k + 1; j < K; j++) Bi[j] -= vi * p[j] + pi * v[j];
        }
    }
    if (K >= 2) e[K - 2] = B[(size_t)(K - 2) * K + (K - 1)];
    for (int i = 0; i < K; i++) d[i] = B[(size_t)i * K + i];
    double lo = 1e30, hi = 1e30;
    for (int i = 0; i < K; i++) {
        double r = (i > 0 ? fabs(e[i - 1]) : 0.0) + (i < K - 1 ? fabs(e[i]) : 0.0);
        if (d[i] - r < lo) lo = d[i] - r;
        if (d[i] < hi) hi = d[i];
    }
    for (int it = 0; it < 60; it++) {
        double mid = 0.5 * (lo + hi);
        int ok = 1;
        double u = d[0] - mid;
        if (!(u > 0.0)) ok = 0;
        for (int i = 1; i < K && ok; i++) {
            u = (d[i] - mid) - (e[i - 1] * e[i - 1]) / u;
            if (!(u > 0.0)) ok = 0;
        }
        if (ok) lo = mid; else hi = mid;
    }
    free(B); free(v); free(p); free(d); free(e);
    return lo;
}

static double max_eig_symmetric(const double *A_in, int K) {
    double *neg = malloc((size_t)K * K * sizeof(double));
    for (int i = 0; i < K * K; i++) neg[i] = -A_in[i];
    double res = -min_eig_symmetric(neg, K);
    free(neg);
    return res;
}

int main(void) {
    /* Let's check for c = 14, 28, 61:
       What is the symbol of B(z) = sum_{n<=c, odd} mu(n) chi4(n) n^{-1/2} e^{-i z log n}
       on the real line z = xi?
       WAIT A SECOND!
       On L^2(R) (no truncation to [-a, a]), T_n is convolution / translation e^{-i D log n},
       which commutes with T_m^*, and in Fourier space D = -i d/dt:
       A_c has symbol ~ log(4/pi) + Re psi(3/4 + i xi/2) ~ log(|xi|) (grows like log N!).
       And P_c has symbol 2 Re sum_{n<=c} Lambda(n) chi4(n) n^{-1/2} e^{-i xi log n}
       = -2 Re (L'/L_c(1/2 + i xi, chi4)) !
       And B(xi) = prod_{p<=c} (1 - chi4(p) p^{-1/2 - i xi}) = 1 / L_c(1/2 + i xi, chi4) !
       WAIT A SECOND!!
       Does Q_c have a POSITIVE / BOUNDED conjugation by B or B^* even with [-a, a] truncation?
       Let's test BOTH:
       1. What is lam_min(Q_c) vs lam_min(A_c) on the high-frequency tail n > N_mid (e.g. N_mid = 30, 60, 100, 150, 200)?
       2. What is the difference between B^* Q_c B and B^* A_c B?
       Wait: B^* Q_c B = B^* A_c B - B^* P_c B.
       What is B^* P_c B on [-a, a]?!
       B^* P_c B = B^* (B M_t B^{-1} - M_t + (B^*)^{-1} M_t B^* - M_t) B
                 = (B^* B) M_t - B^* M_t B + M_t (B^* B) - B^* M_t B  ??
       WAIT A SECOND! Look at that:
       (B^* B) M_t + M_t (B^* B) - 2 B^* M_t B !!
       That is a DOUBLE COMMUTATOR:
       [B^*, [M_t, B]] ??? Let's check!
       (B^* B) M_t + M_t (B^* B) - 2 B^* M_t B
       = B^* (B M_t - M_t B) + (M_t B^* - B^* M_t) B
       = B^* [B, M_t] + [M_t, B^*] B
       = - B^* [M_t, B] - ([M_t, B])^* B !!
       WAIT A SECOND! Is B^* [M_t, B] bounded?!
       Wait: [M_t, B] = - sum_{n<=c} mu(n) chi4(n) (log n) n^{-1/2} T_n !!
       And B^* [M_t, B] + ([M_t, B])^* B has NO B^{-1}!!
       AND WAIT: what about (B^{-1})^* Q_c B^{-1} vs B^{-1} Q_c (B^{-1})^*?!
       Let's compute the exact norms and spectra of ALL FOUR conjugated operators on high-frequency tail subspaces!
    */
    double cs[] = {14.0, 28.0, 61.0};
    int M = 160;
    int N = 2 * M + 1;
    double *B = malloc((size_t)N * N * sizeof(double));
    double *Binv = malloc((size_t)N * N * sizeof(double));
    double *Qc = malloc((size_t)N * N * sizeof(double));
    double *Ac = malloc((size_t)N * N * sizeof(double));
    double *Pc = malloc((size_t)N * N * sizeof(double));
    double *tmp1 = malloc((size_t)N * N * sizeof(double));
    double *tmp2 = malloc((size_t)N * N * sizeof(double));
    double *BT = malloc((size_t)N * N * sizeof(double));
    double *BinvT = malloc((size_t)N * N * sizeof(double));

    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        double a = 0.5 * log(c);
        int c_int = (int)floor(c);
        printf("=== c = %.1f (a = %.6f), M=%d ===\n", c, a, M);

        memset(B, 0, (size_t)N * N * sizeof(double));
        memset(Binv, 0, (size_t)N * N * sizeof(double));
        for (int n = 1; n <= c_int; n += 2) {
            int ch = chi4(n), mu = mobius(n);
            double cb_inv = ch / sqrt((double)n), cb = mu * cb_inv;
            if (cb == 0.0 && cb_inv == 0.0) continue;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double t = exact_Tn_elem(n, a, M, i, j);
                    B[i * N + j] += cb * t;
                    Binv[i * N + j] += cb_inv * t;
                }
            }
        }
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                BT[i * N + j] = B[j * N + i];
                BinvT[i * N + j] = Binv[j * N + i];
            }
        build_Q_full(c, M, 1, Qc);
        build_Q_full(c, M, 0, Ac);
        for (int i = 0; i < N * N; i++) Pc[i] = Ac[i] - Qc[i];

        /* Compare norms and min eigs of:
           1) Q_c, A_c, P_c on high modes [K0..K1]
           2) B^T Q_c B, B^T A_c B, B^T P_c B on high modes [K0..K1]
           3) B^{-1} Q_c B^{-T}, B^{-1} A_c B^{-T}, B^{-1} P_c B^{-T} on high modes [K0..K1]
           Wait: also check B Q_c B^T and B^{-T} Q_c B^{-1}!
        */
        int K0s[] = {40, 80, 110};
        int K1 = 140;
        for (int ki = 0; ki < 3; ki++) {
            int K0 = K0s[ki];
            int len = K1 - K0 + 1;
            int Ksub = 2 * len;
            int *idx = malloc(Ksub * sizeof(int));
            for (int k = 0; k < len; k++) { idx[k] = K0 + k; idx[len + k] = M + K0 + k; }

            double *sub = malloc((size_t)Ksub * Ksub * sizeof(double));
            #define EVAL_SUB(MAT, NAME) do { \
                for (int i = 0; i < Ksub; i++) \
                    for (int j = 0; j < Ksub; j++) \
                        sub[i * Ksub + j] = (MAT)[idx[i] * N + idx[j]]; \
                printf("  [%3d..%3d] %-18s: eig in [%8.4f, %8.4f]\n", \
                       K0, K1, NAME, min_eig_symmetric(sub, Ksub), max_eig_symmetric(sub, Ksub)); \
            } while(0)

            EVAL_SUB(Qc, "Q_c");
            EVAL_SUB(Ac, "A_c");
            EVAL_SUB(Pc, "P_c");

            matmul(N, BT, Qc, tmp1); matmul(N, tmp1, B, tmp2);
            EVAL_SUB(tmp2, "B^T Q_c B");
            matmul(N, BT, Ac, tmp1); matmul(N, tmp1, B, tmp2);
            EVAL_SUB(tmp2, "B^T A_c B");
            matmul(N, BT, Pc, tmp1); matmul(N, tmp1, B, tmp2);
            EVAL_SUB(tmp2, "B^T P_c B");

            matmul(N, Binv, Qc, tmp1); matmul(N, tmp1, BinvT, tmp2);
            EVAL_SUB(tmp2, "B^-1 Q_c B^-T");
            matmul(N, Binv, Pc, tmp1); matmul(N, tmp1, BinvT, tmp2);
            EVAL_SUB(tmp2, "B^-1 P_c B^-T");
            printf("\n");
            free(idx); free(sub);
        }
    }

    free(B); free(Binv); free(Qc); free(Ac); free(Pc); free(tmp1); free(tmp2); free(BT); free(BinvT);
    return 0;
}

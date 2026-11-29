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
    double *S = calloc(M + 1, sizeof(double)), *D = calloc(M + 1, sizeof(double));
    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) { alphas[j] = 2.0 * j + 1.5; c_pows[j] = exp(-alphas[j] * two_a); }
    double log4pi = log(4.0 / M_PI), r0, i0, r1, i1;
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
                double W = lam * chi4(n) / sqrt((double)n), y = log((double)n);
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
        Q[0 * N + n] = Q[n * N + 0] = -sgn_n * sqrt(2.0) * S[n] / (M_PI * n);
        Q[n * N + n] = D[n] + S[n] / (M_PI * n);
        for (int m = n + 1; m <= M; m++) {
            double sgn = ((n - m) & 1) ? -1.0 : 1.0;
            Q[n * N + m] = Q[m * N + n] = -2.0 * sgn * ((double)m * S[m] - (double)n * S[n]) / (M_PI * ((double)n * n - (double)m * m));
        }
    }
    for (int n = 1; n <= M; n++) {
        int rn = M + n;
        Q[rn * N + rn] = D[n] - S[n] / (M_PI * n);
        for (int m = n + 1; m <= M; m++) {
            int rm = M + m;
            double sgn = ((n - m) & 1) ? -1.0 : 1.0;
            Q[rn * N + rm] = Q[rm * N + rn] = -2.0 * sgn * ((double)n * S[m] - (double)m * S[n]) / (M_PI * ((double)n * n - (double)m * m));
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

static void sym_eig_minmax(const double *A_in, int K, double *out_min, double *out_max) {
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
    double lo = 1e30, hi = -1e30;
    for (int i = 0; i < K; i++) {
        double r = (i > 0 ? fabs(e[i - 1]) : 0.0) + (i < K - 1 ? fabs(e[i]) : 0.0);
        if (d[i] - r < lo) lo = d[i] - r;
        if (d[i] + r > hi) hi = d[i] + r;
    }
    double a0 = lo, b0 = hi;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (a0 + b0);
        int neg = 0;
        double u = d[0] - mid;
        if (u <= 0.0) neg++;
        for (int i = 1; i < K; i++) {
            if (fabs(u) < 1e-30) u = (u >= 0 ? 1e-30 : -1e-30);
            u = (d[i] - mid) - (e[i - 1] * e[i - 1]) / u;
            if (u <= 0.0) neg++;
        }
        if (neg == 0) a0 = mid; else b0 = mid;
    }
    *out_min = 0.5 * (a0 + b0);
    a0 = lo; b0 = hi;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (a0 + b0);
        int neg = 0;
        double u = d[0] - mid;
        if (u <= 0.0) neg++;
        for (int i = 1; i < K; i++) {
            if (fabs(u) < 1e-30) u = (u >= 0 ? 1e-30 : -1e-30);
            u = (d[i] - mid) - (e[i - 1] * e[i - 1]) / u;
            if (u <= 0.0) neg++;
        }
        if (neg < K) a0 = mid; else b0 = mid;
    }
    *out_max = 0.5 * (a0 + b0);
    free(B); free(v); free(p); free(d); free(e);
}

int main(void) {
    /* Let's check the EXACT multivariable / commutator version of:
       H_p = (I - z_p T_p^*)^{-1} (I - p^{-1} T_p^* T_p) (I - z_p T_p)^{-1} > 0
       and the question:
       Can we write a GLOBAL / MULTIVARIABLE identity over all primes p <= c
       that couples B_c = prod_p (I - z_p T_p) with M_t and A_c?

       Let's test BOTH:
       1. For each prime p <= c, define B_p = I - z_p T_p, and B_{\ne p} = prod_{q != p} (I - z_q T_q), so B_c = B_p B_{\ne p} = B_{\ne p} B_p.
          Notice that:
            P_c^+ = sum_{p <= c} (log p) z_p T_p B_p^{-1} = sum_{p <= c} (log p) (B_p^{-1} - I) !
          And:
            H_p = B_p^{-1} + (B_p^*)^{-1} - I = (B_p^*)^{-1} (I - p^{-1} T_p^* T_p) B_p^{-1} > 0.
          What happens if we conjugate P_c = sum_p (log p) (H_p - I) by B_c^* ... B_c?
            B_c^* H_p B_c = B_{\ne p}^* (I - p^{-1} T_p^* T_p) B_{\ne p} >= (1 - 1/p) B_{\ne p}^* B_{\ne p} !!
          WAIT A SECOND!!
          READ THAT AGAIN!!
          B_c = B_p B_{\ne p} = B_{\ne p} B_p  (BECAUSE ALL B_q COMMUTE ON L^2[-a,a]!!)
          THEREFORE:
            B_c^* H_p B_c = B_{\ne p}^* B_p^* [ (B_p^*)^{-1} (I - p^{-1} T_p^* T_p) B_p^{-1} ] B_p B_{\ne p}
                          = B_{\ne p}^* (I - p^{-1} T_p^* T_p) B_{\ne p} !!
          WAIT A SECOND!!
          Every single term B_c^* H_p B_c is STILL STRICTLY POSITIVE DEFINITE (and in fact >= (1 - 1/p) B_{\ne p}^* B_{\ne p})!!
          AND WHAT ABOUT B_c^* P_c B_c?!
            B_c^* P_c B_c = sum_{p <= c} (log p) [ B_{\ne p}^* (I - p^{-1} T_p^* T_p) B_{\ne p} - B_c^* B_c ] !!
          HOLD EVERYTHING!!
          LOOK AT THE DIFFERENCE INSIDE THE BRACKET FOR EACH PRIME p:
            B_{\ne p}^* (I - p^{-1} T_p^* T_p) B_{\ne p}  -  B_c^* B_c
          Since B_c = (I - z_p T_p) B_{\ne p} = B_{\ne p} - z_p T_p B_{\ne p}:
            B_c^* B_c = B_{\ne p}^* (I - z_p T_p^*) (I - z_p T_p) B_{\ne p}
                      = B_{\ne p}^* (I - z_p (T_p + T_p^*) + p^{-1} T_p^* T_p) B_{\ne p} !
          Wait: subtract them:
            B_{\ne p}^* (I - p^{-1} T_p^* T_p) B_{\ne p} - B_c^* B_c
            = B_{\ne p}^* [ z_p (T_p + T_p^*) - 2 p^{-1} T_p^* T_p ] B_{\ne p} !!
          Wait: check! Is that also equal to:
            B_c^* (H_p - I) B_c = B_{\ne p}^* (B_p^* + B_p - 2 B_p^* B_p) B_{\ne p} ?!
            Check: B_p = I - z_p T_p => B_p^* + B_p - 2 B_p^* B_p = (2I - z_p(T_p + T_p^*)) - 2(I - z_p(T_p + T_p^*) + p^{-1} T_p^* T_p) = z_p(T_p + T_p^*) - 2 p^{-1} T_p^* T_p!
          YES! And when we sum (log p) B_{\ne p}^* (B_p^* + B_p - 2 B_p^* B_p) B_{\ne p} over all primes p <= c, it equals:
            B_c^* P_c B_c = - B_c^* [M_t, B_c] - [M_t, B_c]^* B_c = {M_t, B_c^* B_c} - 2 B_c^* M_t B_c !!

       2. NOW CHECK: What about in Q_c = (A_c + (sum log p) I) - sum (log p) H_p ?!
          Wait: in Q_c = A_c - sum (log p)(H_p - I):
          What is the spectrum of (A_c + (sum log p) I) vs sum (log p) H_p, AND what happens if we ONLY split off a few primes (e.g. p=3,5)?
          Let's check in C!
    */
    double cs[] = {14.0, 28.0, 36.0, 61.0};
    int M = 100, N = 2 * M + 1;
    double *Ac = malloc((size_t)N * N * sizeof(double));
    double *Qc = malloc((size_t)N * N * sizeof(double));
    double *Pc = malloc((size_t)N * N * sizeof(double));
    double *B = malloc((size_t)N * N * sizeof(double));
    double *BT = malloc((size_t)N * N * sizeof(double));
    double *tmp1 = malloc((size_t)N * N * sizeof(double));
    double *tmp2 = malloc((size_t)N * N * sizeof(double));
    double *lhs = calloc((size_t)N * N, sizeof(double));
    double *Bnp = malloc((size_t)N * N * sizeof(double));
    double *BnpT = malloc((size_t)N * N * sizeof(double));
    double *Mp = malloc((size_t)N * N * sizeof(double));

    for (int ci = 0; ci < 4; ci++) {
        double c = cs[ci], a = 0.5 * log(c);
        int c_int = (int)floor(c);
        build_Q_full(c, M, 1, Qc);
        build_Q_full(c, M, 0, Ac);
        for (int i = 0; i < N * N; i++) Pc[i] = Ac[i] - Qc[i];

        memset(B, 0, (size_t)N * N * sizeof(double));
        for (int n = 1; n <= c_int; n += 2) {
            int mu = mobius(n); if (mu == 0) continue;
            double cb = mu * chi4(n) / sqrt((double)n);
            for (int i = 0; i < N; i++)
                for (int j = 0; j < N; j++)
                    B[i*N+j] += cb * exact_Tn_elem(n, a, M, i, j);
        }
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) BT[i*N+j] = B[j*N+i];

        /* Check A_c + (sum log p) I */
        double sum_logp = 0.0;
        for (int p = 3; p <= c_int; p += 2) {
            int isp = 1; for (int d = 3; d * d <= p; d += 2) if (p % d == 0) { isp = 0; break; }
            if (isp) sum_logp += log((double)p);
        }
        double amin, amax;
        sym_eig_minmax(Ac, N, &amin, &amax);
        printf("c=%4.1f: eig(A_c) = [%.4f, %.4f], sum_logp = %.4f => A_c + (sum log p)I >= %.4f\n",
               c, amin, amax, sum_logp, amin + sum_logp);

        /* Also verify sum_{p<=c} (log p) B_{\ne p}^* (z_p(T_p+T_p^*) - 2 p^{-1} T_p^* T_p) B_{\ne p} vs B^* P_c B on Fourier M=100 */
        memset(lhs, 0, (size_t)N * N * sizeof(double));
        for (int p = 3; p <= c_int; p += 2) {
            int isp = 1; for (int d = 3; d * d <= p; d += 2) if (p % d == 0) { isp = 0; break; }
            if (!isp) continue;
            double lp = log((double)p), zp = chi4(p) / sqrt((double)p);
            /* B_{\ne p} = sum_{n<=c, odd, p \nmid n} mu(n) chi4(n)/sqrt(n) T_n */
            memset(Bnp, 0, (size_t)N * N * sizeof(double));
            for (int n = 1; n <= c_int; n += 2) {
                if (n % p == 0) continue;
                int mu = mobius(n); if (mu == 0) continue;
                double cb = mu * chi4(n) / sqrt((double)n);
                for (int i = 0; i < N; i++)
                    for (int j = 0; j < N; j++)
                        Bnp[i*N+j] += cb * exact_Tn_elem(n, a, M, i, j);
            }
            for (int i = 0; i < N; i++)
                for (int j = 0; j < N; j++) BnpT[i*N+j] = Bnp[j*N+i];

            /* Build Tp */
            memset(tmp1, 0, (size_t)N * N * sizeof(double));
            for (int i = 0; i < N; i++)
                for (int j = 0; j < N; j++)
                    tmp1[i*N+j] = exact_Tn_elem(p, a, M, i, j);
            /* Mp = z_p (T_p + T_p^*) - 2/p T_p^* T_p */
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double tpst = 0.0;
                    for (int k = 0; k < N; k++) tpst += tmp1[k*N+i] * tmp1[k*N+j];
                    Mp[i*N+j] = zp * (tmp1[i*N+j] + tmp1[j*N+i]) - (2.0 / p) * tpst;
                }
            }
            matmul(N, BnpT, Mp, tmp1);
            matmul(N, tmp1, Bnp, tmp2);
            for (int i = 0; i < N * N; i++) lhs[i] += lp * tmp2[i];
        }
        matmul(N, BT, Pc, tmp1);
        matmul(N, tmp1, B, tmp2);
        double max_d = 0.0;
        for (int i = 0; i < N * N; i++) {
            double d = fabs(lhs[i] - tmp2[i]);
            if (d > max_d) max_d = d;
        }
        printf("  Fourier M=%d max |sum_p logp B_{!=p}^* (z_p(T_p+T_p^*)-2/p T_p^*T_p) B_{!=p} - B^* P_c B| = %.3e (truncation at M=%d)\n",
               M, max_d, M);
    }

    free(Ac); free(Qc); free(Pc); free(B); free(BT); free(tmp1); free(tmp2);
    free(lhs); free(Bnp); free(BnpT); free(Mp);
    return 0;
}

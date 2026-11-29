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
    /* Let's check:
       Does the finite-prime Caratheodory-Toeplitz product or sum H_p help bound P_c on L^2[-a, a],
       OR does it explain why <P_c u0, u0> < 0 and can we test a Schur/Toeplitz SOS on P_c or H_p?
       Wait: look at the formula:
         Q_c = (A_c + sum_{p<=c} (log p) I) - sum_{p<=c} (log p) H_p,
       where every H_p = (I - z_p T_p^*)^{-1} (I - p^{-1} T_p^* T_p) (I - z_p T_p)^{-1} > 0!
       Wait: what is the MAXIMUM eigenvalue of sum_{p<=c} (log p) H_p?!
       In our earlier nc_more.c, we printed:
         c=61: eig(P_c) = [-4.2554, 4.0349], while sum_{p<=61} log p = 52.4258,
         so eig(sum (log p) H_p) = [52.4258 - 4.2554, 52.4258 + 4.0349] = [48.1704, 56.4607]!!
       WAIT A SECOND!!
       Look at the individual H_p upper bounds vs the actual max eigenvalue of sum (log p) H_p:
       Individual H_p upper bounds gave sum (log p) (1+r)/(1-r) = 52.43 + 29.42 = 81.85!
       Whereas the ACTUAL max eigenvalue of sum (log p) H_p is 56.46 (because different H_p's peak at different frequencies / phases due to chi_4(p)!)!

       AND wait: what about the partial Euler product L_c = prod_{p<=c} (I - z_p T_p)^{-1}?
       Wait: on the interval [-a, a], is there a DIFFERENT product of H_p's or C_p's?
       Let's check:
         What is the product of C_p = (I + z_p T_p)(I - z_p T_p)^{-1} = 2 (I - z_p T_p)^{-1} - I ?!
         Wait: C_p commutes with C_q (since all T_p commute!).
         So what is prod_{p<=c} C_p?! It is NOT L_c, because each factor has (I + z_p T_p)(I - z_p T_p)^{-1} (like a Cayley transform / Blaschke/Schur-Caratheodory product!).
         Wait: on L^2[-a, a], since C_p = 2 B_p^{-1} - I has Re(C_p) = H_p > 0, does prod_{p<=c} C_p have positive real part? No, the product of two matrices with positive real part doesn't necessarily have positive real part unless they are special!
         Wait: what DOES the logarithmic derivative of prod_p C_p or prod_p (I - z_p T_p)^{-1} give?!
         For L_c = prod_p (I - z_p T_p)^{-1}:
           -[M_t, L_c] L_c^{-1} = ... wait: L_c^{-1} = B_c, so [M_t, L_c] B_c = - L_c [M_t, B_c] = ...
           Wait: B_c = L_c^{-1} => -[M_t, B_c] L_c = P_c^+!
         What about the product of C_p's:
           D_c := prod_{p<=c} (I + z_p T_p)(I - z_p T_p)^{-1}?
           Its log derivative: -[M_t, D_c] D_c^{-1} = 2 sum_{p<=c} (log p) z_p T_p (I - z_p^2 T_p^2)^{-1}!
           (That sums over ODD powers k = 1, 3, 5, ... with factor 2!)
         And what about for a single prime p:
           Look at Q_c = A_c - sum_{p<=c} (log p)(H_p - I).
           At high frequency (say modes [80..130] at c=61), what is the spectrum of A_c + sum (log p) I vs sum (log p) H_p?
           A_c >= 4.4, so A_c + 52.43 I >= 56.83 I!
           And sum (log p) H_p <= 52.43 + 4.03 = 56.46 I!
           So A_c + sum (log p) I - sum (log p) H_p >= (56.83 - 56.46) I = 0.37 I!
    */
    double cs[] = {14.0, 28.0, 36.0, 61.0};
    int M = 100, N = 2 * M + 1;
    double *Ac = malloc((size_t)N * N * sizeof(double));
    double *Qc = malloc((size_t)N * N * sizeof(double));
    double *Pc = malloc((size_t)N * N * sizeof(double));
    double *SumHp = malloc((size_t)N * N * sizeof(double));
    double *AplusS = malloc((size_t)N * N * sizeof(double));

    for (int ci = 0; ci < 4; ci++) {
        double c = cs[ci];
        int c_int = (int)floor(c);
        build_Q_full(c, M, 1, Qc);
        build_Q_full(c, M, 0, Ac);
        double sum_logp = 0.0;
        for (int p = 3; p <= c_int; p += 2) {
            int isp = 1; for (int d = 3; d * d <= p; d += 2) if (p % d == 0) { isp = 0; break; }
            if (isp) sum_logp += log((double)p);
        }
        for (int i = 0; i < N * N; i++) {
            Pc[i] = Ac[i] - Qc[i];
            SumHp[i] = Pc[i] + ((i % (N + 1) == 0) ? sum_logp : 0.0);
            AplusS[i] = Ac[i] + ((i % (N + 1) == 0) ? sum_logp : 0.0);
        }
        double sh_lo, sh_hi, as_lo, as_hi;
        sym_eig_minmax(SumHp, N, &sh_lo, &sh_hi);
        sym_eig_minmax(AplusS, N, &as_lo, &as_hi);
        printf("c=%4.1f: eig(A_c + sum logp I) = [%.4f, %.4f], eig(sum logp H_p) = [%.4f, %.4f]\n",
               c, as_lo, as_hi, sh_lo, sh_hi);
    }
    free(Ac); free(Qc); free(Pc); free(SumHp); free(AplusS);
    return 0;
}

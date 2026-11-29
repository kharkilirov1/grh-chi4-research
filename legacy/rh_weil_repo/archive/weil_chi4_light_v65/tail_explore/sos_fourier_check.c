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

/* Mobius mu(n) */
static int mobius(int n) {
    int mu = 1;
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            if ((n / p) % p == 0) return 0;
            mu = -mu;
            n /= p;
        }
    }
    if (n > 1) mu = -mu;
    return mu;
}

/* von Mangoldt Lambda(n) */
static double von_mangoldt(int n) {
    for (int p = 2; p * p <= n; p++) {
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            return (n == 1) ? log((double)p) : 0.0;
        }
    }
    return (n > 1) ? log((double)n) : 0.0;
}

/* Full real Fourier basis on [-a, a]:
   idx 0: phi_0(t) = 1/sqrt(2a)  (even)
   idx 1..M: phi_{2k-1}(t) = cos(k pi t / a)/sqrt(a)  (even, k=1..M)
   idx M+1..2M: psi_k(t) = sin(k pi t / a)/sqrt(a)   (odd,  k=1..M)
   Wait: let's index more cleanly:
   idx 0: const (even, k=0)
   idx 1..M: cos(k pi t / a)/sqrt(a)  (even, k=1..M)
   idx M+1..2M: sin(k pi t / a)/sqrt(a) (odd, k=1..M)
   Total dim N = 2*M + 1.
*/

/* Exact matrix element <T_n e_i, e_j> = int_{-a + y}^{a} e_i(t - y) e_j(t) dt where y = log(n) */
/* We use exact analytical formulas verified against quadrature!
   Actually let's write exact analytical formulas for int_{x0}^{x1} f(t-y) g(t) dt,
   and cross-check with Gauss-Legendre!
*/
static double exact_Tn_elem(int n_int, double a, int M, int row, int col) {
    /* row = j (test function e_j(t)), col = i (input function e_i(t-y)) */
    double y = log((double)n_int);
    if (y >= 2.0 * a) return 0.0;

    int is_odd_r = (row > M);
    int kr = (row == 0) ? 0 : (is_odd_r ? (row - M) : row);
    int is_odd_c = (col > M);
    int kc = (col == 0) ? 0 : (is_odd_c ? (col - M) : col);

    /* Integral over t in [-a + y, a] of e_col(t - y) * e_row(t) dt.
       Let L = 2*a - y, mid = y/2. Shift t = mid + u, u in [-L/2, L/2].
       Wait: simpler: use trig product-to-sum and integrate directly on [-a+y, a]!
       Let wc = kc*pi/a, wr = kr*pi/a.
       Let's define:
       For phase phi(t) = A*t + B, int_{-a+y}^{a} cos(A*t + B) dt:
         if |A| == 0: L * cos(B)
         else: (sin(A*a + B) - sin(A*(-a+y) + B)) / A = 2*sin(A*L/2)*cos(A*(y/2) + B) / A
       And int_{-a+y}^{a} sin(A*t + B) dt:
         if |A| == 0: L * sin(B)
         else: 2*sin(A*L/2)*sin(A*(y/2) + B) / A
       Let's verify!
       t0 = -a + y, t1 = a => (t1+t0)/2 = y/2, (t1-t0)/2 = a - y/2 = L/2.
       int_{t0}^{t1} exp(i*(A*t + B)) dt = exp(i*(A*y/2 + B)) * 2*sin(A*L/2)/A.
       Taking Re and Im gives the EXACT formulas for cos and sin!
    */
    double L = 2.0 * a - y;
    double halfL = 0.5 * L;
    double mid = 0.5 * y;

    double norm = 1.0 / a;
    if (kr == 0) norm /= sqrt(2.0);
    if (kc == 0) norm /= sqrt(2.0);

    double wc = kc * M_PI / a;
    double wr = kr * M_PI / a;

    /* Helper lambda via inline math:
       c_c: cos(wc*(t - y)) * cos(wr*t) = 0.5*(cos((wc+wr)*t - wc*y) + cos((wc-wr)*t - wc*y))
       c_s: cos(wc*(t - y)) * sin(wr*t) = 0.5*(sin((wr+wc)*t - wc*y) + sin((wr-wc)*t - wc*y))
       s_c: sin(wc*(t - y)) * cos(wr*t) = 0.5*(sin((wc+wr)*t - wc*y) + sin((wc-wr)*t - wc*y))
       s_s: sin(wc*(t - y)) * sin(wr*t) = 0.5*(cos((wc-wr)*t - wc*y) - cos((wc+wr)*t - wc*y))
       Note: when kc == 0, e_col is cos(0)/sqrt(2a) so cos(wc*(t-y)) = 1 works directly!
       When kr == 0, cos(wr*t) = 1 works directly!
    */
    auto_int: ;
    #define INT_COS(A, B) ( (fabs(A) < 1e-13) ? (L * cos(B)) : (2.0 * sin((A)*halfL) * cos((A)*mid + (B)) / (A)) )
    #define INT_SIN(A, B) ( (fabs(A) < 1e-13) ? (L * sin(B)) : (2.0 * sin((A)*halfL) * sin((A)*mid + (B)) / (A)) )

    double val = 0.0;
    if (!is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_COS(wc + wr, -wc * y) + INT_COS(wc - wr, -wc * y));
    } else if (!is_odd_c && is_odd_r) {
        val = 0.5 * (INT_SIN(wr + wc, -wc * y) + INT_SIN(wr - wc, -wc * y));
    } else if (is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_SIN(wc + wr, -wc * y) + INT_SIN(wc - wr, -wc * y));
    } else {
        val = 0.5 * (INT_COS(wc - wr, -wc * y) - INT_COS(wc + wr, -wc * y));
    }
    return norm * val;
}

/* Exact matrix element <M_t e_i, e_j> = int_{-a}^{a} t * e_i(t) * e_j(t) dt */
static double exact_Mt_elem(double a, int M, int row, int col) {
    /* t is odd, so nonzero only if row and col have OPPOSITE parity! */
    int is_odd_r = (row > M);
    int kr = (row == 0) ? 0 : (is_odd_r ? (row - M) : row);
    int is_odd_c = (col > M);
    int kc = (col == 0) ? 0 : (is_odd_c ? (col - M) : col);
    if (is_odd_r == is_odd_c) return 0.0;

    /* Put even as kc, odd as kr (since Mt is symmetric) */
    if (is_odd_c) { int tmp = kc; kc = kr; kr = tmp; }
    /* Now kc is even (>=0), kr is odd (>=1) */
    /* int_{-a}^{a} t * cos(kc*pi*t/a) * sin(kr*pi*t/a) dt */
    if (kc == 0) {
        /* 1/(a*sqrt(2)) * int_{-a}^{a} t * sin(kr*pi*t/a) dt
           = 1/(a*sqrt(2)) * (-2*a^2 * (-1)^kr / (kr*pi)) = -sqrt(2) * a * (-1)^kr / (kr*pi) */
        double sgn = (kr & 1) ? -1.0 : 1.0;
        return -sqrt(2.0) * a * sgn / (kr * M_PI);
    } else {
        /* 1/a * int_{-a}^{a} t * cos(kc*pi*t/a) * sin(kr*pi*t/a) dt
           = 1/(2a) * int_{-a}^{a} t * (sin((kr+kc)*pi*t/a) + sin((kr-kc)*pi*t/a)) dt
           If kr == kc: 1/(2a) * (-2*a^2 * 1 / (2*kr*pi)) = -a / (2*kr*pi).
           If kr != kc: 1/(2a) * (-2*a^2 * (-1)^{kr+kc}) * (1/(kr+kc) + 1/(kr-kc)) / pi
                      = -2 * a * (-1)^{kr-kc} * kr / (pi * (kr^2 - kc^2)).
           Wait: check sign!
           int_{-a}^{a} t sin(m pi t/a) dt = [ -t a/(m pi) cos(m pi t/a) + ... ]_{-a}^{a} = -2 a^2 (-1)^m / (m pi).
           So for kr == kc: m = 2*kr, (-1)^{2kr} = +1 => 1/(2a) * (-2 a^2 / (2 kr pi)) = -a / (2 kr pi).
           For kr != kc: (-1)^{kr+kc} = (-1)^{kr-kc}, and 1/(kr+kc) + 1/(kr-kc) = 2*kr / (kr^2 - kc^2).
           Wait: 1/(2a) * (-2 a^2 (-1)^{kr-kc} / pi) * 2*kr / (kr^2 - kc^2) = -2 a (-1)^{kr-kc} kr / (pi (kr^2 - kc^2)).
        */
        if (kr == kc) {
            return -a / (2.0 * kr * M_PI);
        } else {
            double sgn = ((kr - kc) & 1) ? -1.0 : 1.0;
            return -2.0 * a * sgn * kr / (M_PI * ((double)kr * kr - (double)kc * kc));
        }
    }
}

/* Matrix multiply C = A * B (N x N) */
static void matmul(int N, const double *A, const double *B, double *C) {
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double s = 0.0;
            for (int k = 0; k < N; k++) s += A[i * N + k] * B[k * N + j];
            C[i * N + j] = s;
        }
    }
}

/* Matrix inversion via Gauss-Jordan with partial pivoting */
static int matinv(int N, const double *A, double *inv) {
    double *aug = malloc((size_t)N * 2 * N * sizeof(double));
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            aug[i * 2 * N + j] = A[i * N + j];
            aug[i * 2 * N + N + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int col = 0; col < N; col++) {
        int piv = col;
        double maxv = fabs(aug[col * 2 * N + col]);
        for (int r = col + 1; r < N; r++) {
            double v = fabs(aug[r * 2 * N + col]);
            if (v > maxv) { maxv = v; piv = r; }
        }
        if (maxv < 1e-14) { free(aug); return -1; }
        if (piv != col) {
            for (int j = 0; j < 2 * N; j++) {
                double tmp = aug[col * 2 * N + j];
                aug[col * 2 * N + j] = aug[piv * 2 * N + j];
                aug[piv * 2 * N + j] = tmp;
            }
        }
        double d = 1.0 / aug[col * 2 * N + col];
        for (int j = 0; j < 2 * N; j++) aug[col * 2 * N + j] *= d;
        for (int r = 0; r < N; r++) {
            if (r == col) continue;
            double f = aug[r * 2 * N + col];
            if (f == 0.0) continue;
            for (int j = 0; j < 2 * N; j++) aug[r * 2 * N + j] -= f * aug[col * 2 * N + j];
        }
    }
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) inv[i * N + j] = aug[i * 2 * N + N + j];
    }
    free(aug);
    return 0;
}

static double max_abs_diff(int N, const double *A, const double *B) {
    double m = 0.0;
    for (int i = 0; i < N * N; i++) {
        double d = fabs(A[i] - B[i]);
        if (d > m) m = d;
    }
    return m;
}

static double frob_diff(int N, const double *A, const double *B) {
    double s = 0.0;
    for (int i = 0; i < N * N; i++) {
        double d = A[i] - B[i];
        s += d * d;
    }
    return sqrt(s);
}

/* Compute Q_c (and A_c = Q_arch) in the full basis (even 0..M, then odd 1..M) */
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
            double W = lam * chi4(n) / sqrt((double)n);
            double y = log((double)n);
            sumP0 += 2.0 * W * (1.0 - y / two_a);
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

    /* Even block: 0..M */
    Q[0 * N + 0] = D[0];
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
    /* Odd block: M+1..2M */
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

int main(void) {
    double cs[] = {14.0, 28.0, 61.0};
    int M = 80; /* 161 x 161 Fourier basis */
    int N = 2 * M + 1;
    printf("Testing on truncated Fourier basis M=%d (N=%d x %d)\n", M, N, N);
    printf("Note: exact identities on L^2[-a,a] only fail at the Fourier truncation boundary unless we check interior/low modes or grid.\n");
    printf("Let's check BOTH Fourier truncation residuals (with M=%d) AND low-mode/collocation residuals!\n\n", M);

    double *Mt = malloc((size_t)N * N * sizeof(double));
    double *B = malloc((size_t)N * N * sizeof(double));
    double *Binv = malloc((size_t)N * N * sizeof(double));
    double *Binv_num = malloc((size_t)N * N * sizeof(double));
    double *Pc_plus = malloc((size_t)N * N * sizeof(double));
    double *Pc = malloc((size_t)N * N * sizeof(double));
    double *Qc = malloc((size_t)N * N * sizeof(double));
    double *Ac = malloc((size_t)N * N * sizeof(double));
    double *tmp1 = malloc((size_t)N * N * sizeof(double));
    double *tmp2 = malloc((size_t)N * N * sizeof(double));
    double *Id = calloc((size_t)N * N, sizeof(double));
    for (int i = 0; i < N; i++) Id[i * N + i] = 1.0;

    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        double a = 0.5 * log(c);
        int c_int = (int)floor(c);
        printf("=== c = %.1f (a = %.6f) ===\n", c, a);

        /* Build Mt */
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                Mt[i * N + j] = exact_Mt_elem(a, M, i, j);

        /* Build B, Binv, Pc_plus */
        memset(B, 0, (size_t)N * N * sizeof(double));
        memset(Binv, 0, (size_t)N * N * sizeof(double));
        memset(Pc_plus, 0, (size_t)N * N * sizeof(double));

        for (int n = 1; n <= c_int; n += 2) {
            int ch = chi4(n);
            int mu = mobius(n);
            double lam = von_mangoldt(n);
            double coeff_binv = ch / sqrt((double)n);
            double coeff_b = mu * coeff_binv;
            double coeff_p = lam * coeff_binv;
            if (coeff_b == 0.0 && coeff_binv == 0.0 && coeff_p == 0.0) continue;

            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double tnij = exact_Tn_elem(n, a, M, i, j);
                    B[i * N + j] += coeff_b * tnij;
                    Binv[i * N + j] += coeff_binv * tnij;
                    Pc_plus[i * N + j] += coeff_p * tnij;
                }
            }
        }

        /* Check T_3 * T_5 vs T_15 if c >= 15, or T_3 * T_3 vs T_9 */
        {
            double *T3 = malloc((size_t)N * N * sizeof(double));
            double *T5 = malloc((size_t)N * N * sizeof(double));
            double *T15 = malloc((size_t)N * N * sizeof(double));
            for (int i = 0; i < N; i++)
                for (int j = 0; j < N; j++) {
                    T3[i * N + j] = exact_Tn_elem(3, a, M, i, j);
                    T5[i * N + j] = exact_Tn_elem(5, a, M, i, j);
                    T15[i * N + j] = exact_Tn_elem(15, a, M, i, j);
                }
            matmul(N, T3, T5, tmp1);
            matmul(N, T5, T3, tmp2);
            printf("  [Check 1] ||T3*T5 - T15||_max (Fourier M=%d): %.3e, ||T3*T5 - T5*T3||_max: %.3e\n",
                   M, max_abs_diff(N, tmp1, T15), max_abs_diff(N, tmp1, tmp2));
            /* Check inner subblock 0..20 (low modes) */
            double low_diff = 0.0;
            for (int i = 0; i <= 15; i++)
                for (int j = 0; j <= 15; j++) {
                    double d = fabs(tmp1[i * N + j] - T15[i * N + j]);
                    if (d > low_diff) low_diff = d;
                }
            printf("  [Check 1] low-mode (0..15) ||T3*T5 - T15||_max: %.3e\n", low_diff);
            free(T3); free(T5); free(T15);
        }

        /* Check B * Binv vs I */
        matmul(N, B, Binv, tmp1);
        printf("  [Check 3] ||B * Binv - I||_max (Fourier M=%d): %.3e\n", M, max_abs_diff(N, tmp1, Id));

        /* Check B * Mt * Binv - Mt vs Pc_plus */
        matinv(N, B, Binv_num);
        matmul(N, B, Mt, tmp1);
        matmul(N, tmp1, Binv, tmp2);
        for (int i = 0; i < N * N; i++) tmp2[i] -= Mt[i];
        printf("  [Check 4] ||(B*Mt*Binv - Mt) - Pc+||_max (Fourier M=%d): %.3e\n", M, max_abs_diff(N, tmp2, Pc_plus));

        /* Also using exact numerical inverse B^{-1} in truncated space: */
        matmul(N, tmp1, Binv_num, tmp2);
        for (int i = 0; i < N * N; i++) tmp2[i] -= Mt[i];
        printf("  [Check 4b] ||(B*Mt*B^{-1}_num - Mt) - Pc+||_max: %.3e\n", max_abs_diff(N, tmp2, Pc_plus));

        /* Check Q_c vs A_c - (Pc+ + (Pc+)^*) */
        build_Q_full(c, M, 1, Qc);
        build_Q_full(c, M, 0, Ac);
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                Pc[i * N + j] = Pc_plus[i * N + j] + Pc_plus[j * N + i];
                tmp1[i * N + j] = Ac[i * N + j] - Pc[i * N + j];
            }
        }
        printf("  [Check 5] ||Q_c - (A_c - Pc)||_max: %.3e\n", max_abs_diff(N, Qc, tmp1));

        /* Check low-mode subblock (cos/sin k<=10) for (B*Mt*Binv - Mt) - Pc+ */
        double low_err = 0.0;
        matmul(N, B, Mt, tmp1);
        matmul(N, tmp1, Binv, tmp2);
        for (int r = 0; r <= 10; r++) {
            for (int s = 0; s <= 10; s++) {
                int ir = r, is = s;
                double d = fabs((tmp2[ir * N + is] - Mt[ir * N + is]) - Pc_plus[ir * N + is]);
                if (d > low_err) low_err = d;
            }
        }
        printf("  [Check 4 low-mode k<=10] max diff: %.3e\n\n", low_err);
    }

    free(Mt); free(B); free(Binv); free(Binv_num); free(Pc_plus); free(Pc);
    free(Qc); free(Ac); free(tmp1); free(tmp2); free(Id);
    return 0;
}

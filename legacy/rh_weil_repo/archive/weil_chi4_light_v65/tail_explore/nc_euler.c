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

static int is_prime(int n) {
    if (n < 2) return 0;
    for (int d = 2; d * d <= n; d++) if (n % d == 0) return 0;
    return 1;
}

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

/* Basis matching cert_chain_27_61.py:
   row/col 0: -1/sqrt(2a)
   1..M: cos(k pi t / a)/sqrt(a)
   M+1..2M: sin(k pi t / a)/sqrt(a)
*/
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

/* Symmetric min/max eigenvalue via Householder tridiagonal + Sturm bisection */
static void sym_eig_minmax(const double *A_in, int K, double *out_min, double *out_max) {
    double *B = malloc((size_t)K * K * sizeof(double));
    memcpy(B, A_in, (size_t)K * K * sizeof(double));
    double *v = malloc(K * sizeof(double));
    double *p = malloc(K * sizeof(double));
    double *d = malloc(K * sizeof(double));
    double *e = malloc(K * sizeof(double));
    for (int k = 0; k < K - 2; k++) {
        double *Bk = B + (size_t)k * K;
        double sigma = 0.0;
        for (int i = k + 1; i < K; i++) sigma += Bk[i] * Bk[i];
        if (sigma < 1e-30) { e[k] = 0.0; continue; }
        double alpha = sqrt(sigma);
        if (Bk[k + 1] > 0.0) alpha = -alpha;
        e[k] = alpha;
        double v1 = Bk[k + 1] - alpha;
        double v_norm2 = sigma - Bk[k + 1] * Bk[k + 1] + v1 * v1;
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
    /* Min eig */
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
    /* Max eig */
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

/* Compute exact ground state u0 of even block Q_ev (size Me = M+1) via reverse Cholesky + inverse power iteration */
static void compute_ground_state_even(const double *Q, int N, int M, double *u0_full) {
    int K = M + 1;
    double *A = malloc((size_t)K * K * sizeof(double));
    for (int i = 0; i < K; i++)
        for (int j = 0; j < K; j++)
            A[i * K + j] = Q[i * N + j];
    /* Add tiny shift 1e-14 if needed for Cholesky stability */
    double *L = calloc((size_t)K * K, sizeof(double));
    double shift = 1e-13;
    for (int retry = 0; retry < 5; retry++) {
        int ok = 1;
        for (int i = 0; i < K && ok; i++) {
            double sd = A[(K-1-i)*K + (K-1-i)] + shift;
            for (int j = 0; j < i; j++) {
                double s = A[(K-1-i)*K + (K-1-j)];
                for (int k = 0; k < j; k++) s -= L[i*K+k] * L[j*K+k];
                double lij = s / L[j*K+j];
                L[i*K+j] = lij;
                sd -= lij * lij;
            }
            if (!(sd > 0)) ok = 0;
            else L[i*K+i] = sqrt(sd);
        }
        if (ok) break;
        shift *= 100.0;
    }
    double *x = calloc(K, sizeof(double)), *y = calloc(K, sizeof(double));
    x[K-1] = 1.0;
    for (int it = 0; it < 25; it++) {
        for (int i = 0; i < K; i++) {
            double s = x[i];
            for (int k = 0; k < i; k++) s -= L[i*K+k] * y[k];
            y[i] = s / L[i*K+i];
        }
        for (int i = K-1; i >= 0; i--) {
            double s = y[i];
            for (int k = i+1; k < K; k++) s -= L[k*K+i] * x[k];
            x[i] = s / L[i*K+i];
        }
        double nrm = 0; for (int i = 0; i < K; i++) nrm += x[i]*x[i]; nrm = sqrt(nrm);
        for (int i = 0; i < K; i++) x[i] /= nrm;
    }
    memset(u0_full, 0, (size_t)N * sizeof(double));
    for (int i = 0; i < K; i++) u0_full[K - 1 - i] = x[i];
    free(A); free(L); free(x); free(y);
}

static double rayleigh(int N, const double *A, const double *u) {
    double s = 0.0;
    for (int i = 0; i < N; i++) {
        double row = 0.0;
        for (int j = 0; j < N; j++) row += A[i * N + j] * u[j];
        s += u[i] * row;
    }
    return s;
}

int main(void) {
    double cs[] = {14.0, 28.0, 36.0, 61.0};

    /* PART 1: Pointwise exact L^2[-a, a] algebraic checks */
    printf("=== PART 1: EXACT POINTWISE L^2[-a,a] IDENTITIES ===\n");
    for (int ci = 0; ci < 4; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a;
        int c_int = (int)floor(c);
        int Npts = 500;
        double h = two_a / Npts;
        #define F_TEST(x) (cos(1.7 * (x)) + 0.3 * sin(2.9 * (x)) + 0.5 * (x) * (x))

        /* Check 1a: For p=3,5,7: (I - z_p T_p^*) H_p (I - z_p T_p) f = (I - p^{-1} T_p^* T_p) f */
        double max_hp_err = 0.0, max_hp_alt_err = 0.0;
        int primes_test[] = {3, 5, 7, 11};
        for (int pi = 0; pi < 4; pi++) {
            int p = primes_test[pi];
            if (p > c_int) continue;
            double zp = chi4(p) / sqrt((double)p), lp = log((double)p);
            for (int j = 0; j < Npts; j++) {
                double t = -a + (j + 0.5) * h;
                /* Compute g(s) = (I - z_p T_p) f(s) and H_p g(s) */
                /* Wait: let's evaluate LHS: (I - z_p T_p^*) [ H_p [ (I - z_p T_p) f ] ](t) */
                /* Helper: eval_Hp_of_g(s) where g(u) = f(u) - zp * f(u - lp)*1_{u-lp>=-a} */
                double hp_g_t = 0.0, hp_g_tp = 0.0;
                for (int which = 0; which < 2; which++) {
                    double s = (which == 0) ? t : (t + lp);
                    if (s < -a || s > a) continue;
                    /* eval g(s) */
                    double val = F_TEST(s);
                    if (s - lp >= -a) val -= zp * F_TEST(s - lp);
                    /* sum_{k>=1, p^k <= c} zp^k (g(s - k*lp) + g(s + k*lp)) */
                    double pk = p;
                    double zpk = zp;
                    for (int k = 1; pk <= c_int; k++) {
                        double u1 = s - k * lp;
                        if (u1 >= -a && u1 <= a) {
                            double g1 = F_TEST(u1);
                            if (u1 - lp >= -a) g1 -= zp * F_TEST(u1 - lp);
                            val += zpk * g1;
                        }
                        double u2 = s + k * lp;
                        if (u2 >= -a && u2 <= a) {
                            double g2 = F_TEST(u2);
                            if (u2 - lp >= -a) g2 -= zp * F_TEST(u2 - lp);
                            val += zpk * g2;
                        }
                        pk *= p; zpk *= zp;
                    }
                    if (which == 0) hp_g_t = val; else hp_g_tp = val;
                }
                double lhs = hp_g_t - zp * hp_g_tp;
                /* RHS: (I - p^{-1} T_p^* T_p) f(t) = f(t) - (1/p) * f(t) * 1_{t + lp <= a} */
                double rhs = F_TEST(t) - ((t + lp <= a) ? (F_TEST(t) / (double)p) : 0.0);
                double err = fabs(lhs - rhs);
                if (err > max_hp_err) max_hp_err = err;
            }
        }

        /* Check 1b: Full Euler product identity:
           (B_c^*) (L_c + L_c^* - I) (B_c) f(t) = (B_c^* + B_c - B_c^* B_c) f(t) = (I - X_c^* X_c) f(t) */
        double max_lc_err = 0.0;
        for (int j = 0; j < Npts; j += 5) {
            double t = -a + (j + 0.5) * h;
            /* Eval X_c f(s) = - sum_{3<=n<=c, odd} mu(n)*chi4(n)/sqrt(n) f(s - log n) */
            /* LHS: B_c^* ( (L_c + L_c^* - I) (B_c f) )(t) */
            /* Note: L_c B_c f = f, and B_c^* L_c^* = I! So LHS = B_c^* f + (B_c f) - B_c^* (B_c f) !
               Let's evaluate BOTH sides directly from the series of L_c and B_c without simplifying! */
            double lhs = 0.0;
            for (int m = 1; m <= c_int; m += 2) {
                int mum = mobius(m);
                if (mum == 0) continue;
                double cm = mum * chi4(m) / sqrt((double)m);
                double s = t + log((double)m);
                if (s < -a || s > a) continue;
                /* Evaluate (L_c + L_c^* - I)(B_c f)(s) */
                double sum_mid = 0.0;
                for (int n = 1; n <= c_int; n += 2) {
                    double cn = chi4(n) / sqrt((double)n);
                    double ln = log((double)n);
                    /* L_c: u1 = s - ln */
                    double u1 = s - ln;
                    if (u1 >= -a && u1 <= a) {
                        double bf = 0.0;
                        for (int r = 1; r <= c_int; r += 2) {
                            int mur = mobius(r); if (mur == 0) continue;
                            double v = u1 - log((double)r);
                            if (v >= -a && v <= a) bf += (mur * chi4(r) / sqrt((double)r)) * F_TEST(v);
                        }
                        sum_mid += cn * bf;
                    }
                    /* L_c^* - I: n >= 3, u2 = s + ln */
                    if (n >= 3) {
                        double u2 = s + ln;
                        if (u2 >= -a && u2 <= a) {
                            double bf = 0.0;
                            for (int r = 1; r <= c_int; r += 2) {
                                int mur = mobius(r); if (mur == 0) continue;
                                double v = u2 - log((double)r);
                                if (v >= -a && v <= a) bf += (mur * chi4(r) / sqrt((double)r)) * F_TEST(v);
                            }
                            sum_mid += cn * bf;
                        }
                    }
                }
                lhs += cm * sum_mid;
            }
            /* RHS: f(t) - (X_c^* (X_c f))(t) */
            double xstar_x = 0.0;
            for (int m = 3; m <= c_int; m += 2) {
                int mum = mobius(m); if (mum == 0) continue;
                double cm = -mum * chi4(m) / sqrt((double)m);
                double s = t + log((double)m);
                if (s < -a || s > a) continue;
                double xf = 0.0;
                for (int r = 3; r <= c_int; r += 2) {
                    int mur = mobius(r); if (mur == 0) continue;
                    double v = s - log((double)r);
                    if (v >= -a && v <= a) xf += (-mur * chi4(r) / sqrt((double)r)) * F_TEST(v);
                }
                xstar_x += cm * xf;
            }
            double rhs = F_TEST(t) - xstar_x;
            double err = fabs(lhs - rhs);
            if (err > max_lc_err) max_lc_err = err;
        }
        printf("c=%4.1f: max |(I-zT^*)Hp(I-zT) - (I-p^-1 T^*T)| = %.3e,  max |B^*(L+L^*-I)B - (I-X^*X)| = %.3e\n",
               c, max_hp_err, max_lc_err);
    }

    /* PART 2: Spectral analysis in Fourier basis AND spatial grid */
    printf("\n=== PART 2: FOURIER BASIS SPECTRA & GROUND-STATE DECOMPOSITION ===\n");
    int M = 130;
    int N = 2 * M + 1;
    double *Qc = malloc((size_t)N * N * sizeof(double));
    double *Ac = malloc((size_t)N * N * sizeof(double));
    double *Pc = malloc((size_t)N * N * sizeof(double));
    double *LplusL = malloc((size_t)N * N * sizeof(double));
    double *Lsum_minus_I = malloc((size_t)N * N * sizeof(double));
    double *BplusB = malloc((size_t)N * N * sizeof(double));
    double *Bmat = malloc((size_t)N * N * sizeof(double));
    double *Xmat = malloc((size_t)N * N * sizeof(double));
    double *XstarX = malloc((size_t)N * N * sizeof(double));
    double *IminusXstarX = malloc((size_t)N * N * sizeof(double));
    double *Hp = malloc((size_t)N * N * sizeof(double));
    double *sum_logp_Hp = malloc((size_t)N * N * sizeof(double));
    double *u0 = malloc(N * sizeof(double));

    for (int ci = 0; ci < 4; ci++) {
        double c = cs[ci], a = 0.5 * log(c);
        int c_int = (int)floor(c);
        printf("\n--- c = %.1f (M = %d, N = %d) ---\n", c, M, N);

        build_Q_full(c, M, 1, Qc);
        build_Q_full(c, M, 0, Ac);
        for (int i = 0; i < N * N; i++) Pc[i] = Ac[i] - Qc[i];

        /* Check ground state u0 on EVEN block */
        compute_ground_state_even(Qc, N, M, u0);
        double q_u0 = rayleigh(N, Qc, u0);
        double a_u0 = rayleigh(N, Ac, u0);
        double p_u0 = rayleigh(N, Pc, u0);

        double sum_logp = 0.0;
        memset(sum_logp_Hp, 0, (size_t)N * N * sizeof(double));
        for (int p = 3; p <= c_int; p += 2) {
            if (!is_prime(p)) continue;
            sum_logp += log((double)p);
        }

        printf("  Even ground state u0: <Q_c u0,u0> = %.8f, <A_c u0,u0> = %.8f, <P_c u0,u0> = %.8f\n",
               q_u0, a_u0, p_u0);
        printf("  sum_{p<=c} log p = %.6f => <A_c + sum(log p)I, u0> = %.6f, <sum(log p)H_p, u0> = %.6f\n",
               sum_logp, a_u0 + sum_logp, p_u0 + sum_logp);

        /* Check individual prime operators H_p */
        double max_hp_recons_err = 0.0;
        for (int p = 3; p <= c_int; p += 2) {
            if (!is_prime(p)) continue;
            double lp = log((double)p), zp = chi4(p) / sqrt((double)p);
            memset(Hp, 0, (size_t)N * N * sizeof(double));
            for (int i = 0; i < N; i++) Hp[i * N + i] = 1.0;
            int pk = p;
            double zpk = zp;
            while (pk <= c_int) {
                for (int i = 0; i < N; i++) {
                    for (int j = 0; j < N; j++) {
                        double tnij = exact_Tn_elem(pk, a, M, i, j);
                        Hp[i * N + j] += zpk * tnij;
                        Hp[j * N + i] += zpk * tnij;
                    }
                }
                pk *= p;
                zpk *= zp;
            }
            for (int i = 0; i < N * N; i++) sum_logp_Hp[i] += lp * (Hp[i] - (i % (N + 1) == 0 ? 1.0 : 0.0));
            if (p <= 13 || p == c_int || p == 59) {
                double hp_min, hp_max;
                sym_eig_minmax(Hp, N, &hp_min, &hp_max);
                double hp_u0 = rayleigh(N, Hp, u0);
                double theory_lb = (1.0 - 1.0/sqrt((double)p)) / (1.0 + 1.0/sqrt((double)p));
                double theory_ub = (1.0 + 1.0/sqrt((double)p)) / (1.0 - 1.0/sqrt((double)p));
                printf("    p=%2d (chi=%+d): eig(H_p)=[%.5f, %.5f] (theory [%.5f, %.5f]), <H_p u0,u0>=%.6f\n",
                       p, chi4(p), hp_min, hp_max, theory_lb, theory_ub, hp_u0);
            }
        }
        for (int i = 0; i < N * N; i++) {
            double d = fabs(Pc[i] - sum_logp_Hp[i]);
            if (d > max_hp_recons_err) max_hp_recons_err = d;
        }
        printf("  max |P_c - sum (log p)(H_p - I)| (Fourier M=%d) = %.3e\n", M, max_hp_recons_err);

        /* Build L_c + L_c^*, L_c + L_c^* - I, B_c, X_c */
        memset(LplusL, 0, (size_t)N * N * sizeof(double));
        memset(Bmat, 0, (size_t)N * N * sizeof(double));
        memset(Xmat, 0, (size_t)N * N * sizeof(double));
        for (int n = 1; n <= c_int; n += 2) {
            double cl = chi4(n) / sqrt((double)n);
            int mu = mobius(n);
            double cb = mu * cl;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double tnij = exact_Tn_elem(n, a, M, i, j);
                    LplusL[i * N + j] += cl * tnij;
                    LplusL[j * N + i] += cl * tnij;
                    if (mu != 0) {
                        Bmat[i * N + j] += cb * tnij;
                        if (n >= 3) Xmat[i * N + j] -= cb * tnij;
                    }
                }
            }
        }
        for (int i = 0; i < N * N; i++) Lsum_minus_I[i] = LplusL[i];
        for (int i = 0; i < N; i++) Lsum_minus_I[i * N + i] -= 1.0;

        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                BplusB[i * N + j] = Bmat[i * N + j] + Bmat[j * N + i];

        /* Compute X^* X */
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                double s = 0.0;
                for (int k = 0; k < N; k++) s += Xmat[k * N + i] * Xmat[k * N + j];
                XstarX[i * N + j] = s;
                IminusXstarX[i * N + j] = ((i == j) ? 1.0 : 0.0) - s;
            }
        }

        double l_min, l_max, l1_min, l1_max, b_min, b_max, xx_min, xx_max;
        sym_eig_minmax(LplusL, N, &l_min, &l_max);
        sym_eig_minmax(Lsum_minus_I, N, &l1_min, &l1_max);
        sym_eig_minmax(BplusB, N, &b_min, &b_max);
        sym_eig_minmax(IminusXstarX, N, &xx_min, &xx_max);

        printf("  eig(L_c + L_c^*)     = [%.6f, %.6f]\n", l_min, l_max);
        printf("  eig(L_c + L_c^* - I) = [%.6f, %.6f]\n", l1_min, l1_max);
        printf("  eig(B_c + B_c^*)     = [%.6f, %.6f]\n", b_min, b_max);
        printf("  eig(I - X_c^* X_c)   = [%.6f, %.6f]  (||X_c||_op = %.6f)\n",
               xx_min, xx_max, sqrt(1.0 - xx_min));
        printf("  <L_c + L_c^* - I, u0> = %.6f,  <L_c + L_c^*, u0> = %.6f\n",
               rayleigh(N, Lsum_minus_I, u0), rayleigh(N, LplusL, u0));

        /* Check high-frequency tail [80..130] of L_c + L_c^* - I, L_c + L_c^*, and P_c */
        int K_tail = M - 80 + 1;
        double *T_L = malloc((size_t)K_tail * K_tail * sizeof(double));
        double *T_L1 = malloc((size_t)K_tail * K_tail * sizeof(double));
        double *T_Q = malloc((size_t)K_tail * K_tail * sizeof(double));
        for (int is_odd = 0; is_odd <= 1; is_odd++) {
            int off = is_odd ? (M + 80) : 80;
            for (int i = 0; i < K_tail; i++) {
                for (int j = 0; j < K_tail; j++) {
                    T_L[i * K_tail + j] = LplusL[(off + i) * N + (off + j)];
                    T_L1[i * K_tail + j] = Lsum_minus_I[(off + i) * N + (off + j)];
                    T_Q[i * K_tail + j] = Qc[(off + i) * N + (off + j)];
                }
            }
            double tl_min, tl_max, tl1_min, tl1_max, tq_min, tq_max;
            sym_eig_minmax(T_L, K_tail, &tl_min, &tl_max);
            sym_eig_minmax(T_L1, K_tail, &tl1_min, &tl1_max);
            sym_eig_minmax(T_Q, K_tail, &tq_min, &tq_max);
            printf("  Tail [80..%d] %-4s: eig(Q)=[%.4f,%.4f], eig(L+L^*)=[%.4f,%.4f], eig(L+L^*-I)=[%.4f,%.4f]\n",
                   M, is_odd ? "ODD" : "EVEN", tq_min, tq_max, tl_min, tl_max, tl1_min, tl1_max);
        }
        free(T_L); free(T_L1); free(T_Q);
    }

    free(Qc); free(Ac); free(Pc); free(LplusL); free(Lsum_minus_I);
    free(BplusB); free(Bmat); free(Xmat); free(XstarX); free(IminusXstarX);
    free(Hp); free(sum_logp_Hp); free(u0);
    return 0;
}

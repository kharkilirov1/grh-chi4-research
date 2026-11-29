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

static double exact_Mt_elem(double a, int M, int row, int col) {
    int is_odd_r = (row > M);
    int kr = (row == 0) ? 0 : (is_odd_r ? (row - M) : row);
    int is_odd_c = (col > M);
    int kc = (col == 0) ? 0 : (is_odd_c ? (col - M) : col);
    if (is_odd_r == is_odd_c) return 0.0;
    if (is_odd_c) { int tmp = kc; kc = kr; kr = tmp; }
    if (kc == 0) {
        double sgn = (kr & 1) ? -1.0 : 1.0;
        return +sqrt(2.0) * a * sgn / (kr * M_PI);
    } else {
        if (kr == kc) return -a / (2.0 * kr * M_PI);
        double sgn = ((kr - kc) & 1) ? -1.0 : 1.0;
        return -2.0 * a * sgn * kr / (M_PI * ((double)kr * kr - (double)kc * kc));
    }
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

/* Now test:
   1. Exact identity coupling L_c + L_c^* - I with M_t and B_c!
      Wait:
      What is B_c^* P_c B_c?
        B_c^* P_c B_c = B_c^* (-[M_t, B_c] B_c^{-1} - (B_c^*)^{-1} [B_c^*, M_t]) B_c
                      = - B_c^* [M_t, B_c] - [B_c^*, M_t] B_c
                      = B_c^* [B_c, M_t] + [B_c^*, M_t]^* ... wait: [B_c^*, M_t] = - [M_t, B_c]^*!
                      Wait: (-[M_t, B])^* = -(B^* M_t - M_t B^*) = M_t B^* - B^* M_t = -[B^*, M_t]!
                      So:
                      B_c^* P_c B_c = - B_c^* [M_t, B_c] - [M_t, B_c]^* B_c
                                    = [M_t, B_c^* B_c] ... NO!
                                    Wait:
                                    M_t B_c^* B_c - B_c^* M_t B_c = [M_t, B_c^*] B_c!
                                    Wait: -[M_t, B_c]^* = M_t B_c^* - B_c^* M_t = [M_t, B_c^*]!
                                    SO:
                                    - B_c^* [M_t, B_c] - [M_t, B_c]^* B_c
                                    = - B_c^* (M_t B_c - B_c M_t) + (M_t B_c^* - B_c^* M_t) B_c
                                    = -2 B_c^* M_t B_c + B_c^* B_c M_t + M_t B_c^* B_c !!
                                    WAIT A SECOND! CHECK THAT!
                                    Let's expand:
                                    (M_t B_c^* B_c + B_c^* B_c M_t) - 2 B_c^* M_t B_c
                                    = M_t B_c^* B_c - B_c^* M_t B_c + B_c^* B_c M_t - B_c^* M_t B_c
                                    = [M_t, B_c^*] B_c - B_c^* [M_t, B_c] !!
                                    HOLD EVERYTHING!!
                                    IS B_c^* P_c B_c = M_t (B_c^* B_c) + (B_c^* B_c) M_t - 2 B_c^* M_t B_c ?!
      AND similarly, what is L_c^* P_c L_c (or L_c P_c L_c^*?! Wait: P_c^+ = [B_c, M_t] B_c^{-1} = B_c [M_t, B_c^{-1}] = B_c [M_t, L_c])?!
      Let's check L_c^* P_c L_c vs B_c^* P_c B_c!
      Wait: P_c^+ = B_c [M_t, L_c] = [B_c, M_t] L_c.
      So L_c P_c L_c^* = ... no, L_c^* P_c^+ L_c doesn't cancel B_c, BUT:
      B_c^{-1} P_c (B_c^*)^{-1} = L_c P_c L_c^* !
      Expand L_c P_c L_c^*:
      L_c P_c^+ L_c^* = L_c (B_c [M_t, L_c]) L_c^* = [M_t, L_c] L_c^* = (M_t L_c - L_c M_t) L_c^*.
      And L_c (P_c^+)^* L_c^* = L_c [L_c^*, M_t] B_c^* L_c^* = L_c [L_c^*, M_t] = L_c (L_c^* M_t - M_t L_c^*).
      SUM THEM:
        L_c P_c L_c^* = M_t (L_c L_c^*) + (L_c L_c^*) M_t - 2 L_c M_t L_c^* !!
      OMG!! BOTH ARE EXACTLY THE SAME DOUBLE-COMMUTATOR / SYMMETRIC ANTICOMMUTATOR STRUCTURE:
        B_c^* P_c B_c = {M_t, B_c^* B_c} - 2 B_c^* M_t B_c !!
        L_c P_c L_c^* = {M_t, L_c L_c^*} - 2 L_c M_t L_c^* !!

   2. WAIT A SECOND!
      What about the MULTIVARIABLE version over primes p <= c?!
      Wait: B_c = prod_{p<=c} (I - z_p T_p), where all (I - z_p T_p) COMMUTE with each other (since T_p T_q = T_q T_p)!
      And L_c = prod_{p<=c} (I - z_p T_p)^{-1}.
      What happens when we apply M_t to the product, OR substitute H_p?!
      Look at:
        P_c = sum_{p<=c} (log p) (H_p - I),
      where each
        H_p = (I - z_p T_p^*)^{-1} (I - p^{-1} T_p^* T_p) (I - z_p T_p)^{-1} > 0 !
      And what if we conjugate Q_c by B_c (or L_c), OR test whether:
        (a) B_c^* Q_c B_c = B_c^* A_c B_c - {M_t, B_c^* B_c} + 2 B_c^* M_t B_c
        (b) L_c Q_c L_c^* = L_c A_c L_c^* - {M_t, L_c L_c^*} + 2 L_c M_t L_c^*
      WAIT A SECOND: Look at the sign in (a) and (b)!
      Check the sign of B_c^* P_c B_c carefully:
      Earlier we proved P_c^+ = -[M_t, B_c] B_c^{-1}.
      Multiply on left by B_c^* and right by B_c:
        B_c^* P_c^+ B_c = - B_c^* [M_t, B_c] = - B_c^* M_t B_c + B_c^* B_c M_t.
      Take adjoint:
        B_c^* (P_c^+)^* B_c = - [M_t, B_c]^* B_c = M_t B_c^* B_c - B_c^* M_t B_c.
      Sum them:
        B_c^* P_c B_c = M_t (B_c^* B_c) + (B_c^* B_c) M_t - 2 B_c^* M_t B_c.
      Therefore:
        B_c^* Q_c B_c = B_c^* A_c B_c - B_c^* P_c B_c
                      = B_c^* (A_c + 2 M_t) B_c - M_t (B_c^* B_c) - (B_c^* B_c) M_t !!
      AND for L_c:
        L_c Q_c L_c^* = L_c (A_c + 2 M_t) L_c^* - M_t (L_c L_c^*) - (L_c L_c^*) M_t !!
      AND notice: since B_c (s I) B_c^* = s B_c B_c^*, we can shift M_t -> M_t + s I (for ANY real s)!
      For s = a: M_t + a I >= 0 on L^2[-a, a]!!
      Wait: what if s = -a? Then M_t - a I <= 0!
      Wait: in L_c Q_c L_c^*:
        L_c Q_c L_c^* = L_c (A_c + 2 (M_t + s I)) L_c^* - {M_t + s I, L_c L_c^*}!
      Wait: what is {M_t, G} vs 2 L_c M_t L_c^*?!

      Let's ALSO test:
      What if we apply (B_c^* + B_c - B_c^* B_c) = I - X_c^* X_c, OR
      what is the EXACT relation between L_c + L_c^* - I and Q_c / P_c / A_c?
      Let's check ALL of these numerically in C on L^2[-a, a]!
*/
int main(void) {
    double cs[] = {14.0, 28.0, 36.0, 61.0};

    /* Check exact pointwise identity for B^* P_c B = {M_t, B^* B} - 2 B^* M_t B */
    printf("=== CHECKING EXACT IDENTITIES ON L^2[-a, a] ===\n");
    for (int ci = 0; ci < 4; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a;
        int c_int = (int)floor(c);
        int Npts = 200;
        double h = two_a / Npts;
        #define F_TEST(x) (cos(1.7 * (x)) + 0.3 * sin(2.9 * (x)) + 0.5 * (x) * (x))

        double max_err_bpb = 0.0, max_err_lpl = 0.0;
        for (int j = 0; j < Npts; j += 4) {
            double t = -a + (j + 0.5) * h;

            /* 1. Verify B^* P_c B f(t) = M_t (B^* B f)(t) + B^* B (M_t f)(t) - 2 B^* M_t B f(t) */
            double mt_bb_f = 0.0, bb_mt_f = 0.0, two_b_mt_b_f = 0.0, b_p_b_f = 0.0;
            for (int n = 1; n <= c_int; n += 2) {
                int mun = mobius(n); if (mun == 0) continue;
                double cn = mun * chi4(n) / sqrt((double)n);
                double s = t + log((double)n);
                if (s < -a || s > a) continue;
                double bf = 0.0, bmtf = 0.0;
                for (int m = 1; m <= c_int; m += 2) {
                    int mum = mobius(m); if (mum == 0) continue;
                    double cm = mum * chi4(m) / sqrt((double)m);
                    double v = s - log((double)m);
                    if (v >= -a && v <= a) {
                        bf += cm * F_TEST(v);
                        bmtf += cm * v * F_TEST(v);
                    }
                }
                mt_bb_f += t * cn * bf;
                bb_mt_f += cn * bmtf;
                two_b_mt_b_f += 2.0 * cn * s * bf;

                /* P_c (B f)(s) */
                double pbf = 0.0;
                for (int k = 3; k <= c_int; k += 2) {
                    double lam = von_mangoldt(k); if (lam == 0.0) continue;
                    double wk = lam * chi4(k) / sqrt((double)k), lk = log((double)k);
                    double u1 = s - lk;
                    if (u1 >= -a && u1 <= a) {
                        double bf1 = 0.0;
                        for (int m = 1; m <= c_int; m += 2) {
                            int mum = mobius(m); if (mum == 0) continue;
                            double v = u1 - log((double)m);
                            if (v >= -a && v <= a) bf1 += (mum * chi4(m) / sqrt((double)m)) * F_TEST(v);
                        }
                        pbf += wk * bf1;
                    }
                    double u2 = s + lk;
                    if (u2 >= -a && u2 <= a) {
                        double bf2 = 0.0;
                        for (int m = 1; m <= c_int; m += 2) {
                            int mum = mobius(m); if (mum == 0) continue;
                            double v = u2 - log((double)m);
                            if (v >= -a && v <= a) bf2 += (mum * chi4(m) / sqrt((double)m)) * F_TEST(v);
                        }
                        pbf += wk * bf2;
                    }
                }
                b_p_b_f += cn * pbf;
            }
            double rhs = mt_bb_f + bb_mt_f - two_b_mt_b_f;
            double e1 = fabs(b_p_b_f - rhs);
            if (e1 > max_err_bpb) max_err_bpb = e1;

            /* 2. Verify L_c P_c L_c^* f(t) = M_t (L_c L_c^* f)(t) + L_c L_c^* (M_t f)(t) - 2 L_c M_t L_c^* f(t) */
            double mt_ll_f = 0.0, ll_mt_f = 0.0, two_l_mt_l_f = 0.0, l_p_l_f = 0.0;
            for (int n = 1; n <= c_int; n += 2) {
                double cn = chi4(n) / sqrt((double)n);
                double s = t - log((double)n);
                if (s < -a || s > a) continue;
                double lf = 0.0, lmtf = 0.0;
                for (int m = 1; m <= c_int; m += 2) {
                    double cm = chi4(m) / sqrt((double)m);
                    double v = s + log((double)m);
                    if (v >= -a && v <= a) {
                        lf += cm * F_TEST(v);
                        lmtf += cm * v * F_TEST(v);
                    }
                }
                mt_ll_f += t * cn * lf;
                ll_mt_f += cn * lmtf;
                two_l_mt_l_f += 2.0 * cn * s * lf;

                double plf = 0.0;
                for (int k = 3; k <= c_int; k += 2) {
                    double lam = von_mangoldt(k); if (lam == 0.0) continue;
                    double wk = lam * chi4(k) / sqrt((double)k), lk = log((double)k);
                    double u1 = s - lk;
                    if (u1 >= -a && u1 <= a) {
                        double lf1 = 0.0;
                        for (int m = 1; m <= c_int; m += 2) {
                            double v = u1 + log((double)m);
                            if (v >= -a && v <= a) lf1 += (chi4(m) / sqrt((double)m)) * F_TEST(v);
                        }
                        plf += wk * lf1;
                    }
                    double u2 = s + lk;
                    if (u2 >= -a && u2 <= a) {
                        double lf2 = 0.0;
                        for (int m = 1; m <= c_int; m += 2) {
                            double v = u2 + log((double)m);
                            if (v >= -a && v <= a) lf2 += (chi4(m) / sqrt((double)m)) * F_TEST(v);
                        }
                        plf += wk * lf2;
                    }
                }
                l_p_l_f += cn * plf;
            }
            double rhs2 = mt_ll_f + ll_mt_f - two_l_mt_l_f;
            double e2 = fabs(l_p_l_f - rhs2);
            if (e2 > max_err_lpl) max_err_lpl = e2;
        }
        printf("c=%4.1f: |B^* P_c B - ({M_t,B^*B} - 2 B^* M_t B)| = %.3e, |L P_c L^* - ({M_t,LL^*} - 2 L M_t L^*)| = %.3e\n",
               c, max_err_bpb, max_err_lpl);
    }

    /* Check Fourier spectra of B^*(A_c + 2 M_t)B and -{M_t, B^*B} and L(A_c + 2 M_t)L^* and -{M_t, L L^*} */
    printf("\n=== CHECKING B^*(A_c+2M_t)B vs {M_t, B^*B}, AND L(A_c+2M_t)L^* vs {M_t, LL^*} ===\n");
    int M = 100, N = 2 * M + 1;
    double *Ac = malloc((size_t)N * N * sizeof(double));
    double *Qc = malloc((size_t)N * N * sizeof(double));
    double *Mt = malloc((size_t)N * N * sizeof(double));
    double *B = malloc((size_t)N * N * sizeof(double));
    double *BT = malloc((size_t)N * N * sizeof(double));
    double *L = malloc((size_t)N * N * sizeof(double));
    double *LT = malloc((size_t)N * N * sizeof(double));
    double *tmp1 = malloc((size_t)N * N * sizeof(double));
    double *tmp2 = malloc((size_t)N * N * sizeof(double));
    double *tmp3 = malloc((size_t)N * N * sizeof(double));
    double *sub = malloc((size_t)N * N * sizeof(double));

    for (int ci = 0; ci < 4; ci++) {
        double c = cs[ci], a = 0.5 * log(c);
        int c_int = (int)floor(c);
        build_Q_full(c, M, 1, Qc);
        build_Q_full(c, M, 0, Ac);
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                Mt[i * N + j] = exact_Mt_elem(a, M, i, j);
        memset(B, 0, (size_t)N * N * sizeof(double));
        memset(L, 0, (size_t)N * N * sizeof(double));
        for (int n = 1; n <= c_int; n += 2) {
            double cl = chi4(n) / sqrt((double)n);
            int mu = mobius(n);
            double cb = mu * cl;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double t = exact_Tn_elem(n, a, M, i, j);
                    L[i * N + j] += cl * t;
                    if (mu != 0) B[i * N + j] += cb * t;
                }
            }
        }
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                BT[i * N + j] = B[j * N + i];
                LT[i * N + j] = L[j * N + i];
            }

        printf("\n--- c = %.1f ---\n", c);
        double lo, hi;
        for (int i = 0; i < N * N; i++) tmp1[i] = Ac[i] + 2.0 * Mt[i];
        sym_eig_minmax(tmp1, N, &lo, &hi);
        printf("  eig(A_c + 2 M_t)       = [%.5f, %.5f]\n", lo, hi);

        matmul(N, BT, tmp1, tmp2); matmul(N, tmp2, B, tmp3);
        sym_eig_minmax(tmp3, N, &lo, &hi);
        printf("  eig(B^*(A_c+2M_t)B)    = [%.5f, %.5f]\n", lo, hi);

        matmul(N, BT, B, tmp2); /* B^* B */
        matmul(N, Mt, tmp2, tmp3);
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) sub[i*N+j] = -(tmp3[i*N+j] + tmp3[j*N+i]);
        sym_eig_minmax(sub, N, &lo, &hi);
        printf("  eig(-{M_t, B^* B})     = [%.5f, %.5f]\n", lo, hi);

        matmul(N, L, tmp1, tmp2); matmul(N, tmp2, LT, tmp3);
        sym_eig_minmax(tmp3, N, &lo, &hi);
        printf("  eig(L (A_c+2M_t) L^*)  = [%.5f, %.5f]\n", lo, hi);

        matmul(N, L, LT, tmp2); /* L L^* */
        matmul(N, Mt, tmp2, tmp3);
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) sub[i*N+j] = -(tmp3[i*N+j] + tmp3[j*N+i]);
        sym_eig_minmax(sub, N, &lo, &hi);
        printf("  eig(-{M_t, L L^*})     = [%.5f, %.5f]\n", lo, hi);

        /* Also check high-frequency block [60..100] (even + odd) */
        int K0 = 60, K1 = 100, len = K1 - K0 + 1, Ksub = 2 * len;
        int *idx = malloc(Ksub * sizeof(int));
        for (int k = 0; k < len; k++) { idx[k] = K0 + k; idx[len + k] = M + K0 + k; }
        double *subk = malloc((size_t)Ksub * Ksub * sizeof(double));

        matmul(N, L, tmp1, tmp2); matmul(N, tmp2, LT, tmp3);
        for (int i=0;i<Ksub;i++) for (int j=0;j<Ksub;j++) subk[i*Ksub+j]=tmp3[idx[i]*N+idx[j]];
        sym_eig_minmax(subk, Ksub, &lo, &hi);
        printf("  Tail [60..100] L(A+2M)L^* = [%.5f, %.5f]\n", lo, hi);

        matmul(N, L, LT, tmp2);
        matmul(N, Mt, tmp2, tmp3);
        for (int i=0;i<Ksub;i++) for (int j=0;j<Ksub;j++) subk[i*Ksub+j]=-(tmp3[idx[i]*N+idx[j]] + tmp3[idx[j]*N+idx[i]]);
        sym_eig_minmax(subk, Ksub, &lo, &hi);
        printf("  Tail [60..100] -{M, LL^*}  = [%.5f, %.5f]\n", lo, hi);

        matmul(N, L, Qc, tmp2); matmul(N, tmp2, LT, tmp3);
        for (int i=0;i<Ksub;i++) for (int j=0;j<Ksub;j++) subk[i*Ksub+j]=tmp3[idx[i]*N+idx[j]];
        sym_eig_minmax(subk, Ksub, &lo, &hi);
        printf("  Tail [60..100] L Q L^*     = [%.5f, %.5f]\n", lo, hi);

        free(idx); free(subk);
    }

    free(Ac); free(Qc); free(Mt); free(B); free(BT); free(L); free(LT);
    free(tmp1); free(tmp2); free(tmp3); free(sub);
    return 0;
}

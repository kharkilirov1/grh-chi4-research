#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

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

static void c_psi01(double x, double y, double *re0, double *im0, double *re1, double *im1) {
    static const double B2k[] = {
        1.0/6.0, -1.0/30.0, 1.0/42.0, -1.0/30.0, 5.0/66.0, -691.0/2730.0, 7.0/6.0
    };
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

/* Let's check exact Fourier basis (M=120) vs spatial grid norms:
   Notice in sos_op_norms.c:
   c=14: ||B||=1.80, ||B^-1||=1.91, ||[Mt,B]||=2.05, ||P_c||=2.21
   c=28: ||B||=2.15, ||B^-1||=2.31, ||[Mt,B]||=3.28, ||P_c||=3.12
   c=61: ||B||=2.51, ||B^-1||=2.71, ||[Mt,B]||=4.96, ||P_c||=4.17
   WAIT A SECOND!
   Why was ||B||=2.51 and ||B^{-1}||=2.71 on L^2[-a, a], whereas in sos_symbol_identity.c:
   |B(xi)| reached 4.46 and |B^{-1}(xi)| reached 4.98 on R?!
   BECAUSE on [-a, a], the overlap damping (1 - log n/(2a)) damps the higher shifts in B and B^{-1} just like in P_c!
   Wait: let's check BOTH ||B^* B|| and ||B^{-1} (B^{-1})^*|| in the Fourier basis M=200 (earlier M=100 gave ||B^T B||=6.61 => ||B||=2.57 at c=61; 2.57^2 = 6.61!).

   NOW LET'S CHECK THE CRITICAL QUESTION:
   Can we get an EXACT or APPROXIMATE SOS / positive factorization of (M * I - P_c) OR (Q_c) on L^2[-a, a]?!
   Wait: let's test BOTH:
   1. For (M * I - P_c) on L^2[-a, a] (where M = 4.67 at c=61, much smaller than triangle inequality 6.33 or 18.39!):
      On L^2(R), the symbol of P_c is NOT bounded by 4.67 (it hits 8.77!), ONLY the overlap-damped symbol
        P_damp(xi) = 2 sum_{k<=c} W_k (1 - y_k/(2a)) cos(xi y_k)
      is bounded by ~4.66!
      Wait: why does ||P_c||_{L^2[-a, a]} equal ~4.4-4.66 at c=61 instead of 8.77?
      Let's check on [-a, a] using exact Fourier modes M=200: what is ||P_c||_{L^2[-a, a]}?
   2. AND MORE IMPORTANTLY:
      What about the EXACT identity:
        Q_c = A_c - (B M_t B^{-1} - M_t) - ((B^*)^{-1} M_t B^* - M_t)
      Can we combine A_c and M_t or B in ANY way so that:
      - either Q_c = R^* R + E (approx SOS) or
      - B^* Q_c B = ... or
      - (I + K)^* Q_c (I + K) or resolvent (A_c + s I)^{-1/2} Q_c (A_c + s I)^{-1/2}
      reveals cancellation between A_c and P_c WITHOUT triangle inequality over primes?

   Let's check! Look at:
     R_alpha := (A_c + s I)^{-1/2} P_c (A_c + s I)^{-1/2}
   and
     W := B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
   and
     W_inv := B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^* !

   Wait: what if we compute the EXACT spectrum of:
   1) (M_0 I - P_c) where M_0 = ||P_c||_2 (can P_c be bounded via Fejer-Riesz / trigonometric SOS of P_damp(xi)?!)
   2) Can B^* Q_c B or B^{-1} Q_c (B^{-1})^* or (I + alpha [M_t, B] ...) give a SMALLER norm or POSITIVE operator?
   Let's test on the exact Fourier basis M=140 at c=14, 28, 61:
   - What is ||P_c||_2 on the whole space [0..140] vs tail [60..140]?
   - What is the norm of B^* Q_c B - B^* (M I) B?
   - What if we check the EXACT commutator [M_t, A_c] and [M_t, Q_c]?!
   WAIT A SECOND!
   We didn't check [M_t, A_c] and [M_t, Q_c] yet!
   Wait: Q_c = A_c + 2 M_t - B M_t B^{-1} - (B^*)^{-1} M_t B^* !
   Let's also check: what is B^* (A_c + s I) B + B^* [M_t, B] + [M_t, B]^* B as an SOS?
   Remember:
     B^* (A_c + s I) B + B^* D_B + D_B^* B
     = (B + (A_c + s I)^{-1} D_B)^* (A_c + s I) (B + (A_c + s I)^{-1} D_B) - D_B^* (A_c + s I)^{-1} D_B !
   Let's compute the eigenvalues of BOTH terms at c=14, 28, 61!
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
        S[m] = am + sm_P; D[m] = diag_arch - diag_P;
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
    double cs[] = {14.0, 28.0, 61.0};
    int M = 140, N = 2 * M + 1;
    double *Qc = malloc((size_t)N * N * sizeof(double));
    double *Ac = malloc((size_t)N * N * sizeof(double));
    double *Pc = malloc((size_t)N * N * sizeof(double));
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        build_Q_full(c, M, 1, Qc);
        build_Q_full(c, M, 0, Ac);
        for (int i = 0; i < N * N; i++) Pc[i] = Ac[i] - Qc[i];
        printf("c=%.1f (Fourier M=%d): P_c eig in [%.4f, %.4f], A_c eig in [%.4f, %.4f]\n",
               c, M, min_eig_symmetric(Pc, N), max_eig_symmetric(Pc, N),
               min_eig_symmetric(Ac, N), max_eig_symmetric(Ac, N));
    }
    free(Qc); free(Ac); free(Pc);
    return 0;
}

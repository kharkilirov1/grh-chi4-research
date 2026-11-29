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
    /* Let's check TWO MORE things:
       1. Does the H_p decomposition give ANY tighter upper bound on ||P_c|| (or P_c <= M_0 I) than triangle inequality?
          Wait: P_c = sum_{p<=c} (log p)(H_p - I).
          Since ||H_p - I||_op <= (1 - 1/sqrt(p))^{-1} - 1? No:
          H_p - I = sum_{k>=1} z_p^k (T_p^k + (T_p^*)^k), and H_p in [(1-p^-1/2)/(1+p^-1/2), (1+p^-1/2)/(1-p^-1/2)].
          WAIT: Look at the upper bound on H_p - I:
          (1+r)/(1-r) - 1 = 2r/(1-r), whereas the triangle inequality gives sum_{k>=1} 2 r^k = 2r/(1-r)!!
          Wait: what about the LOWER bound on H_p - I (i.e. UPPER bound on -P_c, or wait: in Q_c = A_c - P_c, we need an UPPER bound on P_c, i.e. P_c <= M_0 I, OR we need A_c >= P_c)?!
          Wait: on H_p - I:
          UPPER bound: H_p - I <= (2r/(1-r)) I (same as triangle inequality when r=p^{-1/2}!).
          LOWER bound: H_p - I >= -(2r/(1+r)) I  (sharper than -2r/(1-r) by (1-r)/(1+r)!).
          Wait: for P_c = sum (log p)(H_p - I), summing the upper bounds (2r/(1-r)) gives the SAME as triangle inequality!
          Wait: what if we keep ONLY small primes or check the EXACT upper bound of P_c vs A_c?!

       2. WAIT A SECOND!
          Look at the MULTIVARIABLE version of the Caratheodory-Toeplitz identity over ALL primes p <= c!
          Can we telescope or sum H_p, OR look at:
          Wait: WHY did we get:
            L_c + L_c^* - I = (B_c^*)^{-1} (I - X_c^* X_c) B_c^{-1}  where B_c = I - X_c?
          Why did (I - X_c^* X_c) have negative eigenvalues (-3.10 at c=61)? Because ||X_c||_op = 2.03 > 1!
          WHEREAS:
            L_c + L_c^* WAS STRICTLY POSITIVE DEFINITE AT EVERY c = 14, 28, 36, 61!!
            Check the numbers we just printed!!
            c=14: eig(L_c + L_c^*) = [0.735113, 3.489289] > 0!
            c=28: eig(L_c + L_c^*) = [0.439731, 4.133328] > 0!
            c=36: eig(L_c + L_c^*) = [0.305965, 4.363205] > 0!
            c=61: eig(L_c + L_c^*) = [0.116983, 4.758859] > 0!
            AND eig(B_c + B_c^*) WAS ALSO STRICTLY POSITIVE DEFINITE AT EVERY c!!
            c=14: eig(B_c + B_c^*) = [0.676513, 3.336446] > 0!
            c=28: eig(B_c + B_c^*) = [0.367421, 3.906603] > 0!
            c=36: eig(B_c + B_c^*) = [0.252948, 4.058961] > 0!
            c=61: eig(B_c + B_c^*) = [0.101093, 4.452729] > 0!
          WAIT A SECOND!! WHY is B_c + B_c^* > 0 AND L_c + L_c^* > 0?!
          Because B_c^* (L_c + L_c^*) B_c = B_c + B_c^* !! (Check: B_c^* L_c B_c = B_c^*, and B_c^* L_c^* B_c = B_c!)
          SO L_c + L_c^* > 0  <==>  B_c + B_c^* > 0 !!
          Wait: WHY is Re B_c = (B_c + B_c^*)/2 > 0 on L^2[-a, a], even though Re B_c(1/2 + i xi) in R can go negative? Wait: CAN Re B_c(1/2 + i xi) go negative?!
          LET'S CHECK! On R, what is min_xi Re(B_c(1/2 + i xi)) and min_xi Re(L_c(1/2 + i xi))?!
          And what about the DERIVATIVE / M_t-coupled version of (B_c + B_c^*) > 0?!
    */
    double cs[] = {14.0, 28.0, 36.0, 61.0};
    int M = 100, N = 2 * M + 1;
    double *Ac = malloc((size_t)N * N * sizeof(double));
    double *Qc = malloc((size_t)N * N * sizeof(double));
    double *Pc = malloc((size_t)N * N * sizeof(double));

    for (int ci = 0; ci < 4; ci++) {
        double c = cs[ci];
        int c_int = (int)floor(c);
        printf("=== c = %.1f ===\n", c);

        /* Check symbol Re L_c(1/2 + i xi) and Re B_c(1/2 + i xi) for xi in [0, 500] */
        double min_reL = 1e30, min_reB = 1e30, min_reL_xi = 0, min_reB_xi = 0;
        for (int k = 0; k <= 50000; k++) {
            double xi = k * 0.01;
            double complex Lval = 0.0, Bval = 0.0;
            for (int n = 1; n <= c_int; n += 2) {
                double ch = chi4(n) / sqrt((double)n);
                double complex p = cexp(-I * xi * log((double)n));
                Lval += ch * p;
                int mu = mobius(n);
                if (mu != 0) Bval += mu * ch * p;
            }
            if (creal(Lval) < min_reL) { min_reL = creal(Lval); min_reL_xi = xi; }
            if (creal(Bval) < min_reB) { min_reB = creal(Bval); min_reB_xi = xi; }
        }
        printf("  Symbol on R: min Re(L_c) = %.5f (at xi=%.2f), min Re(B_c) = %.5f (at xi=%.2f)\n",
               min_reL, min_reL_xi, min_reB, min_reB_xi);

        /* Check sum_{p<=c} (log p) * upper_bound(H_p - I) vs ||P_c|| */
        double sum_ub_Hp = 0.0, sum_lb_Hp = 0.0, sum_tri = 0.0;
        for (int p = 3; p <= c_int; p += 2) {
            if (!is_prime(p)) continue;
            double lp = log((double)p), r = 1.0 / sqrt((double)p);
            sum_ub_Hp += lp * (2.0 * r / (1.0 - r));
            sum_lb_Hp += lp * (-2.0 * r / (1.0 + r));
            int pk = p;
            double rk = r;
            while (pk <= c_int) {
                sum_tri += 2.0 * lp * rk;
                pk *= p; rk *= r;
            }
        }
        build_Q_full(c, M, 1, Qc);
        build_Q_full(c, M, 0, Ac);
        for (int i = 0; i < N * N; i++) Pc[i] = Ac[i] - Qc[i];
        double pmin, pmax;
        sym_eig_minmax(Pc, N, &pmin, &pmax);
        printf("  eig(P_c) = [%.4f, %.4f] vs H_p bounds [%.4f, %.4f] (tri=%.4f)\n",
               pmin, pmax, sum_lb_Hp, sum_ub_Hp, sum_tri);
    }

    free(Ac); free(Qc); free(Pc);
    return 0;
}

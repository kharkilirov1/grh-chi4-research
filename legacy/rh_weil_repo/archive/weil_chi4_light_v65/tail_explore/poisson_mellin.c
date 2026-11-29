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

static double complex c_gamma(double complex z) {
    double complex mult = 1.0;
    while (creal(z) < 12.0) {
        mult *= z;
        z += 1.0;
    }
    /* Stirling */
    double complex invz = 1.0 / z;
    double complex invz2 = invz * invz;
    double complex logG = (z - 0.5) * clog(z) - z + 0.5 * log(2.0 * M_PI);
    double complex pow_inv = invz;
    for (int k = 1; k <= 7; k++) {
        logG += (B2k[k - 1] / (2.0 * k * (2.0 * k - 1.0))) * pow_inv;
        pow_inv *= invz2;
    }
    return cexp(logG) / mult;
}

static double complex theta_sym(double xi) {
    double complex z1 = 0.75 + 0.5 * I * xi;
    double complex z2 = 0.75 - 0.5 * I * xi;
    double complex g1 = c_gamma(z1);
    double complex g2 = c_gamma(z2);
    return cexp(I * xi * log(4.0 / M_PI)) * (g1 / g2);
}

static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }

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

static void compute_ground_state_even(const double *Q, int N, int M, double *u0_full) {
    int K = M + 1;
    double *A = malloc((size_t)K * K * sizeof(double));
    for (int i = 0; i < K; i++)
        for (int j = 0; j < K; j++)
            A[i * K + j] = Q[i * N + j];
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
    for (int it = 0; it < 30; it++) {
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

static void matvec(int N, const double *A, const double *x, double *y) {
    for (int i = 0; i < N; i++) {
        double s = 0.0;
        for (int j = 0; j < N; j++) s += A[i * N + j] * x[j];
        y[i] = s;
    }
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

/* Compute operator K_sin (restricted to [-a, a]) in the Fourier basis on [-a, a] by Gauss quadrature
   or numerical quadrature of:
   (K_sin f)(t) = int_{-a}^a e^{(s-t)/2} sin((pi/2) e^{s-t}) f(s) ds
   Wait: check K_sin on [-a, a]: for s - t up to 2a = log c, e^{s-t} <= c, so frequency is at most pi*c/2.
   With c <= 61, pi*61/2 ~ 96, so on [-a, a] of length log(61) ~ 4.11, total oscillation is ~ 96/2pi ~ 15 cycles.
   2000 midpoint quadrature points is super accurate for M <= 80! */
static void build_Ksin_restricted(double a, int M, double *Kmat) {
    int N = 2 * M + 1;
    memset(Kmat, 0, (size_t)N * N * sizeof(double));
    int Nq = 1200;
    double h = (2.0 * a) / Nq;
    double *tgrid = malloc(Nq * sizeof(double));
    double *Phi = malloc((size_t)Nq * N * sizeof(double)); /* Phi[q * N + j] = basis_j(t_q) * sqrt(h) */
    double sqh = sqrt(h);
    double inv_sq2a = -1.0 / sqrt(2.0 * a) * sqh;
    double inv_sqa = 1.0 / sqrt(a) * sqh;
    for (int q = 0; q < Nq; q++) {
        double t = -a + (q + 0.5) * h;
        tgrid[q] = t;
        Phi[q * N + 0] = inv_sq2a;
        for (int k = 1; k <= M; k++) {
            double wk = k * M_PI / a;
            Phi[q * N + k] = inv_sqa * cos(wk * t);
            Phi[q * N + M + k] = inv_sqa * sin(wk * t);
        }
    }
    /* Kernel K[q_t, q_s] = h * exp((s - t)/2) * sin(0.5 * M_PI * exp(s - t)) */
    double *tmp = malloc((size_t)Nq * N * sizeof(double));
    for (int qt = 0; qt < Nq; qt++) {
        double t = tgrid[qt];
        for (int j = 0; j < N; j++) tmp[qt * N + j] = 0.0;
        for (int qs = 0; qs < Nq; qs++) {
            double d = tgrid[qs] - t;
            double ed = exp(d);
            double ker = h * exp(0.5 * d) * sin(0.5 * M_PI * ed);
            for (int j = 0; j < N; j++) tmp[qt * N + j] += ker * Phi[qs * N + j];
        }
    }
    /* Kmat = Phi^T * tmp */
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double s = 0.0;
            for (int qt = 0; qt < Nq; qt++) s += Phi[qt * N + i] * tmp[qt * N + j];
            Kmat[i * N + j] = s;
        }
    }
    free(tgrid); free(Phi); free(tmp);
}

/* Also evaluate spatial L^2[-a, a] vectors on a fine grid for exact residual/remainder inspection */
static void spatial_test(double c) {
    double a = 0.5 * log(c), two_a = 2.0 * a;
    int c_int = (int)floor(c);
    int N = 600;
    double h = two_a / N;
    double *t = malloc(N * sizeof(double));
    for (int i = 0; i < N; i++) t[i] = -a + (i + 0.5) * h;

    /* Test on:
       (1) Smooth compactly supported bump f1
       (2) L_lad vector: (L_c^*)^{-1} or rather u_lad? Wait: what is L_c^* (L_c^*)^{-1}?
           Wait: B_c^* = (L_c^*)^{-1}. If f = B_c^*(phi) for smooth phi, then L_c^* f = phi!
       (3) Ground state u0 from Fourier basis M=80 */
    int M = 80, Nf = 2 * M + 1;
    double *Qc = malloc((size_t)Nf * Nf * sizeof(double));
    double *Ac = malloc((size_t)Nf * Nf * sizeof(double));
    double *Mt = malloc((size_t)Nf * Nf * sizeof(double));
    double *L = malloc((size_t)Nf * Nf * sizeof(double));
    double *LT = malloc((size_t)Nf * Nf * sizeof(double));
    double *B = malloc((size_t)Nf * Nf * sizeof(double));
    double *BT = malloc((size_t)Nf * Nf * sizeof(double));
    double *u0 = malloc(Nf * sizeof(double));

    build_Q_full(c, M, 1, Qc);
    build_Q_full(c, M, 0, Ac);
    compute_ground_state_even(Qc, Nf, M, u0);

    for (int i = 0; i < Nf; i++)
        for (int j = 0; j < Nf; j++)
            Mt[i * Nf + j] = exact_Mt_elem(a, M, i, j);

    memset(L, 0, (size_t)Nf * Nf * sizeof(double));
    for (int n = 1; n <= c_int; n += 2) {
        double cl = chi4(n) / sqrt((double)n);
        for (int i = 0; i < Nf; i++)
            for (int j = 0; j < Nf; j++)
                L[i * Nf + j] += cl * exact_Tn_elem(n, a, M, i, j);
    }
    for (int i = 0; i < Nf; i++)
        for (int j = 0; j < Nf; j++)
            LT[i * Nf + j] = L[j * Nf + i];

    /* Check L_c Q_c L_c^* decomposition in Fourier basis */
    double *tmp1 = malloc((size_t)Nf * Nf * sizeof(double));
    double *tmp2 = malloc((size_t)Nf * Nf * sizeof(double));
    double *LQL = malloc((size_t)Nf * Nf * sizeof(double));
    double *LAL = malloc((size_t)Nf * Nf * sizeof(double));
    double *LML = malloc((size_t)Nf * Nf * sizeof(double));
    double *MLL = malloc((size_t)Nf * Nf * sizeof(double));
    double *LL = malloc((size_t)Nf * Nf * sizeof(double));

    matmul(Nf, L, Qc, tmp1); matmul(Nf, tmp1, LT, LQL);
    matmul(Nf, L, Ac, tmp1); matmul(Nf, tmp1, LT, LAL);
    matmul(Nf, L, Mt, tmp1); matmul(Nf, tmp1, LT, LML);
    matmul(Nf, L, LT, LL);
    matmul(Nf, Mt, LL, MLL);

    double *anti_MLL = malloc((size_t)Nf * Nf * sizeof(double));
    for (int i = 0; i < Nf; i++)
        for (int j = 0; j < Nf; j++)
            anti_MLL[i * Nf + j] = MLL[i * Nf + j] + MLL[j * Nf + i];

    /* Build K_sin restricted to [-a, a] and check:
       Does A_c on [-a, a] equal M_t - K_sin^* M_t K_sin?
       Note: On ALL of R, A_arch = M_t - K_sin^* M_t K_sin, where K_sin maps [-a,a] OUTSIDE [-a,a]!
       So P_a (M_t - K_sin^* M_t K_sin) P_a != P_a M_t P_a - (P_a K_sin^* P_a) M_t (P_a K_sin P_a)!
       There is a BOUNDARY/EXTERNAL-SUPPORT term P_a K_sin^* (I - P_a) M_t (I - P_a) K_sin P_a!!
       LET'S COMPUTE THIS EXACTLY! */
    double *Ksin = malloc((size_t)Nf * Nf * sizeof(double));
    build_Ksin_restricted(a, M, Ksin);

    /* Compare (L_c^* u)(t) vs (K_sin L_c u)(t) inside [-a, a]! */
    double *KL = malloc((size_t)Nf * Nf * sizeof(double));
    matmul(Nf, Ksin, L, KL);

    /* Wait: on [-a, a], is L_c^* = P_a K_sin P_a L_c? NO! Because L_\infty f has support on [-a, +\infty)!!
       Wait: for f supported on [-a, a], (L_\infty f)(t) = sum_{n>=1} (chi4(n)/sqrt(n)) f(t - log n)
       is supported on [-a, +\infty), NOT [-a, a]!!
       Let's check BOTH:
       (1) Difference between L_c^* and K_sin L_c on [-a, a] (truncation of L_\infty f to [-a, a] AND truncation of K_sin to [-a, a])!
       (2) The norm of (L_c^* - K_sin L_c) and where the difference lives! */
    double *diff_LK = malloc((size_t)Nf * Nf * sizeof(double));
    for (int i = 0; i < Nf * Nf; i++) diff_LK[i] = LT[i] - KL[i];
    double *DD = malloc((size_t)Nf * Nf * sizeof(double));
    matmul(Nf, diff_LK, diff_LK, tmp1); /* wait: diff_LK^T * diff_LK */
    for (int i = 0; i < Nf; i++)
        for (int j = 0; j < Nf; j++) {
            double s = 0.0;
            for (int k = 0; k < Nf; k++) s += diff_LK[k * Nf + i] * diff_LK[k * Nf + j];
            DD[i * Nf + j] = s;
        }
    double d_min, d_max;
    sym_eig_minmax(DD, Nf, &d_min, &d_max);

    /* Also check on u0 and v0 = (L_c^*)^{-1} u0? Wait: L_c Q_c L_c^* acting on w0 = (L_c^*)^{-1} u0 gives L_c Q_c u0!
       Wait: let's check both u0 and v0 = normalized (B_c^* u0)! */
    double *v0 = malloc(Nf * sizeof(double));
    /* Solve L^* v = u0 => v = B^* u0 (in Fourier basis, or just L^{-T} u0) */
    /* Let's compute Bmat in Fourier basis */
    double *BT_vec = malloc(Nf * sizeof(double));
    memset(B, 0, (size_t)Nf * Nf * sizeof(double));
    for (int n = 1; n <= c_int; n += 2) {
        /* mobius */
        int nn = n, mu = 1;
        for (int p = 2; p * p <= nn; p++) {
            if (nn % p == 0) {
                if ((nn / p) % p == 0) { mu = 0; break; }
                mu = -mu; nn /= p;
            }
        }
        if (nn > 1) mu = -mu;
        if (mu == 0) continue;
        double cb = mu * chi4(n) / sqrt((double)n);
        for (int i = 0; i < Nf; i++)
            for (int j = 0; j < Nf; j++)
                B[i * Nf + j] += cb * exact_Tn_elem(n, a, M, i, j);
    }
    for (int i = 0; i < Nf; i++)
        for (int j = 0; j < Nf; j++)
            BT[i * Nf + j] = B[j * Nf + i];

    /* Check ||L_c^* B_c^* - I|| in Fourier basis */
    matmul(Nf, LT, BT, tmp1);
    double err_lb = 0.0;
    for (int i = 0; i < Nf; i++)
        for (int j = 0; j < Nf; j++) {
            double e = fabs(tmp1[i * Nf + j] - (i == j ? 1.0 : 0.0));
            if (e > err_lb) err_lb = e;
        }

    matvec(Nf, BT, u0, v0);
    double nv0 = 0.0; for (int i = 0; i < Nf; i++) nv0 += v0[i] * v0[i]; nv0 = sqrt(nv0);
    for (int i = 0; i < Nf; i++) v0[i] /= nv0;

    /* Evaluate Rayleigh quotients on v0 (so L_c^* v0 ~ u0 / ||B_c^* u0||) and on u0 */
    double r_LQL_v0 = rayleigh(Nf, LQL, v0);
    double r_LAL_v0 = rayleigh(Nf, LAL, v0);
    double r_2LML_v0 = 2.0 * rayleigh(Nf, LML, v0);
    double r_MLL_v0 = rayleigh(Nf, anti_MLL, v0);

    double *Lu0 = malloc(Nf * sizeof(double)), *K_Lu0 = malloc(Nf * sizeof(double)), *LTu0 = malloc(Nf * sizeof(double));
    matvec(Nf, L, u0, Lu0);
    matvec(Nf, Ksin, Lu0, K_Lu0);
    matvec(Nf, LT, u0, LTu0);
    double n_LTu0 = 0.0, n_KLu0 = 0.0, n_diff_u0 = 0.0;
    for (int i = 0; i < Nf; i++) {
        n_LTu0 += LTu0[i] * LTu0[i];
        n_KLu0 += K_Lu0[i] * K_Lu0[i];
        n_diff_u0 += (LTu0[i] - K_Lu0[i]) * (LTu0[i] - K_Lu0[i]);
    }

    double *Lv0 = malloc(Nf * sizeof(double)), *KLv0 = malloc(Nf * sizeof(double)), *LTv0 = malloc(Nf * sizeof(double));
    matvec(Nf, L, v0, Lv0);
    matvec(Nf, Ksin, Lv0, KLv0);
    matvec(Nf, LT, v0, LTv0);
    double n_LTv0 = 0.0, n_KLv0 = 0.0, n_diff_v0 = 0.0;
    for (int i = 0; i < Nf; i++) {
        n_LTv0 += LTv0[i] * LTv0[i];
        n_KLv0 += KLv0[i] * KLv0[i];
        n_diff_v0 += (LTv0[i] - KLv0[i]) * (LTv0[i] - KLv0[i]);
    }

    printf("\n=== c = %.1f (M=%d, ||L^* B^* - I||_max = %.2e) ===\n", c, M, err_lb);
    printf("  ||L_c^* - P_a K_sin P_a L_c||_op = %.6f\n", sqrt(d_max));
    printf("  On u0 (even ground state of Q_c): <Q_c u0,u0> = %.6f\n", rayleigh(Nf, Qc, u0));
    printf("    ||L_c^* u0|| = %.6f, ||P_a K_sin P_a L_c u0|| = %.6f, ||(L_c^* - P_a K_sin P_a L_c) u0|| = %.6f\n",
           sqrt(n_LTu0), sqrt(n_KLu0), sqrt(n_diff_u0));
    printf("  On v0 = B_c^* u0 / ||B_c^* u0|| (||B_c^* u0|| = %.6f):\n", nv0);
    printf("    <L_c Q_c L_c^* v0, v0> = %.6f  (= <Q_c u0,u0> / ||B_c^* u0||^2 = %.6f)\n",
           r_LQL_v0, rayleigh(Nf, Qc, u0) / (nv0 * nv0));
    printf("    <L_c A_c L_c^* v0, v0> = %.6f\n", r_LAL_v0);
    printf("    <2 L_c M_t L_c^* v0, v0> = %.6f\n", r_2LML_v0);
    printf("    <-{M_t, L_c L_c^*} v0, v0> = %.6f\n", -r_MLL_v0);
    printf("    Sum: %.6f + %.6f + %.6f = %.6f\n", r_LAL_v0, r_2LML_v0, -r_MLL_v0, r_LAL_v0 + r_2LML_v0 - r_MLL_v0);
    printf("    ||L_c^* v0|| = %.6f, ||P_a K_sin P_a L_c v0|| = %.6f, ||(L_c^* - P_a K_sin P_a L_c) v0|| = %.6f\n",
           sqrt(n_LTv0), sqrt(n_KLv0), sqrt(n_diff_v0));

    /* Check high-frequency tail [50..80] of L_c^* - P_a K_sin P_a L_c and L_c Q_c L_c^* */
    int K0 = 50, K1 = 80, len = K1 - K0 + 1, Ksub = 2 * len;
    int *idx = malloc(Ksub * sizeof(int));
    for (int k = 0; k < len; k++) { idx[k] = K0 + k; idx[len + k] = M + K0 + k; }
    double *subk = malloc((size_t)Ksub * Ksub * sizeof(double));
    for (int i = 0; i < Ksub; i++)
        for (int j = 0; j < Ksub; j++)
            subk[i * Ksub + j] = DD[idx[i] * Nf + idx[j]];
    double smin, smax;
    sym_eig_minmax(subk, Ksub, &smin, &smax);
    printf("  Tail [50..80] ||(L_c^* - P_a K_sin P_a L_c)|_tail||_2 = %.6f\n", sqrt(smax));

    free(t); free(Qc); free(Ac); free(Mt); free(L); free(LT); free(B); free(BT); free(u0);
    free(tmp1); free(tmp2); free(LQL); free(LAL); free(LML); free(MLL); free(LL); free(anti_MLL);
    free(Ksin); free(KL); free(diff_LK); free(DD); free(v0); free(BT_vec);
    free(Lu0); free(K_Lu0); free(LTu0); free(Lv0); free(KLv0); free(LTv0); free(idx); free(subk);
}

int main(void) {
    printf("=== 1. Check Theta(xi) and -i Theta'(xi)/Theta(xi) = a_arch(xi) ===\n");
    double xis[] = {0.0, 1.0, 5.0, 20.0};
    for (int k = 0; k < 4; k++) {
        double xi = xis[k];
        double complex th = theta_sym(xi);
        double h = 1e-6;
        double complex dth = (theta_sym(xi + h) - theta_sym(xi - h)) / (2.0 * h);
        double logder = creal(-I * dth / th);
        double r0, i0, r1, i1;
        c_psi01(0.75, 0.5 * xi, &r0, &i0, &r1, &i1);
        double a_arch = log(4.0 / M_PI) + r0;
        printf("  xi=%4.1f: |Theta|=%.12f, -i Theta'/Theta=%.10f, a_arch=%.10f, diff=%.2e\n",
               xi, cabs(th), logder, a_arch, fabs(logder - a_arch));
    }

    spatial_test(14.0);
    spatial_test(28.0);
    spatial_test(61.0);
    return 0;
}

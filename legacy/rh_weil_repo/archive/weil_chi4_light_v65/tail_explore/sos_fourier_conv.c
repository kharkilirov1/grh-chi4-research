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

/* Compute exact Fourier projection residual and exact L^2-smooth test residual! */
int main(void) {
    double c = 28.0;
    double a = 0.5 * log(c);
    int c_int = (int)floor(c);

    /* Test smooth function f(t) = cos(pi t / a) / sqrt(a) (basis element idx=1)
       Wait: M_t f(t) = t cos(pi t/a)/sqrt(a) is smooth AND vanishes at nothing,
       has jump? No, t*cos(pi t/a) is C^infinity on [-a,a], periodic? No, f(-a)=-1, f(a)=-1,
       t*f(-a) = +a, t*f(a) = -a -> jump at boundary! That's why Fourier series of t*cos(pi t/a) decays as 1/k!
       So M_t P_M f has 1/k truncation error in Fourier space!
       Now test on a C^\infty_c(-a, a) function g(t) = exp(-1/(a^2 - t^2)) * (1 + 0.5*t)
       or simply check the EXACT L^2 inner product < (B M_t B^{-1} - M_t) u, v > vs < P_c^+ u, v >
       using Fourier coefficients of smooth functions!
    */
    int Ms[] = {40, 80, 160};
    for (int mi = 0; mi < 3; mi++) {
        int M = Ms[mi];
        int N = 2 * M + 1;
        double *B = calloc((size_t)N * N, sizeof(double));
        double *Binv = calloc((size_t)N * N, sizeof(double));
        double *Pc_plus = calloc((size_t)N * N, sizeof(double));
        double *Mt = calloc((size_t)N * N, sizeof(double));

        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++)
                Mt[i * N + j] = exact_Mt_elem(a, M, i, j);

        for (int n = 1; n <= c_int; n += 2) {
            int ch = chi4(n), mu = mobius(n);
            double lam = von_mangoldt(n);
            double cb_inv = ch / sqrt((double)n), cb = mu * cb_inv, cp = lam * cb_inv;
            if (cb == 0.0 && cb_inv == 0.0 && cp == 0.0) continue;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double t = exact_Tn_elem(n, a, M, i, j);
                    B[i * N + j] += cb * t;
                    Binv[i * N + j] += cb_inv * t;
                    Pc_plus[i * N + j] += cp * t;
                }
            }
        }

        /* Apply to smooth bump function phi(t) = (1 - (t/a)^2)^2 (vanishes with derivative at +-a!) */
        /* Compute its Fourier coefficients by 1000-pt midpoint rule */
        double *u = calloc(N, sizeof(double));
        int Q = 2000;
        double h = 2.0 * a / Q;
        for (int q = 0; q < Q; q++) {
            double t = -a + (q + 0.5) * h;
            double x = t / a;
            double phi = (1.0 - x * x) * (1.0 - x * x) * (1.0 + 0.7 * t);
            u[0] += phi * (-1.0 / sqrt(2.0 * a)) * h;
            for (int k = 1; k <= M; k++) {
                u[k] += phi * (cos(k * M_PI * t / a) / sqrt(a)) * h;
                u[M + k] += phi * (sin(k * M_PI * t / a) / sqrt(a)) * h;
            }
        }

        /* Compute v1 = (B * Mt * Binv - Mt) u, v2 = Pc_plus * u, and B * Binv * u - u */
        double *w1 = calloc(N, sizeof(double));
        double *w2 = calloc(N, sizeof(double));
        double *w3 = calloc(N, sizeof(double));
        for (int i = 0; i < N; i++) {
            double s1 = 0, s2 = 0;
            for (int j = 0; j < N; j++) { s1 += Binv[i * N + j] * u[j]; s2 += Pc_plus[i * N + j] * u[j]; }
            w1[i] = s1; w2[i] = s2;
        }
        /* w3 = B * w1 - u */
        double err_bb = 0;
        for (int i = 0; i < N; i++) {
            double s = 0;
            for (int j = 0; j < N; j++) s += B[i * N + j] * w1[j];
            err_bb += (s - u[i]) * (s - u[i]);
        }
        /* w3 = Mt * w1 */
        for (int i = 0; i < N; i++) {
            double s = 0;
            for (int j = 0; j < N; j++) s += Mt[i * N + j] * w1[j];
            w3[i] = s;
        }
        /* v1 = B * w3 - Mt * u */
        double err_comm = 0;
        for (int i = 0; i < N; i++) {
            double s1 = 0, s2 = 0;
            for (int j = 0; j < N; j++) { s1 += B[i * N + j] * w3[j]; s2 += Mt[i * N + j] * u[j]; }
            double d = (s1 - s2) - w2[i];
            err_comm += d * d;
        }
        printf("c=28.0, M=%3d: ||B*Binv*u - u||_2 = %.3e, ||(B*Mt*Binv - Mt)*u - Pc+*u||_2 = %.3e\n",
               M, sqrt(err_bb), sqrt(err_comm));

        free(B); free(Binv); free(Pc_plus); free(Mt); free(u); free(w1); free(w2); free(w3);
    }
    return 0;
}

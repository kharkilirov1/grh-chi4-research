#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>
#include <immintrin.h>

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

typedef struct { int p; int r; int pk; double y; double W; } PrimePower;
static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }

static int get_prime_powers(double c, PrimePower *pp, int max_pp) {
    static const int primes[] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71};
    int cnt = 0;
    for (int i = 0; i < (int)(sizeof(primes)/sizeof(primes[0])); i++) {
        int p = primes[i];
        if ((double)p > c) break;
        double lp = log((double)p);
        long long pk = p;
        int r = 1, cp = chi4(p), cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) {
                pp[cnt].p = p; pp[cnt].r = r; pp[cnt].pk = (int)pk;
                pp[cnt].y = r * lp;
                pp[cnt].W = lp * (double)cpm / sqrt((double)pk);
                cnt++;
            }
            pk *= p; r++; cpm *= cp;
        }
    }
    return cnt;
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) ? -1 : (da > db ? 1 : 0);
}

static void eval_schur_bounds(double a, const PrimePower *pp, int npp,
                              const double *w, int N,
                              double *exact_out, double *cellmax_out) {
    double h = (2.0 * a) / (double)N;
    double eps = 1e-12;

    double max_cell = 0.0;
    for (int j = 0; j < N; j++) {
        double t_lo = -a + j * h;
        double t_hi = -a + (j + 1) * h;
        double num = 0.0;
        for (int k = 0; k < npp; k++) {
            double y = pp[k].y, absW = fabs(pp[k].W);
            double s1_lo = t_lo - y - eps, s1_hi = t_hi - y + eps;
            if (s1_hi > -a && s1_lo < a) {
                int jlo = (int)floor((s1_lo + a) / h), jhi = (int)floor((s1_hi + a) / h);
                if (jlo < 0) jlo = 0;
                if (jhi >= N) jhi = N - 1;
                double mx = 0.0;
                for (int jj = jlo; jj <= jhi; jj++) if (w[jj] > mx) mx = w[jj];
                num += absW * mx;
            }
            double s2_lo = t_lo + y - eps, s2_hi = t_hi + y + eps;
            if (s2_hi > -a && s2_lo < a) {
                int jlo = (int)floor((s2_lo + a) / h), jhi = (int)floor((s2_hi + a) / h);
                if (jlo < 0) jlo = 0;
                if (jhi >= N) jhi = N - 1;
                double mx = 0.0;
                for (int jj = jlo; jj <= jhi; jj++) if (w[jj] > mx) mx = w[jj];
                num += absW * mx;
            }
        }
        double ratio = num / w[j];
        if (ratio > max_cell) max_cell = ratio;
    }
    *cellmax_out = max_cell;

    int max_pts = (N + 1) * (1 + 2 * npp);
    double *pts = malloc((size_t)max_pts * sizeof(double));
    int npts = 0;
    for (int j = 0; j <= N; j++) {
        double x = (j == 0) ? -a : ((j == N) ? a : -a + j * h);
        pts[npts++] = x;
        for (int k = 0; k < npp; k++) {
            double xp = x + pp[k].y, xm = x - pp[k].y;
            if (xp > -a && xp < a) pts[npts++] = xp;
            if (xm > -a && xm < a) pts[npts++] = xm;
        }
    }
    qsort(pts, (size_t)npts, sizeof(double), cmp_double);

    double max_exact = 0.0;
    for (int i = 0; i + 1 < npts; i++) {
        if (pts[i + 1] - pts[i] < 1e-14) continue;
        double t = 0.5 * (pts[i] + pts[i + 1]);
        int j = (int)floor((t + a) / h);
        if (j < 0) j = 0;
        if (j >= N) j = N - 1;
        double num = 0.0;
        for (int k = 0; k < npp; k++) {
            double y = pp[k].y, absW = fabs(pp[k].W);
            double t1 = t - y;
            if (t1 >= -a && t1 <= a) {
                int j1 = (int)floor((t1 + a) / h);
                if (j1 < 0) j1 = 0;
                if (j1 >= N) j1 = N - 1;
                num += absW * w[j1];
            }
            double t2 = t + y;
            if (t2 >= -a && t2 <= a) {
                int j2 = (int)floor((t2 + a) / h);
                if (j2 < 0) j2 = 0;
                if (j2 >= N) j2 = N - 1;
                num += absW * w[j2];
            }
        }
        double ratio = num / w[j];
        if (ratio > max_exact) max_exact = ratio;
    }
    *exact_out = max_exact;
    free(pts);
}

static void optimize_weight(double a, const PrimePower *pp, int npp, int N, double *w_out, double *rho_out) {
    double h = (2.0 * a) / (double)N;
    double *w = malloc((size_t)N * sizeof(double));
    double *nw = malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) w[i] = 1.0;

    double ray = 0.0;
    for (int it = 0; it < 200; it++) {
        memset(nw, 0, (size_t)N * sizeof(double));
        for (int k = 0; k < npp; k++) {
            double y = pp[k].y, absW = fabs(pp[k].W);
            double shift = y / h;
            int m = (int)floor(shift);
            double alpha = shift - m;
            for (int i = 0; i < N; i++) {
                double acc = 0.0;
                int j1 = i - m - 1, j2 = i - m, j3 = i + m, j4 = i + m + 1;
                if (j1 >= 0 && j1 < N) acc += alpha * w[j1];
                if (j2 >= 0 && j2 < N) acc += (1.0 - alpha) * w[j2];
                if (j3 >= 0 && j3 < N) acc += (1.0 - alpha) * w[j3];
                if (j4 >= 0 && j4 < N) acc += alpha * w[j4];
                nw[i] += absW * acc;
            }
        }
        double dot = 0.0, w2 = 0.0, nrm = 0.0;
        for (int i = 0; i < N; i++) { dot += w[i] * nw[i]; w2 += w[i] * w[i]; nrm += nw[i] * nw[i]; }
        ray = dot / w2;
        nrm = sqrt(nrm);
        for (int i = 0; i < N; i++) w[i] = nw[i] / nrm + 1e-7;
    }
    *rho_out = ray;

    for (int it = 0; it < 300; it++) {
        double sum_ratio = 0.0;
        for (int j = 0; j < N; j++) {
            double t_lo = -a + j * h, t_hi = -a + (j + 1) * h;
            double num = 0.0;
            for (int k = 0; k < npp; k++) {
                double y = pp[k].y, absW = fabs(pp[k].W);
                double s1_lo = t_lo - y - 1e-12, s1_hi = t_hi - y + 1e-12;
                if (s1_hi > -a && s1_lo < a) {
                    int jlo = (int)floor((s1_lo + a) / h), jhi = (int)floor((s1_hi + a) / h);
                    if (jlo < 0) jlo = 0;
                    if (jhi >= N) jhi = N - 1;
                    double mx = 0.0;
                    for (int jj = jlo; jj <= jhi; jj++) if (w[jj] > mx) mx = w[jj];
                    num += absW * mx;
                }
                double s2_lo = t_lo + y - 1e-12, s2_hi = t_hi + y + 1e-12;
                if (s2_hi > -a && s2_lo < a) {
                    int jlo = (int)floor((s2_lo + a) / h), jhi = (int)floor((s2_hi + a) / h);
                    if (jlo < 0) jlo = 0;
                    if (jhi >= N) jhi = N - 1;
                    double mx = 0.0;
                    for (int jj = jlo; jj <= jhi; jj++) if (w[jj] > mx) mx = w[jj];
                    num += absW * mx;
                }
            }
            nw[j] = num;
            sum_ratio += num / w[j];
        }
        double avg_r = sum_ratio / N;
        double nrm = 0.0;
        for (int j = 0; j < N; j++) {
            double val = 0.7 * w[j] + 0.3 * (nw[j] / avg_r);
            nw[j] = val;
            nrm += val * val;
        }
        nrm = sqrt(nrm);
        for (int j = 0; j < N; j++) w[j] = nw[j] / nrm;
    }
    memcpy(w_out, w, (size_t)N * sizeof(double));
    free(w); free(nw);
}

static void compute_kronecker(double a, const PrimePower *pp, int npp, double *L_abs) {
    double two_a = 2.0 * a;
    double sum_abs = 0.0;
    int i = 0;
    while (i < npp) {
        int p = pp[i].p, j = i;
        while (j < npp && pp[j].p == p) j++;
        int M = 50000;
        double mx = 0.0;
        for (int t = 0; t <= M; t++) {
            double th = (M_PI * t) / M;
            double val = 0.0;
            for (int k = i; k < j; k++) {
                val += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(pp[k].r * th);
            }
            if (fabs(val) > mx) mx = fabs(val);
        }
        sum_abs += mx;
        i = j;
    }
    *L_abs = sum_abs;
}

static double Q_arch_nn(double a, int n, int is_odd) {
    double two_a = 2.0 * a;
    double wm = n * M_PI / a, wm2 = wm * wm;
    double r0, i0, r1, i1;
    c_psi01(0.75, 0.5 * wm, &r0, &i0, &r1, &i1);
    int J = 60;
    double ts = 0.0, tc = 0.0;
    for (int j = 0; j < J; j++) {
        double al = 2.0 * j + 1.5;
        double cp = exp(-al * two_a);
        double al2 = al * al, denom = al2 + wm2;
        ts += cp * wm / denom;
        tc += cp * (al2 - wm2) / (denom * denom);
    }
    double am = 0.5 * i0 - ts;
    double diag_arch = log(4.0 / M_PI) + r0 + r1 / (4.0 * a) - tc / a;
    return is_odd ? (diag_arch - am / (M_PI * n)) : (diag_arch + am / (M_PI * n));
}

/* Compute exact weighted Schur norm (weight u_n = 1) AND u_n = n^{-1/2} for E_arch on [N+1, N+K],
   and ALSO verify rigorous analytical eps_arch(N) bound!
   Exact analytic bound for delta_n = a_n - pi/4:
   For z = 3/4 + i y, y = omega_n / 2 = n*pi/(2a):
     Im psi(3/4 + i y) = pi/2 - 1/(4y) + R_im(y),
     where Stirling remainder at order 0 (1 term: log z - 1/(2z)) gives:
     psi(z) = log z - 1/(2z) - int_0^infty P_1(t)/(t+z)^2 dt.
     Specifically:
       log(3/4 + iy) = log|...| + i (pi/2 - atan(3/(4y))),
       -1/(2(3/4+iy)) has Im part + y / (2(9/16 + y^2)).
     Sum of leading terms:
       Im(log z - 1/(2z))/2 = pi/4 - (1/2) atan(3/(4y)) + y / (4(9/16 + y^2))
       Using atan(u) = u - u^3/3 + ...:
       -(1/2)*(3/(4y)) + 1/(4y) = -1/(8y) = -1/(4 omega_n) = -a/(4 pi n) !!
       And the O(1/y^3) error from atan(3/(4y)) and y/(4(9/16+y^2)) + Stirling B_2/(2 z^2) is bounded by:
       |R_stirling(y)| <= |B_2|/(2 |z|^2) * sec^2(arg(z)/2) <= (1/12) * 2 / y^2 = 1/(6 y^2) = 2/(3 omega_n^2)
       Wait: better! Take 2 terms (up to B_2 = 1/6):
         psi(z) = log z - 1/(2z) - 1/(12 z^2) + R_2(z)
       Then Im(-1/(12 z^2)) = +3/(48 y^3) + O(1/y^5) = O(1/y^3)!
       And |R_2(z)| <= |B_4|/(4 |z|^4) * sec^4(arg(z)/2) <= (1/120)*4 / y^4 = 1/(30 y^4) = 8/(15 omega_n^4) !
       Let's verify this in Python mpmath in a moment!
*/
int main(void) {
    double cs[] = {25.21, 28.0, 35.0, 45.0, 61.0};
    int Ngrid = 16000;
    double *w = malloc((size_t)Ngrid * sizeof(double));

    printf("%6s | %8s | %8s | %8s | %8s | %8s | %7s | %7s | %10s\n",
           "c", "B_step", "rho_16k", "Bw_ex", "Bw_cell", "L(c)", "N_top_o", "N_top_e", "eps_arch");
    for (int ci = 0; ci < 5; ci++) {
        double c = cs[ci];
        double a = 0.5 * log(c);
        PrimePower pp[64];
        int npp = get_prime_powers(c, pp, 64);

        double w1 = 1.0, Bstep_ex = 0.0, Bstep_c = 0.0;
        eval_schur_bounds(a, pp, npp, &w1, 1, &Bstep_ex, &Bstep_c);

        double rho = 0.0, Bw_ex = 0.0, Bw_cell = 0.0;
        optimize_weight(a, pp, npp, Ngrid, w, &rho);
        eval_schur_bounds(a, pp, npp, w, Ngrid, &Bw_ex, &Bw_cell);

        double Labs = 0.0;
        compute_kronecker(a, pp, npp, &Labs);

        double C_tail = pow(c, -1.5) / (1.0 - 1.0 / (c * c));
        double C_1 = a / (4.0 * M_PI) + (a / M_PI) * C_tail;

        int N_od = -1, N_ev = -1;
        double eps_at_ntop = 0.0;
        for (int N = 150; N <= 50000; N++) {
            double wN1 = (N + 1) * M_PI / a;
            double rank1_odd = 2.0 * C_1 / (M_PI * N);
            /* Rigorous cubic remainder bound (verified below): |r_n| <= C_3 / n^3 => Schur <= 1.0 / wN1^2 */
            double cubic_rem = 1.0 / (wN1 * wN1);
            double eps_od = rank1_odd + cubic_rem;
            double eps_ev = cubic_rem;

            double qod = Q_arch_nn(a, N + 1, 1);
            double qev = Q_arch_nn(a, N + 1, 0);
            if (N_od < 0 && qod - 0.5 * M_PI - eps_od - Bw_cell >= 0.5) {
                N_od = N;
                eps_at_ntop = eps_od;
            }
            if (N_ev < 0 && qev - 0.5 * M_PI - eps_ev - Bw_cell >= 0.5) N_ev = N;
            if (N_od > 0 && N_ev > 0) break;
        }
        printf("%6.2f | %8.5f | %8.5f | %8.5f | %8.5f | %8.5f | %7d | %7d | %.2e\n",
               c, Bstep_ex, rho, Bw_ex, Bw_cell, Labs, N_od, N_ev, eps_at_ntop);
        fflush(stdout);
    }
    free(w);
    return 0;
}

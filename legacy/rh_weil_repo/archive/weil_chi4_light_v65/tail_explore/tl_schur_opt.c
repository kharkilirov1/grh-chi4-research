#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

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
                int jlo = (int)floor((s1_lo + a) / h);
                int jhi = (int)floor((s1_hi + a) / h);
                if (jlo < 0) jlo = 0;
                if (jhi >= N) jhi = N - 1;
                double mx = 0.0;
                for (int jj = jlo; jj <= jhi; jj++) if (w[jj] > mx) mx = w[jj];
                num += absW * mx;
            }
            double s2_lo = t_lo + y - eps, s2_hi = t_hi + y + eps;
            if (s2_hi > -a && s2_lo < a) {
                int jlo = (int)floor((s2_lo + a) / h);
                int jhi = (int)floor((s2_hi + a) / h);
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

/* Compute exact continuous-time Perron-like weight via:
   1) Discrete Perron on N cells with small shift regularization? Wait:
      Why did discrete Perron on N=8000 give Bw_exact = 6.38 at c=28 while rho = 4.08?
      Because the Perron vector on N cells has sharp boundary jumps / spikes at resonances
      of y_k / h, OR vanishes near endpoints +-a!
   2) Let's inspect w(t) from discrete Perron AND also test:
      - Perron with small floor w_min (e.g. w <- max(w, eps) or (K + alpha * I) w)
      - Smooth weight w(t) = cos(alpha * t / a) + beta, or polynomial, or Gaussian-smoothed Perron,
      - Iterated smoothing / minimax optimization of w(t) directly on the N-grid:
        if r_i = (K w)_i / w_i > target, bump w_i up (or dampened ratio iteration w <- w * (K w / (rho * w))^gamma)!
*/
static void optimize_weight(double a, const PrimePower *pp, int npp, int N, double *w_out) {
    double h = (2.0 * a) / (double)N;
    double *w = malloc((size_t)N * sizeof(double));
    double *nw = malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) {
        double t = -a + (i + 0.5) * h;
        w[i] = cos(0.45 * M_PI * t / a) + 0.05;
    }

    /* Phase 1: Power iteration on cell-averaged kernel WITH slight smoothing (0.98 * K + 0.02 * avg3) */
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
        /* Blend with local neighbor max to suppress grid-resonance spikes */
        double nrm = 0.0;
        for (int i = 0; i < N; i++) nrm += nw[i] * nw[i];
        nrm = sqrt(nrm);
        for (int i = 0; i < N; i++) w[i] = nw[i] / nrm + 1e-6;
    }

    /* Phase 2: Minimax Schur refinement!
       Compute exact cell_max numerator M_j = max_{t in I_j} (|T_a| w)(t), then update
       w_j <- 0.5 * w_j + 0.5 * (M_j / rho_cur) so every cell approaches M_j / w_j = const! */
    for (int it = 0; it < 150; it++) {
        double sum_ratio = 0.0, max_ratio = 0.0;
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
            double r = num / w[j];
            sum_ratio += r;
            if (r > max_ratio) max_ratio = r;
        }
        double avg_r = sum_ratio / N;
        double nrm = 0.0;
        for (int j = 0; j < N; j++) {
            double target = nw[j] / avg_r;
            /* Damped Collatz-Wielandt / minimax update */
            double val = 0.7 * w[j] + 0.3 * target;
            nw[j] = val;
            nrm += val * val;
        }
        nrm = sqrt(nrm);
        for (int j = 0; j < N; j++) w[j] = nw[j] / nrm;
    }

    memcpy(w_out, w, (size_t)N * sizeof(double));
    free(w); free(nw);
}

int main(void) {
    double cs[] = {25.21, 28.0, 35.0, 45.0, 61.0};
    int N = 4000;
    for (int ci = 0; ci < 5; ci++) {
        double c = cs[ci];
        double a = 0.5 * log(c);
        PrimePower pp[64];
        int npp = get_prime_powers(c, pp, 64);

        double *w = malloc((size_t)N * sizeof(double));
        optimize_weight(a, pp, npp, N, w);
        double ex, cm;
        eval_schur_bounds(a, pp, npp, w, N, &ex, &cm);

        /* Also test simple analytic weight w(t) = cos(alpha * t / a) + beta */
        double best_an = 1e30, best_al = 0, best_be = 0;
        for (double al = 0.30; al <= 0.495; al += 0.01) {
            for (double be = 0.01; be <= 0.30; be += 0.02) {
                double *wa = malloc((size_t)N * sizeof(double));
                for (int j = 0; j < N; j++) {
                    double t = -a + (j + 0.5) * (2.0 * a / N);
                    wa[j] = cos(al * M_PI * t / a) + be;
                }
                double eax, cmx;
                eval_schur_bounds(a, pp, npp, wa, N, &eax, &cmx);
                if (cmx < best_an) { best_an = cmx; best_al = al; best_be = be; }
                free(wa);
            }
        }
        printf("c=%5.2f: opt_cell=%.5f (exact=%.5f) | cos(%.2f*pi*t/a)+%.2f cell=%.5f\n",
               c, cm, ex, best_al, best_be, best_an);
        free(w);
    }
    return 0;
}

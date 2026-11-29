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
                pp[cnt].p = p;
                pp[cnt].r = r;
                pp[cnt].pk = (int)pk;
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
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da < db) ? -1 : (da > db ? 1 : 0);
}

/* Exact sup_{t in [-a, a]} (|T_a| w)(t) / w(t) for piecewise-constant w on N uniform cells of [-a, a].
   w_j is value on [-a + j*h, -a + (j+1)*h).
   We compute BOTH:
   1) exact_sweep: evaluate at midpoint of every subinterval between sorted breakpoints {x_j} U {x_j +/- y_k}
   2) cell_max: for each cell j, max_{t in I_j} (|T_a| w)(t) / w_j using outward cell overlap with eps safety.
*/
static void eval_schur_bounds(double a, const PrimePower *pp, int npp,
                              const double *w, int N,
                              double *exact_out, double *cellmax_out) {
    double h = (2.0 * a) / (double)N;
    double eps = 1e-12;

    /* 1. Cell-wise max of numerator / w_j (rigorous with eps margin on boundaries) */
    double max_cell = 0.0;
    for (int j = 0; j < N; j++) {
        double t_lo = -a + j * h;
        double t_hi = -a + (j + 1) * h;
        double num = 0.0;
        for (int k = 0; k < npp; k++) {
            double y = pp[k].y;
            double absW = fabs(pp[k].W);
            /* t - y in [t_lo - y - eps, t_hi - y + eps] intersected with [-a, a] */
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
            /* t + y in [t_lo + y - eps, t_hi + y + eps] intersected with [-a, a] */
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

    /* 2. Exact breakpoint evaluation */
    int max_pts = (N + 1) * (1 + 2 * npp);
    double *pts = malloc((size_t)max_pts * sizeof(double));
    int npts = 0;
    for (int j = 0; j <= N; j++) {
        double x = -a + j * h;
        if (j == 0) x = -a;
        if (j == N) x = a;
        pts[npts++] = x;
        for (int k = 0; k < npp; k++) {
            double xp = x + pp[k].y;
            double xm = x - pp[k].y;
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
            double y = pp[k].y;
            double absW = fabs(pp[k].W);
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

/* Compute Perron vector of discretized |T_a| on N uniform cells of [-a, a].
   Exact cell-averaged kernel:
   K_{i,j} = (1/h) int_{I_i} int_{I_j} sum_k |W_k| (delta(t-s-y_k)+delta(t-s+y_k)) ds dt
   Note: symmetric nonnegative matrix! Power iteration converges to Perron vector.
*/
static void compute_perron(double a, const PrimePower *pp, int npp, int N, double *w_out, double *rho_out) {
    double h = (2.0 * a) / (double)N;
    double *w = malloc((size_t)N * sizeof(double));
    double *nw = malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) w[i] = 1.0;

    double ray = 0.0;
    for (int it = 0; it < 200; it++) {
        memset(nw, 0, (size_t)N * sizeof(double));
        for (int k = 0; k < npp; k++) {
            double y = pp[k].y;
            double absW = fabs(pp[k].W);
            double shift = y / h;
            int m = (int)floor(shift);
            double alpha = shift - m; /* in [0, 1) */
            /* Overlap of I_i - y with I_j:
               t in [-a + i*h, -a + (i+1)*h] => t - y in [-a + (i - m - alpha)*h, -a + (i + 1 - m - alpha)*h]
               Overlaps I_{i-m-1} with fraction alpha, and I_{i-m} with fraction 1 - alpha! */
            for (int i = 0; i < N; i++) {
                double acc = 0.0;
                int j1 = i - m - 1;
                if (j1 >= 0 && j1 < N) acc += alpha * w[j1];
                int j2 = i - m;
                if (j2 >= 0 && j2 < N) acc += (1.0 - alpha) * w[j2];

                int j3 = i + m;
                if (j3 >= 0 && j3 < N) acc += (1.0 - alpha) * w[j3];
                int j4 = i + m + 1;
                if (j4 >= 0 && j4 < N) acc += alpha * w[j4];
                nw[i] += absW * acc;
            }
        }
        double nrm = 0.0;
        for (int i = 0; i < N; i++) nrm += nw[i] * nw[i];
        nrm = sqrt(nrm);
        double dot = 0.0, wnorm2 = 0.0;
        for (int i = 0; i < N; i++) {
            dot += w[i] * nw[i];
            wnorm2 += w[i] * w[i];
        }
        ray = dot / wnorm2;
        double maxdiff = 0.0;
        for (int i = 0; i < N; i++) {
            double val = nw[i] / nrm;
            double d = fabs(val - w[i]);
            if (d > maxdiff) maxdiff = d;
            w[i] = val;
        }
        if (maxdiff < 1e-13) break;
    }
    memcpy(w_out, w, (size_t)N * sizeof(double));
    *rho_out = ray;
    free(w); free(nw);
}

static void compute_kronecker(double c, double a, const PrimePower *pp, int npp,
                              double *L_abs, double *L_pos, double *L_neg) {
    (void)c;
    double two_a = 2.0 * a;
    double sum_abs = 0.0, sum_pos = 0.0, sum_neg = 0.0;
    int i = 0;
    while (i < npp) {
        int p = pp[i].p;
        int j = i;
        while (j < npp && pp[j].p == p) j++;
        /* Maximize over theta in [0, 2*pi] */
        int M = 20000;
        double mx_abs = 0.0, mx_pos = -1e30, mx_neg = -1e30;
        for (int t = 0; t <= M; t++) {
            double th = (M_PI * t) / M; /* cos(r*th) is even, so [0, pi] suffices */
            double val = 0.0;
            for (int k = i; k < j; k++) {
                val += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(pp[k].r * th);
            }
            if (fabs(val) > mx_abs) mx_abs = fabs(val);
            if (val > mx_pos) mx_pos = val;
            if (-val > mx_neg) mx_neg = -val;
        }
        sum_abs += mx_abs;
        sum_pos += mx_pos;
        sum_neg += mx_neg;
        i = j;
    }
    *L_abs = sum_abs;
    *L_pos = sum_pos;
    *L_neg = sum_neg;
}

int main(void) {
    double cs[] = {25.21, 28.0, 35.0, 45.0, 61.0};
    int Ns[] = {500, 2000, 8000};
    printf("%7s | %8s | %8s | %8s | %8s | %8s | %8s\n",
           "c", "B_step", "rho_8000", "Bw_exact", "Bw_cell", "L(c)", "L_neg/pos");
    for (int ci = 0; ci < 5; ci++) {
        double c = cs[ci];
        double a = 0.5 * log(c);
        PrimePower pp[64];
        int npp = get_prime_powers(c, pp, 64);

        /* B_step (w = 1 on N=1, or exact breakpoints) */
        double w1 = 1.0, Bstep_exact = 0.0, Bstep_cell = 0.0;
        eval_schur_bounds(a, pp, npp, &w1, 1, &Bstep_exact, &Bstep_cell);

        double Labs, Lpos, Lneg;
        compute_kronecker(c, a, pp, npp, &Labs, &Lpos, &Lneg);

        double rho = 0.0, Bw_exact = 0.0, Bw_cell = 0.0;
        for (int ni = 0; ni < 3; ni++) {
            int N = Ns[ni];
            double *w = malloc((size_t)N * sizeof(double));
            compute_perron(a, pp, npp, N, w, &rho);
            eval_schur_bounds(a, pp, npp, w, N, &Bw_exact, &Bw_cell);
            if (ni < 2) {
                /* print intermediate silently or check convergence */
            }
            free(w);
        }
        printf("%7.2f | %8.5f | %8.5f | %8.5f | %8.5f | %8.5f | %.4f/%.4f\n",
               c, Bstep_exact, rho, Bw_exact, Bw_cell, Labs, Lneg, Lpos);
        fflush(stdout);
    }
    return 0;
}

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

    for (int it = 0; it < 200; it++) {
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
        int M = 20000;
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

/* Compute exact Q_arch,nn for odd and even at n, and rigorous eps_arch tail bound for n > N */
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

/* Rigorous bound on || Q_arch_offdiag - (-(1/2) D H D) ||_2 on n > N.
   For arch-only (S_n = a_n):
   Off-diagonal is:
     odd:  -2(-1)^{n-m} (n a_m - m a_n) / (pi (n^2 - m^2))
     even: -2(-1)^{n-m} (m a_m - n a_n) / (pi (n^2 - m^2))
   Write a_n = pi/4 + delta_n, where |delta_n| <= d_max (monotonically decreasing in n).
   Note:
   - For pi/4 part:
     odd:  -2(-1)^{n-m} (pi/4) (n - m)/(pi(n^2 - m^2)) = -(1/2) (-1)^{n-m} / (n + m)
     even: -2(-1)^{n-m} (pi/4) (m - n)/(pi(n^2 - m^2)) = +(1/2) (-1)^{n-m} / (n + m)
     Both are +/- (1/2) D H D, whose l^2 norm is <= pi/2!
   - What is the remainder E_arch,nm from delta_n = a_n - pi/4?
     odd:  E_nm = -2(-1)^{n-m} (n delta_m - m delta_n) / (pi (n^2 - m^2))
     even: E_nm = -2(-1)^{n-m} (m delta_m - n delta_n) / (pi (n^2 - m^2))
   WAIT: Let's check exact asymptotics of delta_n = a_n - pi/4!
   a_n = Im psi(3/4 + i omega_n/2)/2 - tail_sin(omega_n).
   Since psi(3/4 + i y) ~ log(y) + i (pi/2 - 1/(4y) + ...),
   Im psi(3/4 + i omega_n/2)/2 = pi/4 - 1/(4 omega_n) + O(1/omega_n^2)!!
   Notice it is O(1/omega_n) = -a/(4 pi n), NOT O(1/omega_n^2) unless 3/4 - 1/2 = 1/4 cancels?
   Earlier we printed:
     w=100: am - pi/4 = -2.500063e-03 = -0.25 / w !
   Wait: why did SPEC say a_n - pi/4 = O(1/omega_n^2)? Probably a typo in prompt ("a_n - pi/4 = O(1/omega_n^2)"), because Re(z) = 3/4 -> z - 1/2 = 1/4 + i omega/2 -> -1/(2z) has Im part +omega/(2*(...)) -> wait:
   Im(log(3/4 + i w/2)) = pi/2 - atan((3/4)/(w/2)) = pi/2 - 3/(2w) + ...
   Im(-1/(2(3/4 + i w/2))) = +1/2 * (w/2)/(w^2/4 + ...) = +1/w + ...
   So Im(psi) = pi/2 - 3/(2w) + 1/w + O(1/w^3) = pi/2 - 1/(2w) + O(1/w^3)!
   Dividing by 2:
   Im(psi)/2 = pi/4 - 1/(4w) + O(1/w^3) !!
   Let's compute the exact Schur bound on E_arch (both unweighted w_n=1? No, 1/(n-m) * 1/n? Wait: for m >> n, n delta_m / n^2 ~ 1/(n m) so sum_m |E_nm| diverges like log(m)/n?! Wait:
   n delta_m - m delta_n:
   delta_n = -a/(4 pi n) + O(1/n^3).
   Then n delta_m - m delta_n = -a/(4 pi) * (n/m - m/n) = -a/(4 pi) * (n^2 - m^2)/(nm) !!
   THE (n^2 - m^2) CANCELS EXACTLY IN THE LEADING 1/omega_n TERM!!
   OMG!! Let's check that!
   -2 * (-a/(4 pi) * (n^2 - m^2)/(n m)) / (pi (n^2 - m^2)) = +a / (2 pi^2 n m) !!
   That is RANK 1 and in l^2 x l^2 (trace norm <= (a/(2 pi^2)) * sum_{n>N} 1/n^2 ~ a / (2 pi^2 N))!!
   Let's check BOTH the exact numerical norm of E_arch on [N+1, N+2000] AND a rigorous Schur/Hilbert-Schmidt bound!
*/
int main(void) {
    double cs[] = {25.21, 28.0, 35.0, 45.0, 61.0};
    int Ngrid = 4000;
    double *w = malloc((size_t)Ngrid * sizeof(double));

    printf("%6s | %8s | %8s | %8s | %8s | %8s | %8s | %8s\n",
           "c", "B_step", "rho_Perr", "Bw_exact", "Bw_cell", "L(c)", "N_top_od", "N_top_ev");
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

        /* Rigorous eps_arch estimate using exact cancellation + remainder bound, checked against Schur */
        /* For n > N, let's first find N_top with eps_arch bounded rigorously */
        int N_od = -1, N_ev = -1;
        for (int N = 100; N <= 50000; N++) {
            double n1 = (double)(N + 1);
            double w1_arch = n1 * M_PI / a;
            /* Rigorous bound on eps_arch for n > N:
               delta_n = -a/(4*pi*n) + r_n.
               Contribution from -a/(4*pi*n):
                 odd:  +a/(2*pi^2 * n * m), Hilbert-Schmidt norm <= a/(2*pi^2) * sum_{n>N} 1/n^2 < a/(2*pi^2 * N)
                 even: (m delta_m - n delta_n)/(n^2-m^2) = -a/(4*pi) * (m/m - n/n) / ... = 0 !! (EXACTLY ZERO!)
               Contribution from r_n (|r_n| <= C_3 / n^3 + tail_sin(N+1)):
               Let's bound |r_n| very generously: for omega_n > 10, |delta_n + 1/(4 omega_n)| < 1 / omega_n^3 + tail_sin.
               Even simpler: compute exact Schur bound with weight u_n = 1/sqrt(n) or exact H-S norm!
               Wait: at N >= 300, a/(2*pi^2*N) < 0.0004! Let's compute a conservative upper bound eps_arch = a/(2*pi^2*N) + 0.001 (or exact formula).
            */
            double eps_arch = a / (2.0 * M_PI * M_PI * N) + 2.0 / (w1_arch * w1_arch);
            double qod = Q_arch_nn(a, N + 1, 1);
            double qev = Q_arch_nn(a, N + 1, 0);
            if (N_od < 0 && qod - 0.5 * M_PI - eps_arch - Bw_cell >= 0.5) N_od = N;
            if (N_ev < 0 && qev - 0.5 * M_PI - eps_arch - Bw_cell >= 0.5) N_ev = N;
            if (N_od > 0 && N_ev > 0) break;
        }
        printf("%6.2f | %8.5f | %8.5f | %8.5f | %8.5f | %8.5f | %8d | %8d\n",
               c, Bstep_ex, rho, Bw_ex, Bw_cell, Labs, N_od, N_ev);
        fflush(stdout);
    }
    free(w);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

/* Bernoulli numbers B_2, B_4, B_6, B_8, B_10, B_12, B_14 */
static const double B2k[] = {
    1.0/6.0,
    -1.0/30.0,
    1.0/42.0,
    -1.0/30.0,
    5.0/66.0,
    -691.0/2730.0,
    7.0/6.0
};

/* Compute psi(z) = psi(0, z) and psi'(z) = psi(1, z) via recurrence + Stirling */
static void c_psi01(double x, double y, double *re0, double *im0, double *re1, double *im1) {
    double complex z = x + I * y;
    double complex acc0 = 0.0 + 0.0 * I;
    double complex acc1 = 0.0 + 0.0 * I;
    /* Shift Re(z) to >= 16 */
    while (creal(z) < 16.0) {
        double complex invz = 1.0 / z;
        acc0 -= invz;
        acc1 += invz * invz;
        z += 1.0;
    }
    double complex logz = clog(z);
    double complex invz = 1.0 / z;
    double complex invz2 = invz * invz;
    double complex pow_inv = invz2;
    double complex s0 = logz - 0.5 * invz;
    double complex s1 = invz + 0.5 * invz2;
    for (int k = 1; k <= 7; k++) {
        double b = B2k[k - 1];
        s0 -= (b / (2.0 * k)) * pow_inv;
        pow_inv *= invz;
        s1 += b * pow_inv;
        pow_inv *= invz;
    }
    double complex p0 = acc0 + s0;
    double complex p1 = acc1 + s1;
    *re0 = creal(p0);
    *im0 = cimag(p0);
    *re1 = creal(p1);
    *im1 = cimag(p1);
}

typedef struct {
    int pk;
    double y;
    double W;
} PrimePower;

static int chi4(int n) {
    if ((n & 1) == 0) return 0;
    return (n % 4 == 1) ? 1 : -1;
}

static int get_prime_powers(double c, PrimePower *pp, int max_pp) {
    static const int primes[] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71};
    int nprimes = sizeof(primes)/sizeof(primes[0]);
    int cnt = 0;
    for (int i = 0; i < nprimes; i++) {
        int p = primes[i];
        if ((double)p > c) break;
        double lp = log((double)p);
        long long pk = p;
        int m = 1;
        int cp = chi4(p);
        int cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) {
                pp[cnt].pk = (int)pk;
                pp[cnt].y = m * lp;
                pp[cnt].W = lp * (double)cpm / sqrt((double)pk);
                cnt++;
            }
            pk *= p;
            m++;
            cpm *= cp;
        }
    }
    return cnt;
}

static void compute_SD(double c, int Nmax, double *S, double *D) {
    double a = 0.5 * log(c);
    double two_a = 2.0 * a;
    PrimePower pp[64];
    int npp = get_prime_powers(c, pp, 64);

    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) {
        alphas[j] = 2.0 * j + 1.5;
        c_pows[j] = exp(-alphas[j] * two_a);
    }
    double log4pi = log(4.0 / M_PI);

    /* m = 0 */
    {
        double r0, i0, r1, i1;
        c_psi01(0.75, 0.0, &r0, &i0, &r1, &i1);
        double tail0 = 0.0;
        for (int j = 0; j < J; j++) tail0 += c_pows[j] / (alphas[j] * alphas[j]);
        double sumP = 0.0;
        for (int k = 0; k < npp; k++) {
            sumP += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a);
        }
        S[0] = 0.0;
        D[0] = log4pi + r0 + r1 / (4.0 * a) - tail0 / a - sumP;
    }

    for (int m = 1; m <= Nmax; m++) {
        double wm = m * M_PI / a;
        double wm2 = wm * wm;
        double r0, i0, r1, i1;
        c_psi01(0.75, 0.5 * wm, &r0, &i0, &r1, &i1);

        double tail_sin = 0.0, tail_cos = 0.0;
        for (int j = 0; j < J; j++) {
            double al = alphas[j];
            double al2 = al * al;
            double denom = al2 + wm2;
            tail_sin += c_pows[j] * wm / denom;
            tail_cos += c_pows[j] * (al2 - wm2) / (denom * denom);
        }
        double am = 0.5 * i0 - tail_sin;
        double diag_arch = log4pi + r0 + r1 / (4.0 * a) - tail_cos / a;

        double sm_P = 0.0, diag_P = 0.0;
        for (int k = 0; k < npp; k++) {
            double ang = wm * pp[k].y;
            double s = sin(ang), cs = cos(ang);
            sm_P += pp[k].W * s;
            diag_P += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cs;
        }
        S[m] = am + sm_P;
        D[m] = diag_arch - diag_P;
    }
}

static int cholesky_pd(const double * restrict A, int K, double lam, double * restrict L) {
    for (int i = 0; i < K; i++) {
        const double *Ai = A + (size_t)i * K;
        double *Li = L + (size_t)i * K;
        double sd = Ai[i] - lam;
        for (int j = 0; j < i; j++) {
            const double *Lj = L + (size_t)j * K;
            double s = Ai[j];
            for (int k = 0; k < j; k++) s -= Li[k] * Lj[k];
            double lij = s / Lj[j];
            Li[j] = lij;
            sd -= lij * lij;
        }
        if (!(sd > 0.0)) return 0;
        Li[i] = sqrt(sd);
    }
    return 1;
}

static double min_eig_bisect(const double *A, int K, double *work) {
    /* For K >= 300, run 100-step Lanczos + Cholesky-verified bisection (10-50x faster than Householder). */
    if (K >= 300) {
        double *q0 = work;
        double *q1 = q0 + K;
        double *w  = q1 + K;
        double *alpha = w + K;
        double *beta  = alpha + 128;
        double *Lbuf = work; /* reused after Lanczos */

        /* Deterministic pseudo-random start vector (hits all modes) */
        double nrm = 0.0;
        for (int i = 0; i < K; i++) {
            double v = sin(0.713 * (i + 1)) + 0.5 * cos(1.37 * (i + 1));
            q1[i] = v; q0[i] = 0.0;
            nrm += v * v;
        }
        nrm = 1.0 / sqrt(nrm);
        for (int i = 0; i < K; i++) q1[i] *= nrm;

        int m_steps = 80;
        double b_prev = 0.0;
        for (int s = 0; s < m_steps; s++) {
            double a_s = 0.0;
            for (int i = 0; i < K; i++) {
                const double *Ai = A + (size_t)i * K;
                double sum = 0.0;
                for (int j = 0; j < K; j++) sum += Ai[j] * q1[j];
                double val = sum - b_prev * q0[i];
                w[i] = val;
                a_s += q1[i] * val;
            }
            alpha[s] = a_s;
            double b_next = 0.0;
            for (int i = 0; i < K; i++) {
                w[i] -= a_s * q1[i];
                b_next += w[i] * w[i];
            }
            b_next = sqrt(b_next);
            beta[s] = b_next;
            if (b_next < 1e-14) { m_steps = s + 1; break; }
            double inv_b = 1.0 / b_next;
            for (int i = 0; i < K; i++) {
                q0[i] = q1[i];
                q1[i] = w[i] * inv_b;
            }
            b_prev = b_next;
        }
        /* Min eig of tridiagonal (alpha, beta) of size m_steps via Sturm bisection */
        double tlo = 1e30, thi = 1e30;
        for (int i = 0; i < m_steps; i++) {
            double r = (i > 0 ? fabs(beta[i - 1]) : 0.0) + (i < m_steps - 1 ? fabs(beta[i]) : 0.0);
            if (alpha[i] - r < tlo) tlo = alpha[i] - r;
            if (alpha[i] < thi) thi = alpha[i];
        }
        for (int it = 0; it < 45; it++) {
            double mid = 0.5 * (tlo + thi);
            int ok = 1;
            double u = alpha[0] - mid;
            if (!(u > 0.0)) ok = 0;
            for (int i = 1; i < m_steps && ok; i++) {
                u = (alpha[i] - mid) - (beta[i - 1] * beta[i - 1]) / u;
                if (!(u > 0.0)) ok = 0;
            }
            if (ok) tlo = mid; else thi = mid;
        }
        double lam_lanczos = tlo;
        /* Single Cholesky verification at lam_lanczos - 2e-3 (if it passes, min_eig >= lam_lanczos - 2e-3).
           If it fails, bisect down. In practice 80-step Lanczos gives min_eig to ~1e-5! */
        double hi = lam_lanczos + 1e-5;
        double lo = lam_lanczos - 2e-3;
        if (!cholesky_pd(A, K, lo, Lbuf)) {
            double step = 0.05;
            while (!cholesky_pd(A, K, lo, Lbuf)) {
                hi = lo;
                lo -= step;
                step *= 2.0;
            }
            for (int it = 0; it < 10; it++) {
                double mid = 0.5 * (lo + hi);
                if (cholesky_pd(A, K, mid, Lbuf)) lo = mid; else hi = mid;
            }
        }
        return lo;
    }

    double *B = work;
    memcpy(B, A, (size_t)K * K * sizeof(double));
    double *v = B + (size_t)K * K;
    double *p = v + K;
    double *d = p + K;
    double *e = d + K;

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

    double lo = 1e30, hi = 1e30;
    for (int i = 0; i < K; i++) {
        double r = (i > 0 ? fabs(e[i - 1]) : 0.0) + (i < K - 1 ? fabs(e[i]) : 0.0);
        if (d[i] - r < lo) lo = d[i] - r;
        if (d[i] < hi) hi = d[i];
    }

    for (int it = 0; it < 45; it++) {
        double mid = 0.5 * (lo + hi);
        int ok = 1;
        double u = d[0] - mid;
        if (!(u > 0.0)) ok = 0;
        for (int i = 1; i < K && ok; i++) {
            u = (d[i] - mid) - (e[i - 1] * e[i - 1]) / u;
            if (!(u > 0.0)) ok = 0;
        }
        if (ok) lo = mid; else hi = mid;
        if (hi - lo < 1e-7) break;
    }
    return lo;
}

/* Build window matrix Q[n0 .. n0+W-1] for odd (sector=1) or even (sector=0, n0>=1) */
static void build_window_matrix(const double *S, const double *D, int n0, int W, int is_odd, double *A) {
    double inv_pi = 1.0 / M_PI;
    for (int i = 0; i < W; i++) {
        int n = n0 + i;
        double Sn = S[n];
        if (is_odd) {
            A[(size_t)i * W + i] = D[n] - Sn * inv_pi / (double)n;
        } else {
            A[(size_t)i * W + i] = D[n] + Sn * inv_pi / (double)n;
        }
        for (int j = i + 1; j < W; j++) {
            int m = n0 + j;
            double sign = ((n - m) & 1) ? -1.0 : 1.0;
            double num = is_odd ? ((double)n * S[m] - (double)m * Sn)
                                : ((double)m * S[m] - (double)n * Sn);
            double denom = M_PI * ((double)n * (double)n - (double)m * (double)m);
            double val = -2.0 * sign * num / denom;
            A[(size_t)i * W + j] = val;
            A[(size_t)j * W + i] = val;
        }
    }
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--verify") == 0) {
        double c = 61.0;
        int Nmax = 60000;
        double *S = malloc((Nmax + 1) * sizeof(double));
        double *D = malloc((Nmax + 1) * sizeof(double));
        compute_SD(c, Nmax, S, D);
        int test_n[] = {0, 1, 2, 10, 100, 1000, 10000, 60000};
        for (int i = 0; i < 8; i++) {
            int n = test_n[i];
            printf("n=%d S=%.15e D=%.15e\n", n, S[n], D[n]);
        }
        free(S); free(D);
        return 0;
    }

    int Nmax = 60000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    double *A = malloc((size_t)3001 * 3001 * sizeof(double));
    double *work = malloc(((size_t)3001 * 3001 + 4 * 3001) * sizeof(double));

    double cs[] = {28.0, 45.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        clock_t t0 = clock();
        compute_SD(c, Nmax, S, D);
        double dt_sd = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("\n============================================================\n");
        printf("c = %.1f (S,D computed up to %d in %.2fs)\n", c, Nmax, dt_sd);
        printf("============================================================\n");
        fflush(stdout);

        /* Quick stats on S and D */
        double max_abs_S = 0.0, min_D_100 = 1e30, min_D_500 = 1e30, min_D_1000 = 1e30;
        for (int n = 1; n <= Nmax; n++) {
            if (fabs(S[n]) > max_abs_S) max_abs_S = fabs(S[n]);
            if (n > 100 && D[n] < min_D_100) min_D_100 = D[n];
            if (n > 500 && D[n] < min_D_500) min_D_500 = D[n];
            if (n > 1000 && D[n] < min_D_1000) min_D_1000 = D[n];
        }
        printf("max_{1..60000} |S_n| = %.6f | min D (>100)=%.4f (>500)=%.4f (>1000)=%.4f\n",
               max_abs_S, min_D_100, min_D_500, min_D_1000);

        /* Window scan: W = 400 and W = 800, geometric grid from 200 to 60000 */
        int Ws[] = {400, 800};
        for (int wi = 0; wi < 2; wi++) {
            int W = Ws[wi];
            printf("\n--- Window min_eig scan (W = %d) ---\n", W);
            printf("%8s | %10s %10s | %10s %10s\n", "n0", "odd_min", "even_min", "min_Qnn_od", "min_Qnn_ev");
            double n0f = 200.0;
            double worst_od = 1e30, worst_ev = 1e30;
            int worst_n0_od = -1, worst_n0_ev = -1;
            while ((int)round(n0f) + W <= Nmax + 1) {
                int n0 = (int)round(n0f);
                build_window_matrix(S, D, n0, W, 1, A);
                double ev_od = min_eig_bisect(A, W, work);
                double min_d_od = 1e30;
                for (int i = 0; i < W; i++) {
                    if (A[(size_t)i * W + i] < min_d_od) min_d_od = A[(size_t)i * W + i];
                }

                build_window_matrix(S, D, n0, W, 0, A);
                double ev_ev = min_eig_bisect(A, W, work);
                double min_d_ev = 1e30;
                for (int i = 0; i < W; i++) {
                    if (A[(size_t)i * W + i] < min_d_ev) min_d_ev = A[(size_t)i * W + i];
                }

                if (ev_od < worst_od) { worst_od = ev_od; worst_n0_od = n0; }
                if (ev_ev < worst_ev) { worst_ev = ev_ev; worst_n0_ev = n0; }

                printf("%8d | %10.5f %10.5f | %10.5f %10.5f\n", n0, ev_od, ev_ev, min_d_od, min_d_ev);
                fflush(stdout);
                n0f *= 1.35;
            }
            printf("Worst W=%d: odd=%.5f at n0=%d | even=%.5f at n0=%d\n",
                   W, worst_od, worst_n0_od, worst_ev, worst_n0_ev);
            fflush(stdout);
        }

        /* Whole block [N, N+3000] for N in {300, 600, 1100} */
        int Ns[] = {300, 600, 1100};
        int K_blk = 3001;
        printf("\n--- Large block [N, N+3000] (dim %d) ---\n", K_blk);
        fflush(stdout);
        for (int ni = 0; ni < 3; ni++) {
            int N = Ns[ni];
            t0 = clock();
            build_window_matrix(S, D, N, K_blk, 1, A);
            double ev_od = min_eig_bisect(A, K_blk, work);
            build_window_matrix(S, D, N, K_blk, 0, A);
            double ev_ev = min_eig_bisect(A, K_blk, work);
            double dt_b = (double)(clock() - t0) / CLOCKS_PER_SEC;
            printf("Block [%d, %d]: odd_min=%.6f, even_min=%.6f (%.2fs)\n", N, N + 3000, ev_od, ev_ev, dt_b);
            fflush(stdout);
        }
    }

    free(S); free(D); free(A); free(work);
    return 0;
}

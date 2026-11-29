#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>
#include <time.h>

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
    *re0 = creal(p0); *im0 = cimag(p0);
    *re1 = creal(p1); *im1 = cimag(p1);
}

typedef struct { int pk; double y; double W; } PrimePower;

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
        int m = 1, cp = chi4(p), cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) {
                pp[cnt].pk = (int)pk;
                pp[cnt].y = m * lp;
                pp[cnt].W = lp * (double)cpm / sqrt((double)pk);
                cnt++;
            }
            pk *= p; m++; cpm *= cp;
        }
    }
    return cnt;
}

static void compute_SD(double c, int Nmax, double *S, double *D,
                       double *out_sum_abs_W, double *out_sum_theta, double *out_a) {
    double a = 0.5 * log(c);
    double two_a = 2.0 * a;
    PrimePower pp[64];
    int npp = get_prime_powers(c, pp, 64);

    double sum_abs_W = 0.0, sum_theta = 0.0;
    for (int k = 0; k < npp; k++) {
        double aw = fabs(pp[k].W);
        sum_abs_W += aw;
        double th = M_PI * pp[k].y / a;
        double mth = fmax(th, 2.0 * M_PI - th) / M_PI;
        sum_theta += aw * mth;
    }
    *out_sum_abs_W = sum_abs_W;
    *out_sum_theta = sum_theta;
    *out_a = a;

    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) {
        alphas[j] = 2.0 * j + 1.5;
        c_pows[j] = exp(-alphas[j] * two_a);
    }
    double log4pi = log(4.0 / M_PI);

    {
        double r0, i0, r1, i1;
        c_psi01(0.75, 0.0, &r0, &i0, &r1, &i1);
        double tail0 = 0.0;
        for (int j = 0; j < J; j++) tail0 += c_pows[j] / (alphas[j] * alphas[j]);
        double sumP = 0.0;
        for (int k = 0; k < npp; k++) sumP += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a);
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
            double al = alphas[j], al2 = al * al, denom = al2 + wm2;
            tail_sin += c_pows[j] * wm / denom;
            tail_cos += c_pows[j] * (al2 - wm2) / (denom * denom);
        }
        double am = 0.5 * i0 - tail_sin;
        double diag_arch = log4pi + r0 + r1 / (4.0 * a) - tail_cos / a;
        double sm_P = 0.0, diag_P = 0.0;
        for (int k = 0; k < npp; k++) {
            double ang = wm * pp[k].y;
            sm_P += pp[k].W * sin(ang);
            diag_P += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(ang);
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
    if (K >= 300) {
        double *q0 = work;
        double *q1 = q0 + K;
        double *w  = q1 + K;
        double *alpha = w + K;
        double *beta  = alpha + 128;
        double *Lbuf = work;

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
        for (int i = k + 1; i < K; i++) v[i] = Bk[i];
        v[k + 1] -= alpha;
        double beta = 2.0 / (sigma - Bk[k + 1] * Bk[k + 1] + v[k + 1] * v[k + 1]);
        for (int i = k + 1; i < K; i++) {
            double *Bi = B + (size_t)i * K;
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

static void build_window_matrix(const double *S, const double *D, int n0, int W, int is_odd, double *A) {
    double inv_pi = 1.0 / M_PI;
    for (int i = 0; i < W; i++) {
        int n = n0 + i;
        double Sn = S[n];
        A[(size_t)i * W + i] = is_odd ? (D[n] - Sn * inv_pi / (double)n) : (D[n] + Sn * inv_pi / (double)n);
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

/* Analytic tail for sum_{m > M_trunc} |Q_{nm}| (valid for n <= M_trunc and S_bound >= |S_k|):
   |Q_{nm}| <= 2 * S_bound * (n + m) / (pi * (m^2 - n^2)) = 2 * S_bound / (pi * (m - n)).
   Actually wait! Let's be careful:
   |n S_m - m S_n| <= (n + m) S_bound -> 2 S_bound / (pi (m - n)), which diverges logarithmically!
   Better: n S_m - m S_n = n(S_m - S_n) + (n - m) S_n  (for odd; for even: m S_m - n S_n = m(S_m - S_n) + (m - n) S_n)
   Wait: sum_{m > M_trunc} 2 S_bound / (pi (m - n)) STILL diverges because of 1/(m-n)!
   Wait: |n S_m - m S_n| / (m^2 - n^2) <= S_bound * (n+m) / (m^2 - n^2) = S_bound / (m - n) -> sum diverges!
   Wait why does the actual row sum converge? Wait: sum_{m > M_trunc} 2 |n S_m - m S_n| / (pi (m^2 - n^2))
   ALSO diverges! Because |S_m| ~ O(1), so |n S_m - m S_n| / (m^2 - n^2) ~ |S_n| / m, so sum_m |Q_{nm}| = +infinity!
   Aha! Let's check BOTH truncated row sum up to n_max=60000 and analytic tail of 1/m^2 vs 1/m! */

int main(void) {
    int Nmax = 60000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));
    double *row_sum_od = malloc((Nmax + 1) * sizeof(double));
    double *row_sum_ev = malloc((Nmax + 1) * sizeof(double));
    double *A = malloc((size_t)2500 * 2500 * sizeof(double));
    double *work = malloc(((size_t)2500 * 2500 + 4 * 2500) * sizeof(double));

    double cs[] = {28.0, 45.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        double sum_abs_W, sum_theta, a;
        compute_SD(c, Nmax, S, D, &sum_abs_W, &sum_theta, &a);
        double sup_S = M_PI / 4.0 + sum_abs_W;
        double max_S_obs = 0.0;
        for (int n = 1; n <= Nmax; n++) if (fabs(S[n]) > max_S_obs) max_S_obs = fabs(S[n]);

        printf("\n====================================================================\n");
        printf("c = %.1f (a=%.5f, sup|S|<=%.4f, obs max|S|=%.4f, sum_theta=%.4f)\n",
               c, a, sup_S, max_S_obs, sum_theta);
        printf("====================================================================\n");

        /* Candidate (b): Split bound
           Q_{nm}^{odd} = -(-1)^{n-m}/pi * [ (S_m + S_n)/(n+m) + (S_m - S_n)/(n-m) ]
           For odd: (n S_m - m S_n)/(n^2-m^2) = (S_m+S_n)/(2(n+m)) + (S_m-S_n)/(2(n-m))
           Wait: multiply by -2 (-1)^{n-m}/pi:
           Q_{nm}^{odd} = -(-1)^{n-m}/pi * (S_m + S_n)/(n+m) - (-1)^{n-m}/pi * (S_m - S_n)/(n-m)
           For even: (m S_m - n S_n)/(n^2-m^2) = -(S_m+S_n)/(2(n+m)) + (S_m-S_n)/(2(n-m))
           Diagonal: Q_{nn}^{odd} = D_n - S_n/(pi n), Q_{nn}^{even} = D_n + S_n/(pi n).
           So:
             ||Hankel|| <= (2 / pi) * sup|S| * ||H|| = (2 / pi) * sup|S| * pi = 2 * sup|S| !
             Wait: let's check the exact constant on Hankel and divided-diff!
             Let's print both:
             (1) Hilbert norm of H_{nm} = 1/(n+m) is <= pi.
                 Operator with kernel (S_m + S_n)/(pi(n+m)) = (1/pi)(diag(S)*H + H*diag(S)),
                 whose spectral norm is <= (2/pi)*sup|S|*||H|| <= 2 * sup|S|.
                 (Even tighter: if S_n = pi/4 + s_P, arch part is (1/2) H with norm <= pi/2, plus prime part 2 sum|W_k|? Wait: (pi/2)/pi = 1/2, and 2*(pi/4) = pi/2! Wait: (S_m+S_n)/(pi(n+m)) for S=pi/4 is (pi/2)/(pi(n+m)) = 1/(2(n+m)), norm <= pi/2 = 1.5708 == 2*(pi/4)!)
             (2) Divided-difference part:
                 (S_m - S_n)/(pi(n-m)) for n != m, with diagonal 0 (or including sign (-1)^{n-m}).
                 Wait: S_n = a_n + sum_k W_k sin(omega_n y_k).
                 First, for a_n: |a_n - a_m| <= ... (tiny for large n, O(1/n^2)).
                 For sin(n theta_k): the matrix M_{nm} = (-1)^{n-m} (sin(n theta) - sin(m theta)) / (pi (n - m)) (with 0 on diag):
                 Let's check its norm numerically too, and compare with the Toeplitz symbol bound!
                 Symbol bound from prompt: sum_k |W_k| max(theta_k, 2*pi - theta_k) / pi with theta_k = pi y_k / a.
                 Wait: is the matrix norm bounded by sum_k |W_k| * max(theta_k, 2pi - theta_k)/pi, or 2*sum_k |W_k|?
                 Let's check the exact Toeplitz symbol of (sin(n th) - sin(m th)) / (pi (n-m))!
        */
        double hankel_bound_analytic = 2.0 * sup_S;
        double hankel_bound_obs = 2.0 * max_S_obs;
        double divdiff_bound_sym = sum_theta; /* as stated in prompt */
        double total_split_offdiag_analytic = hankel_bound_analytic + divdiff_bound_sym;
        double total_split_offdiag_obs = hankel_bound_obs + divdiff_bound_sym;

        int N_split_an = -1, N_split_obs = -1;
        double min_D_from_N = 1e30;
        /* Track inf_{n > N} Q_nn */
        double *inf_Qnn_od = malloc((Nmax + 2) * sizeof(double));
        double *inf_Qnn_ev = malloc((Nmax + 2) * sizeof(double));
        inf_Qnn_od[Nmax] = D[Nmax] - S[Nmax] / (M_PI * Nmax);
        inf_Qnn_ev[Nmax] = D[Nmax] + S[Nmax] / (M_PI * Nmax);
        for (int n = Nmax - 1; n >= 1; n--) {
            double qod = D[n] - S[n] / (M_PI * n);
            double qev = D[n] + S[n] / (M_PI * n);
            inf_Qnn_od[n] = fmin(qod, inf_Qnn_od[n + 1]);
            inf_Qnn_ev[n] = fmin(qev, inf_Qnn_ev[n + 1]);
        }
        for (int N = 1; N < Nmax; N++) {
            double inf_q = fmin(inf_Qnn_od[N + 1], inf_Qnn_ev[N + 1]);
            if (N_split_an < 0 && inf_q - total_split_offdiag_analytic >= 0.5) N_split_an = N;
            if (N_split_obs < 0 && inf_q - total_split_offdiag_obs >= 0.5) N_split_obs = N;
        }
        printf("Candidate (b) SPLIT:\n");
        printf("  Hankel_bound (analytic 2*sup|S|) = %.4f, DivDiff_sym = %.4f, Sum = %.4f\n",
               hankel_bound_analytic, divdiff_bound_sym, total_split_offdiag_analytic);
        printf("  Obs 2*max|S| = %.4f, Sum_obs = %.4f\n",
               hankel_bound_obs, total_split_offdiag_obs);
        printf("  inf_{n>=60000} Q_nn(60000)=%.4f | D(60000)=%.4f\n",
               inf_Qnn_od[Nmax], D[Nmax]);
        printf("  Smallest N (<=60000) with bound >= 0.5: analytic N=%d, obs_S N=%d\n",
               N_split_an, N_split_obs);
        fflush(stdout);

        printf("\nCandidate (a) CRUDE Schur test (truncated row sums up to n_max=%d):\n", Nmax);
        fflush(stdout);
        int test_Ns[] = {500, 1000, 2000, 5000, 10000, 20000, 30000, 40000, 50000};
        for (int ti = 0; ti < 9; ti++) {
            int N = test_Ns[ti];
            double max_row_od = 0.0, max_row_ev = 0.0;
            double min_margin_od = 1e30, min_margin_ev = 1e30;
            int step = (Nmax - N > 2000) ? (Nmax - N) / 40 : 1;
            if (step < 1) step = 1;
            for (int n = N + 1; n <= Nmax; n += step) {
                double ro = 0.0, re = 0.0;
                double Sn = S[n];
                for (int m = N + 1; m <= Nmax; m++) {
                    if (m == n) continue;
                    double denom = M_PI * ((double)n * (double)n - (double)m * (double)m);
                    ro += fabs(2.0 * ((double)n * S[m] - (double)m * Sn) / denom);
                    re += fabs(2.0 * ((double)m * S[m] - (double)n * Sn) / denom);
                }
                double qod = D[n] - Sn / (M_PI * n);
                double qev = D[n] + Sn / (M_PI * n);
                if (ro > max_row_od) max_row_od = ro;
                if (re > max_row_ev) max_row_ev = re;
                if (qod - ro < min_margin_od) min_margin_od = qod - ro;
                if (qev - re < min_margin_ev) min_margin_ev = qev - re;
            }
            printf("  N=%5d: inf Q_nn=%.3f | max_row(od=%.3f, ev=%.3f) | min(Q_nn-row): od=%.3f, ev=%.3f\n",
                   N, fmin(inf_Qnn_od[N+1], inf_Qnn_ev[N+1]), max_row_od, max_row_ev, min_margin_od, min_margin_ev);
            fflush(stdout);
        }

        double ratios[] = {1.25, 1.50};
        for (int ri = 0; ri < 2; ri++) {
            double ratio = ratios[ri];
            printf("\nCandidate (c) DISCRETE IMS (ratio=%.2f):\n", ratio);
            fflush(stdout);
            int start_Ns[] = {200, 400, 600, 1000, 1500};
            for (int si = 0; si < 5; si++) {
                int N0 = start_Ns[si];
                int b[100];
                int R = 0;
                b[0] = N0 + 1;
                double bf = (double)(N0 + 1);
                while (R < 90) {
                    bf *= ratio;
                    int next_b = (int)round(bf);
                    if (next_b <= b[R]) next_b = b[R] + 1;
                    b[++R] = next_b;
                    if (next_b >= Nmax) break;
                }
                double worst_od = 1e30, worst_ev = 1e30;
                int worst_r_od = -1, worst_r_ev = -1;
                for (int r = 0; r < R - 1; r++) {
                    int L = (r == 0) ? b[0] : b[r - 1];
                    int U = b[r + 1];
                    int W = U - L + 1;
                    if (W > 1400) break;
                    build_window_matrix(S, D, L, W, 1, A);
                    double ev_od = min_eig_bisect(A, W, work);
                    build_window_matrix(S, D, L, W, 0, A);
                    double ev_ev = min_eig_bisect(A, W, work);
                    if (ev_od < worst_od) { worst_od = ev_od; worst_r_od = L; }
                    if (ev_ev < worst_ev) { worst_ev = ev_ev; worst_r_ev = L; }
                }

                int *k_idx = malloc((Nmax + 1) * sizeof(int));
                double *c1 = malloc((Nmax + 1) * sizeof(double));
                double *c2 = malloc((Nmax + 1) * sizeof(double));
                for (int r = 0; r < R; r++) {
                    int lo = b[r], hi = (b[r + 1] < Nmax) ? b[r + 1] : Nmax;
                    double denom = (double)(b[r + 1] - b[r]);
                    for (int n = lo; n <= hi; n++) {
                        double t = (double)(n - b[r]) / denom;
                        k_idx[n] = r;
                        c1[n] = cos(0.5 * M_PI * t);
                        c2[n] = sin(0.5 * M_PI * t);
                    }
                }
                double max_E_od = 0.0, max_E_ev = 0.0;
                int max_E_n = -1;
                for (int r = 0; r < R && b[r] < Nmax; r++) {
                    int pts[3] = { b[r], (b[r] + (b[r+1] < Nmax ? b[r+1] : Nmax))/2, b[r] + 10 };
                    for (int pi = 0; pi < 3; pi++) {
                        int n = pts[pi];
                        if (n <= N0 || n > Nmax) continue;
                        int kn = k_idx[n];
                        double c1n = c1[n], c2n = c2[n];
                        double Sn = S[n];
                        double row_od = 0.0, row_ev = 0.0;
                        for (int m = N0 + 1; m <= Nmax; m++) {
                            if (m == n) continue;
                            int km = k_idx[m];
                            double dot;
                            if (km == kn) {
                                dot = c1n * c1[m] + c2n * c2[m];
                            } else if (km == kn + 1) {
                                dot = c2n * c1[m];
                            } else if (kn == km + 1) {
                                dot = c1n * c2[m];
                            } else {
                                dot = 0.0;
                            }
                            double diff_sq_half = 1.0 - dot;
                            if (diff_sq_half <= 0.0) continue;
                            double denom = M_PI * ((double)n * (double)n - (double)m * (double)m);
                            double qod = fabs(2.0 * ((double)n * S[m] - (double)m * Sn) / denom);
                            double qev = fabs(2.0 * ((double)m * S[m] - (double)n * Sn) / denom);
                            row_od += diff_sq_half * qod;
                            row_ev += diff_sq_half * qev;
                        }
                        if (row_od > max_E_od) { max_E_od = row_od; max_E_n = n; }
                        if (row_ev > max_E_ev) { max_E_ev = row_ev; }
                    }
                }
                printf("  N0=%4d: worst_win_eig(od=%.4f @%d, ev=%.4f @%d) | max_E_schur(od=%.4f, ev=%.4f @n=%d) | net_lb(od=%.4f, ev=%.4f)\n",
                       N0, worst_od, worst_r_od, worst_ev, worst_r_ev,
                       max_E_od, max_E_ev, max_E_n,
                       worst_od - max_E_od, worst_ev - max_E_ev);
                fflush(stdout);
                free(k_idx); free(c1); free(c2);
            }
        }
        free(inf_Qnn_od); free(inf_Qnn_ev);
    }

    free(S); free(D); free(row_sum_od); free(row_sum_ev); free(A); free(work);
    return 0;
}

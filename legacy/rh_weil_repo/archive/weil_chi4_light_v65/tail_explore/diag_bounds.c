#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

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

/* Measure operator norm of E_ims via power iteration on [N0+1, M_hi] and check why max_E_schur was huge! */
int main(void) {
    int Nmax = 60000;
    double *S = malloc((Nmax + 1) * sizeof(double));
    double *D = malloc((Nmax + 1) * sizeof(double));

    double cs[] = {28.0, 45.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        double sum_abs_W, sum_theta, a;
        compute_SD(c, Nmax, S, D, &sum_abs_W, &sum_theta, &a);
        printf("\n=== c = %.1f ===\n", c);

        /* 1. Check where split bound crosses 0.5 using asymptotic D_n ~ log(n) + const! */
        double min_D_above_10k = 1e30;
        for (int n = 10000; n <= Nmax; n++) if (D[n] < min_D_above_10k) min_D_above_10k = D[n];
        /* Note: D_n = log(pi n / (2a)) + log(4/pi) - sum_k 2 W_k (1-y_k/(2a)) cos(...) = log(2n/a) - diag_P(n) */
        double sum_diag_P_abs = 0.0;
        PrimePower pp[64];
        int npp = get_prime_powers(c, pp, 64);
        for (int k = 0; k < npp; k++) sum_diag_P_abs += 2.0 * fabs(pp[k].W) * (1.0 - pp[k].y / (2.0 * a));
        double split_thresh = 2.0 * (M_PI / 4.0 + sum_abs_W) + sum_theta + 0.5;
        double N_est_split = 0.5 * a * exp(split_thresh + sum_diag_P_abs);
        printf("  Asymptotic split crossover (inf D_n >= %.2f): log(n) >= %.2f -> N ~ %.3e\n",
               split_thresh, split_thresh + sum_diag_P_abs - log(2.0 / a), N_est_split);

        /* 2. Check IMS error matrix E on [N0+1, 20000]:
           Compare (a) E_schur(near: |km - kn| <= 1) vs E_schur(far: |km - kn| >= 2),
           and (b) actual spectral norm ||E||_2 via power iteration on [N0+1, 8000]! */
        int N0 = 1000;
        double ratio = 1.50;
        int b[100], R = 0;
        b[0] = N0 + 1;
        double bf = (double)(N0 + 1);
        while (R < 90) {
            bf *= ratio;
            int nb = (int)round(bf);
            if (nb <= b[R]) nb = b[R] + 1;
            b[++R] = nb;
            if (nb >= Nmax) break;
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
        /* Check near vs far Schur contributions at n = b[1], b[2], b[3], b[4] */
        for (int r = 1; r <= 4; r++) {
            int n = b[r];
            int kn = k_idx[n];
            double c1n = c1[n], c2n = c2[n], Sn = S[n];
            double near_od = 0, far_od = 0, near_ev = 0, far_ev = 0;
            for (int m = N0 + 1; m <= Nmax; m++) {
                if (m == n) continue;
                int km = k_idx[m];
                double dot = 0.0;
                if (km == kn) dot = c1n * c1[m] + c2n * c2[m];
                else if (km == kn + 1) dot = c2n * c1[m];
                else if (kn == km + 1) dot = c1n * c2[m];
                double dsh = 1.0 - dot;
                if (dsh <= 0.0) continue;
                double denom = M_PI * ((double)n * (double)n - (double)m * (double)m);
                double qod = fabs(2.0 * ((double)n * S[m] - (double)m * Sn) / denom);
                double qev = fabs(2.0 * ((double)m * S[m] - (double)n * Sn) / denom);
                if (abs(km - kn) <= 1) { near_od += dsh * qod; near_ev += dsh * qev; }
                else { far_od += dsh * qod; far_ev += dsh * qev; }
            }
            printf("  IMS breakdown @n=%d (S_n=%.3f): odd(near=%.3f, far=%.3f) | even(near=%.3f, far=%.3f)\n",
                   n, Sn, near_od, far_od, near_ev, far_ev);
        }

        /* 3. Also check Schur test WITH weighted vector w_n? No, first check actual ||E||_2 (with signs!) on [1001, 6000]! */
        int M_hi = 6000;
        int dim = M_hi - N0;
        double *v = malloc(dim * sizeof(double));
        double *w = malloc(dim * sizeof(double));
        for (int is_odd = 1; is_odd >= 0; is_odd--) {
            for (int i = 0; i < dim; i++) v[i] = sin(0.37 * (i + 1)) + 0.5 * cos(1.13 * (i + 1));
            double rq = 0.0;
            for (int it = 0; it < 20; it++) {
                double nrm = 0.0;
                for (int i = 0; i < dim; i++) nrm += v[i] * v[i];
                nrm = 1.0 / sqrt(nrm);
                for (int i = 0; i < dim; i++) v[i] *= nrm;
                for (int i = 0; i < dim; i++) {
                    int n = N0 + 1 + i;
                    int kn = k_idx[n];
                    double c1n = c1[n], c2n = c2[n], Sn = S[n];
                    double sum = 0.0;
                    for (int j = 0; j < dim; j++) {
                        if (j == i) continue;
                        int m = N0 + 1 + j;
                        int km = k_idx[m];
                        double dot = 0.0;
                        if (km == kn) dot = c1n * c1[m] + c2n * c2[m];
                        else if (km == kn + 1) dot = c2n * c1[m];
                        else if (kn == km + 1) dot = c1n * c2[m];
                        double dsh = 1.0 - dot;
                        if (dsh <= 0.0) continue;
                        double sign = ((n - m) & 1) ? -1.0 : 1.0;
                        double num = is_odd ? ((double)n * S[m] - (double)m * Sn)
                                            : ((double)m * S[m] - (double)n * Sn);
                        double qnm = -2.0 * sign * num / (M_PI * ((double)n * (double)n - (double)m * (double)m));
                        sum += (-dsh * qnm) * v[j];
                    }
                    w[i] = sum;
                }
                rq = 0.0;
                double nrm2 = 0.0;
                for (int i = 0; i < dim; i++) { rq += v[i] * w[i]; nrm2 += w[i] * w[i]; }
                rq = sqrt(nrm2);
                for (int i = 0; i < dim; i++) v[i] = w[i];
            }
            printf("  True ||E||_2 on [1001, 6000] (%s): %.4f\n", is_odd ? "odd" : "even", rq);
        }
        free(v); free(w); free(k_idx); free(c1); free(c2);
    }

    free(S); free(D);
    return 0;
}

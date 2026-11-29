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

typedef struct { int pk; double y; double W; } PrimePower;
static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }

static int get_prime_powers(double c, PrimePower *pp, int max_pp) {
    static const int primes[] = {3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71};
    int cnt = 0;
    for (int i = 0; i < (int)(sizeof(primes)/sizeof(primes[0])); i++) {
        int p = primes[i];
        if ((double)p > c) break;
        double lp = log((double)p);
        long long pk = p;
        int m = 1, cp = chi4(p), cpm = cp;
        while ((double)pk <= c) {
            if (cnt < max_pp) {
                pp[cnt].pk = (int)pk; pp[cnt].y = m * lp; pp[cnt].W = lp * (double)cpm / sqrt((double)pk);
                cnt++;
            }
            pk *= p; m++; cpm *= cp;
        }
    }
    return cnt;
}

static void compute_SD(double c, int Nmax, int include_primes, double *S, double *D, double *a_out) {
    double a = 0.5 * log(c), two_a = 2.0 * a;
    *a_out = a;
    PrimePower pp[64];
    int npp = include_primes ? get_prime_powers(c, pp, 64) : 0;
    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) { alphas[j] = 2.0 * j + 1.5; c_pows[j] = exp(-alphas[j] * two_a); }
    double log4pi = log(4.0 / M_PI);

    double r0, i0, r1, i1;
    c_psi01(0.75, 0.0, &r0, &i0, &r1, &i1);
    double tail0 = 0.0;
    for (int j = 0; j < J; j++) tail0 += c_pows[j] / (alphas[j] * alphas[j]);
    double sumP = 0.0;
    for (int k = 0; k < npp; k++) sumP += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a);
    S[0] = 0.0;
    D[0] = log4pi + r0 + r1 / (4.0 * a) - tail0 / a - sumP;

    for (int m = 1; m <= Nmax; m++) {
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
        for (int k = 0; k < npp; k++) {
            double ang = wm * pp[k].y;
            sm_P += pp[k].W * sin(ang);
            diag_P += 2.0 * pp[k].W * (1.0 - pp[k].y / two_a) * cos(ang);
        }
        S[m] = am + sm_P;
        D[m] = diag_arch - diag_P;
    }
}

static double Q_elem(const double *S, const double *D, int is_odd, int n, int m) {
    if (is_odd) {
        if (n == m) return D[n] - S[n] / (M_PI * n);
        double sign = ((n - m) & 1) ? -1.0 : 1.0;
        return -2.0 * sign * ((double)n * S[m] - (double)m * S[n]) / (M_PI * ((double)n * n - (double)m * m));
    } else {
        if (n == 0 && m == 0) return D[0];
        if (n == 0) {
            double sign = (m & 1) ? -1.0 : 1.0;
            return -sign * sqrt(2.0) * S[m] / (M_PI * m);
        }
        if (m == 0) {
            double sign = (n & 1) ? -1.0 : 1.0;
            return -sign * sqrt(2.0) * S[n] / (M_PI * n);
        }
        if (n == m) return D[n] + S[n] / (M_PI * n);
        double sign = ((n - m) & 1) ? -1.0 : 1.0;
        return -2.0 * sign * ((double)m * S[m] - (double)n * S[n]) / (M_PI * ((double)n * n - (double)m * m));
    }
}

/* Basis functions on [-a, a]:
   odd:  phi_n(t) = sin(n * pi * t / a) / sqrt(a)  (or sqrt(1/a))
   even: phi_0(t) = 1 / sqrt(2*a),  phi_n(t) = cos(n * pi * t / a) / sqrt(a)
   Test exact analytical integral for <T_a phi_m, phi_n> AND direct Gauss-Legendre / Simpson quadrature!
   Here we use high-order composite Gauss-Legendre (16-point per subinterval, 200 subintervals on [-a, a])
   for direct numerical quadrature of
   <T_a phi_m, phi_n> = sum_k W_k [ int_{-a+y_k}^{a} phi_m(t - y_k) phi_n(t) dt + int_{-a}^{a-y_k} phi_m(t + y_k) phi_n(t) dt ]
*/
static double eval_phi(int is_odd, int n, double t, double a) {
    if (is_odd) {
        return sin(n * M_PI * t / a) / sqrt(a);
    } else {
        if (n == 0) return 1.0 / sqrt(2.0 * a);
        return cos(n * M_PI * t / a) / sqrt(a);
    }
}

/* 8-point Gauss-Legendre on [-1, 1] */
static const double gl_x[8] = {
    -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
     0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623
};
static const double gl_w[8] = {
    0.10122853629037626, 0.22238103445337447, 0.31370664587788729, 0.36268378337836198,
    0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626
};

static double integrate_prod(int is_odd, int m, int n, double y, double x0, double x1, double a, int nsub) {
    /* int_{x0}^{x1} phi_m(t + y) * phi_n(t) dt */
    if (x1 <= x0) return 0.0;
    double h = (x1 - x0) / nsub;
    double sum = 0.0;
    for (int s = 0; s < nsub; s++) {
        double lo = x0 + s * h;
        double mid = lo + 0.5 * h;
        double half = 0.5 * h;
        for (int g = 0; g < 8; g++) {
            double t = mid + half * gl_x[g];
            sum += gl_w[g] * eval_phi(is_odd, m, t + y, a) * eval_phi(is_odd, n, t, a);
        }
    }
    return sum * 0.5 * h;
}

static double quad_Ta(double c, int is_odd, int n, int m) {
    double a = 0.5 * log(c);
    PrimePower pp[64];
    int npp = get_prime_powers(c, pp, 64);
    int nsub = 400; /* 3200 GL points per integral */
    double total = 0.0;
    for (int k = 0; k < npp; k++) {
        double y = pp[k].y;
        double W = pp[k].W;
        if (y >= 2.0 * a) continue;
        /* (U_y phi_m)(t) = phi_m(t - y), valid when t - y in [-a, a], i.e., t in [-a + y, a] */
        double i1 = integrate_prod(is_odd, m, n, -y, -a + y, a, a, nsub);
        /* (U_y^* phi_m)(t) = phi_m(t + y), valid when t + y in [-a, a], i.e., t in [-a, a - y] */
        double i2 = integrate_prod(is_odd, m, n, +y, -a, a - y, a, nsub);
        total += W * (i1 + i2);
    }
    return total;
}

int main(void) {
    double cs[] = {28.0, 61.0};
    int pairs[][2] = { {0, 0}, {0, 5}, {5, 5}, {5, 8}, {40, 41}, {300, 317} };
    int npairs = 6;
    int Nmax = 350;
    double *S_full = malloc((Nmax + 1) * sizeof(double));
    double *D_full = malloc((Nmax + 1) * sizeof(double));
    double *S_arch = malloc((Nmax + 1) * sizeof(double));
    double *D_arch = malloc((Nmax + 1) * sizeof(double));

    for (int ci = 0; ci < 2; ci++) {
        double c = cs[ci], a;
        compute_SD(c, Nmax, 1, S_full, D_full, &a);
        compute_SD(c, Nmax, 0, S_arch, D_arch, &a);
        printf("=== c = %.1f (a = %.8f) ===\n", c, a);
        for (int is_odd = 1; is_odd >= 0; is_odd--) {
            printf("Sector: %s\n", is_odd ? "ODD" : "EVEN");
            printf("%8s | %18s | %18s | %12s | %12s\n",
                   "(n,m)", "dQ = Qfull - Qarch", "-<Ta phi_m, phi_n>", "diff(dQ+Ta)", "ratio(-dQ/Ta)");
            for (int pi = 0; pi < npairs; pi++) {
                int n = pairs[pi][0], m = pairs[pi][1];
                if (is_odd && (n == 0 || m == 0)) continue;
                double qf = Q_elem(S_full, D_full, is_odd, n, m);
                double qa = Q_elem(S_arch, D_arch, is_odd, n, m);
                double dQ = qf - qa;
                double Ta = quad_Ta(c, is_odd, n, m);
                double diff = dQ + Ta;
                double ratio = (fabs(Ta) > 1e-15) ? (-dQ / Ta) : NAN;
                printf("(%3d,%3d) | %18.12f | %18.12f | %12.4e | %12.9f\n",
                       n, m, dQ, -Ta, diff, ratio);
            }
        }
    }
    free(S_full); free(D_full); free(S_arch); free(D_arch);
    return 0;
}

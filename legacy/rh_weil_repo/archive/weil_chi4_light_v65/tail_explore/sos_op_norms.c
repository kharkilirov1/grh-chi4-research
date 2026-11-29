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

static void c_psi01(double x, double y, double *re0, double *im0, double *re1, double *im1) {
    static const double B2k[] = {
        1.0/6.0, -1.0/30.0, 1.0/42.0, -1.0/30.0, 5.0/66.0, -691.0/2730.0, 7.0/6.0
    };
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

/* Let's test if B^* Q_c B or another factorization has clean structure when we discretize
   both A_c and P_c on a spatial grid OR in Fourier modes!
   Wait: on the spatial grid N = 400:
   Let's check the operator norms of B, B^{-1}, [M_t, B], [M_t, B^{-1}], and
   compare:
   1. Direct Q_c = A_c - P_c
   2. B^* Q_c B = B^* A_c B + B^* [M_t, B] + [M_t, B]^* B
   3. B^{-1} Q_c (B^{-1})^* = B^{-1} A_c (B^{-1})^* - [M_t, B^{-1}] (B^{-1})^* - B^{-1} [M_t, B^{-1}]^*
   4. Resolvent-like / regularized Cayley:
      Suppose we take (I + alpha B) or (A_c + s I)^{-1/2} P_c (A_c + s I)^{-1/2} !
      Wait: what about:
      In Q_c = A_c - P_c:
      Remember earlier we found:
        P_c^+ = B M_t B^{-1} - M_t = - [M_t, B] B^{-1} = B [M_t, B^{-1}] !
      Wait: what is the commutator of M_t with A_c?!
      Does [M_t, A_c] simplify?!
      Wait: on R, A_c has symbol D_arch(xi) = log(4/pi) + Re psi(3/4 + i xi/2).
      And M_t = i d/dxi!
      So on R:
        [M_t, A_c] has symbol i * d/dxi (Re psi(3/4 + i xi/2)) = -1/2 Im psi'(3/4 + i xi/2) !!
      Wait: Im psi'(3/4 + i xi/2) ~ -1/xi for large xi -> 0!!
      Whereas on R, [M_t, B] B^{-1} = - P_c^+ = - sum Lambda(n) chi4(n) n^{-1/2 - i xi}, which does NOT decay as xi -> infty!!
*/
int main(void) {
    /* Let's check exact norm of B, B^{-1}, [M_t, B], [M_t, B^{-1}] on the spatial grid N=1200! */
    double cs[] = {14.0, 28.0, 61.0};
    int N = 800;
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci], a = 0.5 * log(c), two_a = 2.0 * a;
        double h = two_a / N;
        int c_int = (int)floor(c);

        double *B = calloc((size_t)N * N, sizeof(double));
        double *Binv = calloc((size_t)N * N, sizeof(double));
        double *DB = calloc((size_t)N * N, sizeof(double));
        double *P = calloc((size_t)N * N, sizeof(double));

        for (int n = 1; n <= c_int; n += 2) {
            int ch = chi4(n), mu = mobius(n);
            double lam = von_mangoldt(n);
            double y = log((double)n);
            double cb_inv = ch / sqrt((double)n), cb = mu * cb_inv, cp = lam * cb_inv;
            double cdb = cb * y;
            double shift = y / h;
            int k0 = (int)floor(shift);
            double frac = shift - k0;
            for (int i = 0; i < N; i++) {
                int j1 = i - k0, j2 = i - k0 - 1;
                if (j1 >= 0 && j1 < N) {
                    B[(size_t)i*N + j1] += cb * (1.0 - frac);
                    Binv[(size_t)i*N + j1] += cb_inv * (1.0 - frac);
                    DB[(size_t)i*N + j1] += cdb * (1.0 - frac);
                    if (cp != 0.0) {
                        P[(size_t)i*N + j1] += cp * (1.0 - frac);
                        P[(size_t)j1*N + i] += cp * (1.0 - frac);
                    }
                }
                if (j2 >= 0 && j2 < N) {
                    B[(size_t)i*N + j2] += cb * frac;
                    Binv[(size_t)i*N + j2] += cb_inv * frac;
                    DB[(size_t)i*N + j2] += cdb * frac;
                    if (cp != 0.0) {
                        P[(size_t)i*N + j2] += cp * frac;
                        P[(size_t)j2*N + i] += cp * frac;
                    }
                }
            }
        }
        /* Power iteration for ||M||_2 = sqrt(max_eig(M^T M)) */
        double *v = malloc(N * sizeof(double)), *w = malloc(N * sizeof(double)), *u = malloc(N * sizeof(double));
        double norms[4];
        const double *mats[4] = {B, Binv, DB, P};
        for (int m = 0; m < 4; m++) {
            const double *M = mats[m];
            for (int i = 0; i < N; i++) v[i] = cos(0.73 * i) + 0.5 * sin(1.19 * i);
            double nrm = 0;
            for (int it = 0; it < 40; it++) {
                double s = 0; for (int i = 0; i < N; i++) s += v[i]*v[i]; s = 1.0/sqrt(s);
                for (int i = 0; i < N; i++) v[i] *= s;
                for (int i = 0; i < N; i++) {
                    double acc = 0; const double *Mi = M + (size_t)i*N;
                    for (int j = 0; j < N; j++) acc += Mi[j]*v[j];
                    w[i] = acc;
                }
                for (int j = 0; j < N; j++) {
                    double acc = 0;
                    for (int i = 0; i < N; i++) acc += M[(size_t)i*N + j]*w[i];
                    u[j] = acc;
                }
                nrm = 0; for (int i = 0; i < N; i++) nrm += u[i]*u[i]; nrm = sqrt(sqrt(nrm));
                /* Wait: u = M^T M v, so ||M|| = sqrt(max_eig(M^T M)) = sqrt(||u||) after normalizing v! */
                double unrm = 0; for (int i = 0; i < N; i++) unrm += u[i]*u[i];
                nrm = sqrt(sqrt(unrm));
                for (int i = 0; i < N; i++) v[i] = u[i];
            }
            norms[m] = nrm;
        }
        printf("c=%.1f (grid N=%d): ||B||=%.4f, ||B^-1||=%.4f, ||[Mt,B]||=%.4f, ||P_c||=%.4f\n",
               c, N, norms[0], norms[1], norms[2], norms[3]);
        free(B); free(Binv); free(DB); free(P); free(v); free(w); free(u);
    }
    return 0;
}

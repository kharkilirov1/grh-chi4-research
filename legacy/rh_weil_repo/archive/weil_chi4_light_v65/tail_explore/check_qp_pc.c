#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

static int chi4(int n) { return ((n & 1) == 0) ? 0 : ((n % 4 == 1) ? 1 : -1); }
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
    if (kr == 0) norm /= sqrt(2.0);
    if (kc == 0) norm /= sqrt(2.0);
    double wc = kc * M_PI / a, wr = kr * M_PI / a;
    #define INT_COS(A, B) ( (fabs(A) < 1e-13) ? (L * cos(B)) : (2.0 * sin((A)*halfL) * cos((A)*mid + (B)) / (A)) )
    #define INT_SIN(A, B) ( (fabs(A) < 1e-13) ? (L * sin(B)) : (2.0 * sin((A)*halfL) * sin((A)*mid + (B)) / (A)) )
    double val = 0.0;
    if (!is_odd_c && !is_odd_r) {
        /* cos(wc*(t-y)) * cos(wr*t) */
        val = 0.5 * (INT_COS(wc + wr, -wc * y) + INT_COS(wc - wr, -wc * y));
    } else if (!is_odd_c && is_odd_r) {
        /* cos(wc*(t-y)) * sin(wr*t) = 0.5 * (sin((wr+wc)*t - wc*y) + sin((wr-wc)*t + wc*y)) */
        val = 0.5 * (INT_SIN(wr + wc, -wc * y) + INT_SIN(wr - wc, +wc * y));
    } else if (is_odd_c && !is_odd_r) {
        /* sin(wc*(t-y)) * cos(wr*t) = 0.5 * (sin((wc+wr)*t - wc*y) + sin((wc-wr)*t - wc*y)) */
        val = 0.5 * (INT_SIN(wc + wr, -wc * y) + INT_SIN(wc - wr, -wc * y));
    } else {
        /* sin(wc*(t-y)) * sin(wr*t) = 0.5 * (cos((wc-wr)*t - wc*y) - cos((wc+wr)*t - wc*y)) */
        val = 0.5 * (INT_COS(wc - wr, -wc * y) - INT_COS(wc + wr, -wc * y));
    }
    return norm * val;
}

int main(void) {
    double c = 28.0;
    double a = 0.5 * log(c), two_a = 2.0 * a;
    int M = 5;
    int N = 2 * M + 1;
    int c_int = (int)floor(c);

    double SP[10] = {0}, DP[10] = {0};
    for (int n = 3; n <= c_int; n += 2) {
        double lam = von_mangoldt(n);
        if (lam == 0.0) continue;
        double W = lam * chi4(n) / sqrt((double)n);
        double y = log((double)n);
        DP[0] += -2.0 * W * (1.0 - y / two_a);
        for (int m = 1; m <= M; m++) {
            double wm = m * M_PI / a;
            SP[m] += W * sin(wm * y);
            DP[m] += -2.0 * W * (1.0 - y / two_a) * cos(wm * y);
        }
    }

    double max_diff_no0 = 0.0;
    for (int i = 0; i < N; i++) {
        for (int j = i; j < N; j++) {
            double pc = 0.0;
            for (int n = 3; n <= c_int; n += 2) {
                double lam = von_mangoldt(n);
                if (lam == 0.0) continue;
                double W = lam * chi4(n) / sqrt((double)n);
                pc += W * (exact_Tn_elem(n, a, M, i, j) + exact_Tn_elem(n, a, M, j, i));
            }
            double qdiff = 0.0;
            if (i <= M && j <= M) {
                if (i == 0 && j == 0) qdiff = DP[0];
                else if (i == 0) {
                    /* Note: with phi_0 = -1/sqrt(2a) (or +1/sqrt(2a) flipped), Q_0j matches -Pc!
                       With +1/sqrt(2a), cert_chain has -(-1)^j sqrt(2) S_j/(pi j), while -Pc has +(-1)^j sqrt(2) S_j/(pi j). */
                    double sgn = (j & 1) ? -1.0 : 1.0;
                    qdiff = +sgn * sqrt(2.0) * SP[j] / (M_PI * j);
                } else if (i == j) {
                    qdiff = DP[i] + SP[i] / (M_PI * i);
                } else {
                    double sgn = ((i - j) & 1) ? -1.0 : 1.0;
                    qdiff = -2.0 * sgn * (j * SP[j] - i * SP[i]) / (M_PI * (i * i - j * j));
                }
            } else if (i > M && j > M) {
                int ni = i - M, mj = j - M;
                if (ni == mj) qdiff = DP[ni] - SP[ni] / (M_PI * ni);
                else {
                    double sgn = ((ni - mj) & 1) ? -1.0 : 1.0;
                    qdiff = -2.0 * sgn * (ni * SP[mj] - mj * SP[ni]) / (M_PI * (ni * ni - mj * mj));
                }
            } else {
                qdiff = 0.0;
            }
            double d = fabs(qdiff + pc);
            if (d > max_diff_no0) max_diff_no0 = d;
            if (d > 1e-12) {
                printf("MISMATCH (%d, %d): Q_prime=%.10f, -Pc=%.10f, diff=%.3e\n",
                       i, j, qdiff, -pc, qdiff + pc);
            }
        }
    }
    printf("Max |Q_prime + Pc| over ALL (i,j) in %dx%d (with phi_0 = -1/sqrt(2a) convention in cert_chain): %.3e\n",
           N, N, max_diff_no0);
    return 0;
}

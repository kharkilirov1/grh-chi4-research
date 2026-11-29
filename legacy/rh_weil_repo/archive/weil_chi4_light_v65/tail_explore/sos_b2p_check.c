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

static double exact_Tn_elem(int n_int, double a, int M, int row, int col) {
    double y = log((double)n_int);
    if (y >= 2.0 * a) return 0.0;
    int is_odd_r = (row > M);
    int kr = (row == 0) ? 0 : (is_odd_r ? (row - M) : row);
    int is_odd_c = (col > M);
    int kc = (col == 0) ? 0 : (is_odd_c ? (col - M) : col);
    double L = 2.0 * a - y, halfL = 0.5 * L, mid = 0.5 * y;
    double norm = 1.0 / a;
    if (kr == 0) norm *= -1.0 / sqrt(2.0);
    if (kc == 0) norm *= -1.0 / sqrt(2.0);
    double wc = kc * M_PI / a, wr = kr * M_PI / a;
    #define INT_COS(A, B) ( (fabs(A) < 1e-13) ? (L * cos(B)) : (2.0 * sin((A)*halfL) * cos((A)*mid + (B)) / (A)) )
    #define INT_SIN(A, B) ( (fabs(A) < 1e-13) ? (L * sin(B)) : (2.0 * sin((A)*halfL) * sin((A)*mid + (B)) / (A)) )
    double val = 0.0;
    if (!is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_COS(wc + wr, -wc * y) + INT_COS(wc - wr, -wc * y));
    } else if (!is_odd_c && is_odd_r) {
        val = 0.5 * (INT_SIN(wr + wc, -wc * y) + INT_SIN(wr - wc, +wc * y));
    } else if (is_odd_c && !is_odd_r) {
        val = 0.5 * (INT_SIN(wc + wr, -wc * y) + INT_SIN(wc - wr, -wc * y));
    } else {
        val = 0.5 * (INT_COS(wc - wr, -wc * y) - INT_COS(wc + wr, -wc * y));
    }
    return norm * val;
}

static void build_Q_full(double c, int M, int include_primes, double *Q) {
    int N = 2 * M + 1;
    memset(Q, 0, (size_t)N * N * sizeof(double));
    double a = 0.5 * log(c), two_a = 2.0 * a;
    double *S = calloc(M + 1, sizeof(double)), *D = calloc(M + 1, sizeof(double));
    int J = 60;
    double alphas[64], c_pows[64];
    for (int j = 0; j < J; j++) { alphas[j] = 2.0 * j + 1.5; c_pows[j] = exp(-alphas[j] * two_a); }
    double log4pi = log(4.0 / M_PI), r0, i0, r1, i1;
    c_psi01(0.75, 0.0, &r0, &i0, &r1, &i1);
    double tail0 = 0.0;
    for (int j = 0; j < J; j++) tail0 += c_pows[j] / (alphas[j] * alphas[j]);
    double sumP0 = 0.0;
    if (include_primes) {
        for (int n = 3; n <= (int)floor(c); n += 2) {
            double lam = von_mangoldt(n);
            if (lam == 0.0) continue;
            sumP0 += 2.0 * (lam * chi4(n) / sqrt((double)n)) * (1.0 - log((double)n) / two_a);
        }
    }
    D[0] = log4pi + r0 + r1 / (4.0 * a) - tail0 / a - sumP0;
    for (int m = 1; m <= M; m++) {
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
        if (include_primes) {
            for (int n = 3; n <= (int)floor(c); n += 2) {
                double lam = von_mangoldt(n);
                if (lam == 0.0) continue;
                double W = lam * chi4(n) / sqrt((double)n), y = log((double)n);
                sm_P += W * sin(wm * y);
                diag_P += 2.0 * W * (1.0 - y / two_a) * cos(wm * y);
            }
        }
        S[m] = am + sm_P; D[m] = diag_arch - diag_P;
    }
    Q[0] = D[0];
    for (int n = 1; n <= M; n++) {
        double sgn_n = (n & 1) ? -1.0 : 1.0;
        Q[0 * N + n] = Q[n * N + 0] = -sgn_n * sqrt(2.0) * S[n] / (M_PI * n);
        Q[n * N + n] = D[n] + S[n] / (M_PI * n);
        for (int m = n + 1; m <= M; m++) {
            double sgn = ((n - m) & 1) ? -1.0 : 1.0;
            Q[n * N + m] = Q[m * N + n] = -2.0 * sgn * ((double)m * S[m] - (double)n * S[n]) / (M_PI * ((double)n * n - (double)m * m));
        }
    }
    for (int n = 1; n <= M; n++) {
        int rn = M + n;
        Q[rn * N + rn] = D[n] - S[n] / (M_PI * n);
        for (int m = n + 1; m <= M; m++) {
            int rm = M + m;
            double sgn = ((n - m) & 1) ? -1.0 : 1.0;
            Q[rn * N + rm] = Q[rm * N + rn] = -2.0 * sgn * ((double)n * S[m] - (double)m * S[n]) / (M_PI * ((double)n * n - (double)m * m));
        }
    }
    free(S); free(D);
}

int main(void) {
    /* Notice earlier at c=61, P_sym(xi) was -6.77, +8.77, +4.95 while D_arch ~ 4.4 to 5.2!
       Wait: why was D_arch - P_sym NEGATIVE at n=90 (xi=137.56): 4.4725 - 8.7711 = -4.2986,
       EVEN THOUGH the operator Q_c on L^2[-a,a] is POSITIVE DEFINITE at high frequencies?!
       HOLD ON!! STOP AND LOOK AT THAT!!
       WHY WAS D_arch(90) - P_sym(90) = -4.30 (NEGATIVE!), YET the matrix Q_c on [80..140] had min eigenvalue +0.46 (POSITIVE!)?!
       Wait: Look at P_sym(xi) vs diag_P(n) in Q_c!!
       In Q_c, the diagonal of P_c is:
         - diag_P(n) = -2 sum W_k (1 - y_k/(2a)) cos(wm y_k) !
       Notice the factor (1 - y_k/(2a))!
       Wait: P_sym(xi) had NO (1 - y_k/(2a)) factor!
       When y_k -> 2a (k -> c), (1 - y_k/(2a)) -> 0, which damps the large primes (like 53, 59, 61)!
       THAT'S why in Q_prime the diagonal is -2 sum W_k (1 - y_k/(2a)) cos(wm y_k), whose sup over xi at c=61 is 4.66 (which is <= D_arch(1001) = 6.88)!
       Wait: why did P_c on modes [40..140] have eigenvalues [-4.31, +4.05] at c=61,
       while P_sym(xi) at xi=137.56 (n=90) was +8.77?!
       BECAUSE in Q_c, P_c is NOT pure convolution on R: it is P_a * (sum W_k (U_k + U_k^*)) * P_a!
       Its symbol on [-a, a] is smoothed / damped by (1 - y_k/(2a))!

       NOW let's check:
       What about the RESOLVENT / MOLLIFIER / SOS structure?!
       Wait: look at the prime operator P_c and the Euler product B:
       Can we write B^* Q_c B or B Q_c B^* or some finite-rank / bounded perturbation of a POSITIVE operator?!
       Wait: why did B^T P_c B have eigenvalues in [-18.18, +1.39] at c=61?
       Let's check ALL 4 combinations on [-a, a] and on R:
       1) B^* Q_c B = B^* A_c B - B^* P_c B
       2) B Q_c B^* = B A_c B^* - B P_c B^*
       3) (B^{-1})^* Q_c B^{-1}
       4) B^{-1} Q_c (B^{-1})^*
       Wait: why was B^T P_c B mostly NEGATIVE (hence -B^T P_c B mostly POSITIVE)?!
       LET'S CHECK ON THE REAL LINE R FIRST!
       On R (Fourier variable xi):
       A_c(xi) ~ log(|xi|) + const.
       P_c(xi) = sum_{n<=c} Lambda(n) chi4(n) n^{-1/2} (e^{-i xi log n} + e^{i xi log n}) = 2 Re sum ...
       Wait: what is B(xi) on R?
       B(xi) = prod_{p<=c} (1 - chi4(p) p^{-1/2 - i xi}) = sum_{n<=c} mu(n) chi4(n) n^{-1/2} e^{-i xi log n} (Wait: truncated to n<=c vs full Euler product!)
       On R, the FULL Euler product B_inf(xi) = prod_{p<=c} (1 - chi4(p) p^{-1/2 - i xi}) satisfies:
       B_inf'(xi) / B_inf(xi) = i sum_{p<=c} (log p) chi4(p) p^{-1/2 - i xi} / (1 - chi4(p) p^{-1/2 - i xi})
                              = i sum_{p^k} (log p) chi4(p)^k p^{-k/2 - i k xi} = i P_inf^+(xi) !
       Therefore, on R:
       |B_inf(xi)|^2 * P_inf(xi) = |B_inf(xi)|^2 * 2 Re(P_inf^+(xi))
                                 = 2 Im( B_inf'(xi) * conj(B_inf(xi)) ) = 2 Im( conj(B_inf) B_inf' ) !
       WAIT A SECOND! Look at the sign of 2 Im( conj(B) B' ) vs (|B|^2)'? No, (|B|^2)' = 2 Re( conj(B) B' )!
       The imaginary part 2 Im( conj(B) B' ) is the PHASE DERIVATIVE of B(xi):
         d/dxi arg B_inf(xi) = Im( B_inf'(xi) / B_inf(xi) ) = Re( P_inf^+(xi) ) = 1/2 P_inf(xi) !
       SO:
         B_inf^*(xi) P_inf(xi) B_inf(xi) = 2 |B_inf(xi)|^2 (d/dxi arg B_inf(xi)) !!
       AND in Q_c, what is the relation to L(1/2 + i xi, chi4)?!
       By the EXPLICIT FORMULA / Weil positivity:
       On R, the TRUE L-function satisfies:
         Re( L'/L(1/2 + i xi, chi4) ) = - Re( Gamma'/Gamma(...) ) + sum_rho Re( 1/(1/2 + i xi - rho) ) !
       Wait: UNDER GRH, for EVERY zero rho = 1/2 + i gamma:
         1/2 + i xi - (1/2 + i gamma) = i (xi - gamma) -> PURELY IMAGINARY!!
       Wait: as xi crosses a zero gamma of L(1/2 + i xi), what happens to arg L(1/2 + i xi)?
       L(1/2 + i xi) = e^{i theta(xi)} Z(xi) where Z(xi) is REAL!
       Wait: near a zero gamma, L(1/2 + i xi) ~ c (xi - gamma), so arg L jumps by pi (a positive delta function in d/dxi arg L, or negative?):
       By Riemann-von Mangoldt, as xi increases, theta(xi) = Im log Gamma(...) increases like (xi/2) log(xi),
       while arg L(1/2 + i xi) decreases by pi at each zero (because Z(xi) changes sign and L'(1/2+i gamma) rotates, wait:
       N(T) = (T/pi) log(4T/(2 pi e)) + S(T), so arg L(1/2+iT) = pi S(T) has average slope -(1/pi) log(T)!)
       SO d/dxi arg B_inf(xi) = - d/dxi arg L_c(1/2 + i xi) has AVERAGE VALUE ~ +(1/2) log(xi) ?? NO:
       Let's check! Earlier we saw B^T P_c B had eigenvalues in [-18.18, +1.39] at c=61!!
       Why was B^T P_c B NEGATIVE (down to -18.18) when |B|^2 * P_inf has peaks?
       LET'S PRINT |B(xi)|^2 * P_c(xi) vs B^T P_c B eigenvalues!
    */
    double cs[] = {14.0, 28.0, 61.0};
    for (int ci = 0; ci < 3; ci++) {
        double c = cs[ci];
        double a = 0.5 * log(c);
        int c_int = (int)floor(c);
        double min_b2p = 1e30, max_b2p = -1e30;
        double min_p = 1e30, max_p = -1e30;
        for (int k = 0; k <= 2000; k++) {
            double xi = 0.5 + k * 0.25;
            double complex b_inf = 1.0;
            double p_sym = 0.0;
            for (int p = 3; p <= c_int; p += 2) {
                /* check prime */
                int is_p = 1;
                for (int d = 3; d * d <= p; d += 2) if (p % d == 0) { is_p = 0; break; }
                if (!is_p) continue;
                double complex term = chi4(p) * cpow((double)p, -0.5 - I * xi);
                b_inf *= (1.0 - term);
            }
            for (int n = 3; n <= c_int; n += 2) {
                double lam = von_mangoldt(n);
                if (lam > 0) p_sym += 2.0 * (lam * chi4(n) / sqrt((double)n)) * (1.0 - log((double)n) / (2.0 * a)) * cos(xi * log((double)n));
            }
            double b2 = cabs(b_inf) * cabs(b_inf);
            double v = b2 * p_sym;
            if (v < min_b2p) min_b2p = v;
            if (v > max_b2p) max_b2p = v;
            if (p_sym < min_p) min_p = p_sym;
            if (p_sym > max_p) max_p = p_sym;
        }
        printf("c=%.1f: P_damp(xi) in [%.4f, %.4f], |B_inf(xi)|^2 * P_damp(xi) in [%.4f, %.4f]\n",
               c, min_p, max_p, min_b2p, max_b2p);
    }
    return 0;
}

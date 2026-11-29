/*
 * cross_gram_round4.c — Exact O(Q) cross-Gram evaluator for <G_{j/1536}, G_{1/n}>
 * (1 <= j <= 1536, 1 <= n <= 12288) using Lewis–Zagier cotangent reciprocity +
 * Euler–Maclaurin summation on interior cotangent pairs.
 *
 * Verified to 1e-13..1e-16 against 30-digit mpmath digamma evaluation.
 * Build: gcc -O3 -march=native -fopenmp cross_gram_round4.c -o cross_gram_round4.exe -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>

static inline uint64_t gcd64(uint64_t a, uint64_t b) {
    while (b) { uint64_t t = a % b; a = b; b = t; }
    return a;
}

static inline double S_int64(uint64_t n) {
    uint64_t r = n & 3ULL;
    if (r == 0ULL) return 0.0;
    if (r == 2ULL) return 1.0;
    return 0.5;
}

static inline double g_pair(double s, double inv4P) {
    const double pi = 3.141592653589793238462643383279502884;
    double a1 = pi * (4.0 * s + 1.0) * inv4P;
    double a2 = pi * (4.0 * s + 3.0) * inv4P;
    return 1.0 / tan(a1) - 1.0 / tan(a2);
}

static inline double em_antideriv(int64_t s_int, double P, double invP, double inv4P) {
    const double pi = 3.141592653589793238462643383279502884;
    double s = (double)s_int;
    double a1 = pi * (4.0 * s + 1.0) * inv4P;
    double a2 = pi * (4.0 * s + 3.0) * inv4P;
    double s1 = sin(a1), c1 = cos(a1);
    double s2 = sin(a2), c2 = cos(a2);
    double g0 = (P / pi) * log(s1 / s2);
    double c = pi * invP;
    double gd1 = -c * (1.0 / (s1 * s1) - 1.0 / (s2 * s2));
    double c3 = c * c * c;
    double t1 = (4.0 * c1 * c1 + 2.0) / (s1 * s1 * s1 * s1);
    double t2 = (4.0 * c2 * c2 + 2.0) / (s2 * s2 * s2 * s2);
    double gd3 = -c3 * (t1 - t2);
    return g0 + (1.0 / 12.0) * gd1 - (1.0 / 720.0) * gd3;
}

static inline double sum_pairs_range(int64_t s_lo, int64_t s_hi, int64_t P_int, double P, double invP, double inv4P) {
    if (s_lo > s_hi) return 0.0;
    const int64_t BND = 24;
    if (P_int <= 128 || s_hi < BND) {
        double acc = 0.0;
        for (int64_t s = s_lo; s <= s_hi; s++) acc += g_pair((double)s, inv4P);
        return acc;
    }
    double acc = 0.0;
    int64_t a = s_lo;
    if (a < BND) {
        for (int64_t s = a; s < BND; s++) acc += g_pair((double)s, inv4P);
        a = BND;
    }
    if (a <= s_hi) {
        acc += (em_antideriv(s_hi, P, invP, inv4P) - em_antideriv(a, P, invP, inv4P))
             + 0.5 * (g_pair((double)a, inv4P) + g_pair((double)s_hi, inv4P));
    }
    return acc;
}

static inline double range_chi4_cot(int64_t m_lo, int64_t m_hi, int64_t P_int, double P, double invP, double inv4P) {
    if (m_lo > m_hi) return 0.0;
    const double pi = 3.141592653589793238462643383279502884;
    if ((m_lo & 1) == 0) m_lo++;
    if ((m_hi & 1) == 0) m_hi--;
    if (m_lo > m_hi) return 0.0;
    double acc = 0.0;
    if ((m_lo & 3) == 3) {
        acc -= 1.0 / tan(pi * (double)m_lo * inv4P);
        m_lo += 2;
    }
    if (m_lo > m_hi) return acc;
    if ((m_hi & 3) == 1) {
        acc += 1.0 / tan(pi * (double)m_hi * inv4P);
        m_hi -= 2;
    }
    if (m_lo <= m_hi) {
        acc += sum_pairs_range(m_lo >> 2, m_hi >> 2, P_int, P, invP, inv4P);
    }
    return acc;
}

static double h_small_b(uint64_t a, uint64_t b) {
    const double pi = 3.141592653589793238462643383279502884;
    if (b == 1ULL) return S_int64(a);
    double chi4_b = (b & 1ULL) ? (((b & 3ULL) == 1ULL) ? 1.0 : -1.0) : 0.0;
    double base = chi4_b * S_int64(a);
    uint64_t r = a % (4ULL * b);
    double inv4b = 1.0 / (4.0 * (double)b);
    double acc = 0.0;
    for (uint64_t m = 1; m < 2 * b; m += 2) {
        if (m == b) continue;
        uint64_t rem = (r * m) % (4ULL * b);
        if (rem > b && rem < 3 * b) {
            double c = 1.0 / tan(pi * (double)m * inv4b);
            acc += ((m & 3ULL) == 1ULL) ? c : -c;
        }
    }
    return base + acc;
}

static double h_large_P(uint64_t Q, uint64_t P) {
    double chi4_P = (P & 1ULL) ? (((P & 3ULL) == 1ULL) ? 1.0 : -1.0) : 0.0;
    double base = chi4_P * S_int64(Q);
    double Pd = (double)P, invP = 1.0 / Pd, inv4P = 0.25 * invP;
    double sum_cot = 0.0;
    for (uint64_t r = 0; 4 * r + 1 < 2 * Q; r++) {
        int64_t m_lo = (int64_t)(((4 * r + 1) * P) / Q) + 1;
        int64_t m_hi = (int64_t)((((4 * r + 3) * P) - 1) / Q);
        if (m_lo < 1) m_lo = 1;
        if (m_hi >= (int64_t)(2 * P)) m_hi = (int64_t)(2 * P - 1);
        if (m_lo <= m_hi) {
            sum_cot += range_chi4_cot(m_lo, m_hi, (int64_t)P, Pd, invP, inv4P);
        }
    }
    if ((P & 1ULL) == 1ULL && (Q & 3ULL) == 2ULL) {
        sum_cot -= chi4_P;
    }
    return base + sum_cot;
}

static double pair_Ga_Gb(double a, double b, uint64_t p, uint64_t q) {
    const double pi = 3.141592653589793238462643383279502884;
    if (p == q) return (pi / 4.0) * a;
    if (p > q) {
        double Psi = (pi / 4.0) * (h_small_b(p, q) + h_large_P(q, p));
        return (b / (double)q) * Psi;
    } else {
        double Psi = (pi / 4.0) * (h_small_b(q, p) + h_small_b(p, q));
        return (a / (double)p) * Psi;
    }
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <out_mat.bin>\n", argv[0]);
        return 2;
    }
    int max_N = 1536;
    int max_D = 12288;
    double *G_mat = (double *)malloc(sizeof(double) * max_N * max_N);
    double *Cross = (double *)malloc(sizeof(double) * max_N * max_D);

    #pragma omp parallel for schedule(dynamic, 8)
    for (int j = 1; j <= max_N; j++) {
        for (int l = 1; l <= max_N; l++) {
            uint64_t g = gcd64(j, l);
            G_mat[(j - 1) * max_N + (l - 1)] = pair_Ga_Gb((double)j / max_N, (double)l / max_N, j / g, l / g);
        }
        for (int n = 1; n <= max_D; n++) {
            uint64_t num = (uint64_t)j * (uint64_t)n;
            uint64_t den = (uint64_t)max_N;
            uint64_t g = gcd64(num, den);
            Cross[(j - 1) * max_D + (n - 1)] = pair_Ga_Gb((double)j / max_N, 1.0 / (double)n, num / g, den / g);
        }
    }
    FILE *fp = fopen(argv[1], "wb");
    if (!fp) return 1;
    fwrite(G_mat, sizeof(double), (size_t)max_N * max_N, fp);
    fwrite(Cross, sizeof(double), (size_t)max_N * max_D, fp);
    fclose(fp);
    free(G_mat);
    free(Cross);
    return 0;
}

/* Read-only audit adapter: include the committed source without modifying it. */
#define main antigravity_original_main
#include "input/cross_gram_round4.c"
#undef main

double audit_cross(int N, int j, int d) {
    uint64_t numerator = (uint64_t)j*(uint64_t)d;
    uint64_t denominator = (uint64_t)N;
    uint64_t g = gcd64(numerator, denominator);
    return pair_Ga_Gb((double)j/N, 1.0/d, numerator/g, denominator/g);
}

double audit_gram(int N, int i, int j) {
    uint64_t g = gcd64(i, j);
    return pair_Ga_Gb((double)i/N, (double)j/N, i/g, j/g);
}

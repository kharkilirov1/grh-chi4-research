#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "rigor_iv.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288419716939937510
#endif

int main(void) {
    /* Quick diagnostic on c=61 ODD N_top, mu2, and boundary max_mu with full Z2 + Taylor */
    char c_str[64]; double c_lo, c_hi, a_lo, a_hi, t_mu2, z2_r; int N_mid, is_odd, npp;
    if (scanf("%63s %la %la %la %la %d %d %lf %lf %d", c_str, &c_lo, &c_hi, &a_lo, &a_hi, &N_mid, &is_odd, &t_mu2, &z2_r, &npp) != 10) return 1;
    double yk_lo[64], yk_hi[64], wk_lo[64], wk_hi[64], absW_hi[64], rk_hi[64], rk_lo_lo[64], rk_lo_hi[64];
    for (int k = 0; k < npp; k++) {
        if (scanf("%la %la %la %la %la %la %la %la", &yk_lo[k], &yk_hi[k], &wk_lo[k], &wk_hi[k], &absW_hi[k], &rk_hi[k], &rk_lo_lo[k], &rk_lo_hi[k]) != 8) return 1;
    }
    double B_w = 7.03347; /* known from tl_schur_16k */
    double eps_arch;
    for (double m2t = 1.25; m2t <= 1.51; m2t += 0.05) {
        int N_base = N_mid;
        for (int N = N_mid + 1; N <= 50000; N++) {
            if (rigor_stage_t1_mu2(c_lo, c_hi, a_lo, a_hi, B_w, 1, N, &eps_arch) >= m2t) { N_base = N; break; }
        }
        printf("target_mu2=%.2f => N_top_base=%d (dim=%d)\n", m2t, N_base, N_base - N_mid);
    }
    return 0;
}

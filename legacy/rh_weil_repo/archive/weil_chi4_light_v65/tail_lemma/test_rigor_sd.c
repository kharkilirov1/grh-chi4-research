#include <stdio.h>
#include <stdlib.h>
#include "rigor_iv.h"

int main(void) {
    /* Read params from stdin: c_lo, c_hi, a_lo, a_hi, npp, then npp lines of yk_lo yk_hi wk_lo wk_hi rk_hi rk_lo_lo rk_lo_hi */
    double c_lo, c_hi, a_lo, a_hi;
    int npp;
    if (scanf("%lf %lf %lf %lf %d", &c_lo, &c_hi, &a_lo, &a_hi, &npp) != 5) return 1;
    double yk_lo[64], yk_hi[64], wk_lo[64], wk_hi[64], rk_hi[64], rk_lo_lo[64], rk_lo_hi[64];
    for (int k = 0; k < npp; k++) {
        if (scanf("%lf %lf %lf %lf %lf %lf %lf",
                  &yk_lo[k], &yk_hi[k], &wk_lo[k], &wk_hi[k],
                  &rk_hi[k], &rk_lo_lo[k], &rk_lo_hi[k]) != 7) return 1;
    }
    int Nmax = 2000;
    double *Sm = malloc((Nmax+1)*sizeof(double)), *Sr = malloc((Nmax+1)*sizeof(double));
    double *Dm = malloc((Nmax+1)*sizeof(double)), *Dr = malloc((Nmax+1)*sizeof(double));
    rigor_compute_SD(a_lo, a_hi, npp, yk_lo, yk_hi, wk_lo, wk_hi, rk_hi, rk_lo_lo, rk_lo_hi,
                     Nmax, Nmax, Sm, Sr, Dm, Dr);
    int idx[] = {1, 5, 40, 200, 300, 1000, 2000};
    for (int i = 0; i < 7; i++) {
        int m = idx[i];
        printf("%d %.17e %.3e %.17e %.3e\n", m, Sm[m], Sr[m], Dm[m], Dr[m]);
    }
    free(Sm); free(Sr); free(Dm); free(Dr);
    return 0;
}

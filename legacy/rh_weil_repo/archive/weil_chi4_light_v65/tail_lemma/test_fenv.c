#pragma STDC FENV_ACCESS ON
#include <stdio.h>
#include <fenv.h>
#include <float.h>

int main(void) {
    fesetround(FE_DOWNWARD);
    volatile double a = 1.0, b = 3.0;
    volatile double d_lo = a / b;
    fesetround(FE_UPWARD);
    volatile double d_hi = a / b;
    fesetround(FE_DOWNWARD);
    volatile long double ld_lo = 1.0L / 3.0L;
    fesetround(FE_UPWARD);
    volatile long double ld_hi = 1.0L / 3.0L;
    fesetround(FE_TONEAREST);
    printf("double:     d_hi - d_lo = %.3e (1 ulp = %.3e)\n", d_hi - d_lo, DBL_EPSILON * d_lo);
    printf("long double: ld_hi - ld_lo = %.3Le (1 ulp = %.3Le)\n", ld_hi - ld_lo, LDBL_EPSILON * ld_lo);
    return 0;
}

#include <stdio.h>
#include <fenv.h>
#include <float.h>
#include <math.h>

int main(void) {
    volatile long double x = 1.0L, y = 3.0L;
    fesetround(FE_DOWNWARD);
    volatile long double ld_lo = x / y;
    fesetround(FE_UPWARD);
    volatile long double ld_hi = x / y;
    fesetround(FE_DOWNWARD);
    volatile double d_lo = (double)x / (double)y;
    fesetround(FE_UPWARD);
    volatile double d_hi = (double)x / (double)y;
    fesetround(FE_TONEAREST);
    printf("double:      d_hi - d_lo = %.3e (1 ulp = %.3e)\n", d_hi - d_lo, DBL_EPSILON * d_lo);
    printf("long double: ld_hi - ld_lo = %.3Le (1 ulp = %.3Le)\n", ld_hi - ld_lo, LDBL_EPSILON * ld_lo);
    return 0;
}

#include <stdio.h>
#include <fenv.h>
#include <math.h>
#include <float.h>

int main(void) {
    volatile long double x = 2.0L;
    fesetround(FE_DOWNWARD);
    volatile long double s_dn = sqrtl(x);
    fesetround(FE_UPWARD);
    volatile long double s_up = sqrtl(x);
    volatile long double s_trick_dn = -((-x) / s_up);
    fesetround(FE_TONEAREST);
    printf("s_up - s_dn = %.3Le\n", s_up - s_dn);
    printf("s_dn == s_trick_dn ? %d (diff=%.3Le)\n", (s_dn == s_trick_dn), s_dn - s_trick_dn);
    printf("s_trick_dn^2 <= 2 ? %d, s_up^2 >= 2 ? %d\n", (s_trick_dn*s_trick_dn <= 2.0L), (s_up*s_up >= 2.0L));
    return 0;
}

#define rigor_compute_SD rigor_compute_SD_unused
#include "rigor_iv.c"
#undef rigor_compute_SD
int main(void) {
    fesetround(FE_UPWARD);
    iv_ld a = iv_log(iv_pt(28.0L));
    a = iv_mul(iv_pt(0.5L), a);
    printf("a = [%.17Le, %.17Le] (w=%.2Le)\n", a.lo, a.hi, a.hi - a.lo);
    iv_ld pi_over_a = iv_div(IV_PI, a);
    iv_ld w = iv_mul(iv_pt(1000.0L), pi_over_a);
    printf("w1000 = [%.17Le, %.17Le] (w=%.2Le)\n", w.lo, w.hi, w.hi - w.lo);
    iv_ld re0, im0, re1;
    iv_psi01_3q(w, 1, &re0, &im0, &re1);
    printf("re0 = [%.17Le, %.17Le] (w=%.2Le)\n", re0.lo, re0.hi, re0.hi - re0.lo);
    printf("im0 = [%.17Le, %.17Le] (w=%.2Le)\n", im0.lo, im0.hi, im0.hi - im0.lo);
    printf("re1 = [%.17Le, %.17Le] (w=%.2Le)\n", re1.lo, re1.hi, re1.hi - re1.lo);
    return 0;
}

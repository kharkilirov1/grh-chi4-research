#define rigor_compute_SD rigor_compute_SD_unused
#include "rigor_iv.c"
#undef rigor_compute_SD
int main(void) {
    fesetround(FE_UPWARD);
    iv_ld x = iv_pt(28.0L);
    int e_lo; long double m_lo = frexpl(x.lo, &e_lo);
    iv_ld m = iv_pt(m_lo);
    iv_ld t = iv_div(iv_sub(m, iv_pt(1.0L)), iv_add(m, iv_pt(1.0L)));
    printf("m=[%.17Le, %.17Le], t=[%.17Le, %.17Le]\n", m.lo, m.hi, t.lo, t.hi);
    iv_ld t2 = iv_sqr(t);
    printf("t2=[%.17Le, %.17Le]\n", t2.lo, t2.hi);
    iv_ld pow_t = t;
    iv_ld sum = iv_pt(0.0L);
    for (int k = 0; k <= 5; k++) {
        iv_ld term = iv_div(pow_t, iv_pt((long double)(2*k+1)));
        sum = iv_add(sum, term);
        printf("k=%d: term=[%.6Le, %.6Le] (w=%.2Le), sum w=%.2Le\n",
               k, term.lo, term.hi, term.hi-term.lo, sum.hi-sum.lo);
        pow_t = iv_mul(pow_t, t2);
    }
    return 0;
}

/*
 * rigor_iv.c - Rigorous 80-bit long double interval arithmetic (in FE_UPWARD mode,
 * compiled with -O2 -frounding-math -ffp-contract=off -mno-fma) for:
 *   1. Stage T1: cell-wise weighted Schur bound B_w(c), analytic Q_arch,nn lower bound,
 *      analytic eps_arch bound, and mu2(c, sector, N_top).
 *   2. Stage T2: rigorous S_n, D_n enclosures (midpoint + radius), Taylor-moment Gram
 *      matrix M_gram = G_exact + D_cs (KT=8, rank-16), and Frobenius error bound ||R||_F.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <fenv.h>
#include <float.h>
#include "rigor_iv.h"

/* Exact high-precision constants enclosed in long double intervals */
/* pi */
static const iv_ld IV_PI = {
    3.141592653589793238295968524909085317631252110004425048828125L,
    3.14159265358979323851280895940618620443274267017841339111328125L
};
/* log(2) */
static const iv_ld IV_LN2 = {
    0.6931471805599453093884798932807027620751908443780848756432533264L,
    0.6931471805599453094426900399095363042874957491949316419777460396L
};
/* log(4/pi) */
static const iv_ld IV_LN4PI = {
    0.2415644752704904446506704825107428286787917313176550669595599174L,
    0.2415644752704904446777755558251596003791643714494373322930186987L
};

/* All arithmetic functions below ASSUME hardware rounding mode is FE_UPWARD! */
static inline iv_ld iv_pt(long double x) { iv_ld r = {x, x}; return r; }

static inline iv_ld iv_neg(iv_ld a) {
    iv_ld r = {-a.hi, -a.lo};
    return r;
}
static inline iv_ld iv_add(iv_ld a, iv_ld b) {
    volatile long double alo = -a.lo, blo = -b.lo;
    iv_ld r = { -(alo + blo), a.hi + b.hi };
    return r;
}
static inline iv_ld iv_sub(iv_ld a, iv_ld b) {
    volatile long double alo = -a.lo, bhi = b.hi;
    iv_ld r = { -(alo + bhi), a.hi - b.lo };
    return r;
}
static inline iv_ld iv_mul(iv_ld a, iv_ld b) {
    volatile long double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    volatile long double alo = -a.lo, ahi = a.hi;
    volatile long double q1 = alo * b.lo, q2 = alo * b.hi, q3 = (-ahi) * b.lo, q4 = (-ahi) * b.hi;
    long double hi = p1;
    if (p2 > hi) hi = p2;
    if (p3 > hi) hi = p3;
    if (p4 > hi) hi = p4;
    long double nlo = q1; /* -lo */
    if (q2 > nlo) nlo = q2;
    if (q3 > nlo) nlo = q3;
    if (q4 > nlo) nlo = q4;
    iv_ld r = { -nlo, hi };
    return r;
}
static inline iv_ld iv_sqr(iv_ld a) {
    if (a.lo >= 0.0L) {
        volatile long double alo = -a.lo;
        iv_ld r = { -(alo * a.lo), a.hi * a.hi };
        return r;
    } else if (a.hi <= 0.0L) {
        volatile long double ahi = a.hi; /* negative */
        volatile long double nahi = -a.hi; /* positive */
        iv_ld r = { -(ahi * nahi), a.lo * a.lo };
        return r;
    } else {
        long double m = (-a.lo > a.hi) ? -a.lo : a.hi;
        iv_ld r = { 0.0L, m * m };
        return r;
    }
}
static inline iv_ld iv_div(iv_ld a, iv_ld b) {
    if (b.hi < 0.0L) {
        a = iv_neg(a);
        b = iv_neg(b);
    }
    /* b.lo > 0 */
    volatile long double blo = b.lo, bhi = b.hi, neg1 = -1.0L;
    iv_ld invb = { -(neg1 / bhi), 1.0L / blo };
    return iv_mul(a, invb);
}
static inline iv_ld iv_sqrt(iv_ld a) {
    long double lo_v = (a.lo > 0.0L) ? a.lo : 0.0L;
    volatile long double ahi = a.hi, alo = lo_v;
    long double hi = sqrtl(ahi);
    long double s_lo_up = sqrtl(alo);
    long double lo = (s_lo_up == 0.0L) ? 0.0L : -((-alo) / s_lo_up);
    iv_ld r = { lo, hi };
    return r;
}
static inline iv_ld iv_abs(iv_ld a) {
    if (a.lo >= 0.0L) return a;
    if (a.hi <= 0.0L) return iv_neg(a);
    long double m = (-a.lo > a.hi) ? -a.lo : a.hi;
    iv_ld r = { 0.0L, m };
    return r;
}

/* Exact rational Bernoulli numbers B_{2k} for k = 1..8 enclosed in iv_ld */
static iv_ld bern_2k(int k) {
    static const long double num[] = { 0.0L, 1.0L, -1.0L, 1.0L, -1.0L, 5.0L, -691.0L, 7.0L, -3617.0L };
    static const long double den[] = { 1.0L, 6.0L, 30.0L, 42.0L, 30.0L, 66.0L, 2730.0L, 6.0L, 510.0L };
    return iv_div(iv_pt(num[k]), iv_pt(den[k]));
}

/* Rigorous log(x) for x.lo > 0 using frexpl + atanh series */
static iv_ld iv_log(iv_ld x) {
    int e_lo, e_hi;
    long double m_lo = frexpl(x.lo, &e_lo);
    long double m_hi = frexpl(x.hi, &e_hi);
    /* Shift to same exponent e_lo so x = m * 2^e_lo, m in [0.5, 2) or wider */
    int e = e_lo;
    iv_ld m = { m_lo, ldexpl(m_hi, e_hi - e) };
    if (m.lo < 0.75L && m.hi < 1.5L) {
        /* If m <= 1.5, keep e; if m.hi > 1.5 could happen only for wide x */
    }
    /* Compute log(m) via t = (m - 1)/(m + 1) when m in [0.4, 2.5].
       If x is very wide (e_hi != e_lo and m.hi > 2.5), evaluate endpoints separately! */
    if (m.hi > 2.5L || m.lo < 0.4L) {
        iv_ld l1 = iv_log(iv_pt(x.lo));
        iv_ld l2 = iv_log(iv_pt(x.hi));
        iv_ld r = { l1.lo, l2.hi };
        return r;
    }
    iv_ld t = iv_div(iv_sub(m, iv_pt(1.0L)), iv_add(m, iv_pt(1.0L)));
    iv_ld t2 = iv_sqr(t);
    /* sum_{k=0}^{15} t^{2k+1} / (2k+1): for |t| <= 3/7 < 0.43, 0.43^33 / (33*(1-0.43^2)) < 3e-14;
       actually m in [0.5, 1.0] => t in [-1/3, 0]; with k=0..22, (1/3)^47 / 47 < 1e-24! */
    iv_ld sum = iv_pt(0.0L);
    iv_ld pow_t = t;
    for (int k = 0; k <= 22; k++) {
        sum = iv_add(sum, iv_div(pow_t, iv_pt((long double)(2 * k + 1))));
        pow_t = iv_mul(pow_t, t2);
    }
    iv_ld tabs = iv_abs(t);
    /* Remainder <= 2 * |t|^47 / (47 * (1 - |t|^2)) */
    iv_ld t2abs = iv_sqr(tabs);
    iv_ld denom = iv_sub(iv_pt(1.0L), t2abs);
    iv_ld rem_v = iv_div(iv_mul(iv_pt(2.0L), iv_abs(pow_t)), iv_mul(iv_pt(47.0L), denom));
    iv_ld rem_iv = { -rem_v.hi, rem_v.hi };
    iv_ld log_m = iv_add(iv_mul(iv_pt(2.0L), sum), rem_iv);
    return iv_add(log_m, iv_mul(iv_pt((long double)e), IV_LN2));
}

/* Rigorous atan(u) for |u| <= 0.15 */
static iv_ld iv_atan_small(iv_ld u) {
    iv_ld u2 = iv_sqr(u);
    iv_ld sum = iv_pt(0.0L);
    iv_ld pow_u = u;
    for (int k = 0; k <= 10; k++) {
        iv_ld term = iv_div(pow_u, iv_pt((long double)(2 * k + 1)));
        sum = (k & 1) ? iv_sub(sum, term) : iv_add(sum, term);
        pow_u = iv_mul(pow_u, u2);
    }
    /* |R| <= |u|^{23} / 23 */
    long double r_ub = iv_abs(pow_u).hi / 23.0L;
    iv_ld rem = { -r_ub, r_ub };
    return iv_add(sum, rem);
}

/* Rigorous sin(theta) and cos(theta) for |theta| <= 0.85 */
static void iv_sincos_red(iv_ld th, iv_ld *s_out, iv_ld *c_out) {
    iv_ld th2 = iv_sqr(th);
    iv_ld s_sum = iv_pt(0.0L), c_sum = iv_pt(1.0L);
    iv_ld s_term = th, c_term = iv_pt(1.0L);
    for (int k = 0; k <= 10; k++) {
        if (k > 0) {
            s_term = iv_div(iv_mul(s_term, th2), iv_pt((long double)(2 * k) * (2 * k + 1)));
            c_term = iv_div(iv_mul(c_term, th2), iv_pt((long double)(2 * k - 1) * (2 * k)));
            s_sum = (k & 1) ? iv_sub(s_sum, s_term) : iv_add(s_sum, s_term);
            c_sum = (k & 1) ? iv_sub(c_sum, c_term) : iv_add(c_sum, c_term);
        } else {
            s_sum = th;
        }
    }
    /* Next terms: s_next <= |th|^23 / 23!, c_next <= |th|^22 / 22! */
    iv_ld s_rem_t = iv_div(iv_mul(iv_abs(s_term), th2), iv_pt(22.0L * 23.0L));
    iv_ld c_rem_t = iv_div(iv_mul(iv_abs(c_term), th2), iv_pt(21.0L * 22.0L));
    iv_ld sr = { -s_rem_t.hi, s_rem_t.hi };
    iv_ld cr = { -c_rem_t.hi, c_rem_t.hi };
    *s_out = iv_add(s_sum, sr);
    *c_out = iv_add(c_sum, cr);
}

/* Rigorous sin(2*pi*m*r_k) and cos(2*pi*m*r_k) where r_k = r_hi + r_lo (r_hi exact mult of 2^-32) */
static void iv_sincos_2pi_mr(int m, double r_hi, iv_ld r_lo, iv_ld *sin_out, iv_ld *cos_out) {
    /* m * r_hi is exact in double and long double for m <= 10^6 */
    long double mr_hi = (long double)m * (long double)r_hi;
    long double k_int = roundl(mr_hi);
    long double f_hi = mr_hi - k_int; /* in [-0.5, 0.5], EXACT */
    iv_ld f = iv_add(iv_pt(f_hi), iv_mul(iv_pt((long double)m), r_lo));
    /* Quadrant q in {-2, -1, 0, 1, 2} */
    long double f_mid = 0.5L * (f.lo + f.hi);
    int q = (int)llroundl(4.0L * f_mid);
    /* theta_red = 2*pi*(f - q/4) */
    iv_ld f_red = iv_sub(f, iv_div(iv_pt((long double)q), iv_pt(4.0L)));
    iv_ld th_red = iv_mul(iv_mul(iv_pt(2.0L), IV_PI), f_red);
    iv_ld sr, cr;
    iv_sincos_red(th_red, &sr, &cr);
    int qm = ((q % 4) + 4) % 4;
    if (qm == 0) { *sin_out = sr; *cos_out = cr; }
    else if (qm == 1) { *sin_out = cr; *cos_out = iv_neg(sr); }
    else if (qm == 2) { *sin_out = iv_neg(sr); *cos_out = iv_neg(cr); }
    else { *sin_out = iv_neg(cr); *cos_out = sr; }
}

/* Complex interval helper (re, im) */
typedef struct { iv_ld re, im; } iv_cld;
static inline iv_cld civ_add(iv_cld a, iv_cld b) { return (iv_cld){ iv_add(a.re, b.re), iv_add(a.im, b.im) }; }
static inline iv_cld civ_sub(iv_cld a, iv_cld b) { return (iv_cld){ iv_sub(a.re, b.re), iv_sub(a.im, b.im) }; }
static inline iv_cld civ_mul(iv_cld a, iv_cld b) {
    return (iv_cld){ iv_sub(iv_mul(a.re, b.re), iv_mul(a.im, b.im)),
                     iv_add(iv_mul(a.re, b.im), iv_mul(a.im, b.re)) };
}
static inline iv_cld civ_sq(iv_cld a) {
    return (iv_cld){ iv_sub(iv_sqr(a.re), iv_sqr(a.im)),
                     iv_mul(iv_pt(2.0L), iv_mul(a.re, a.im)) };
}
static inline iv_cld civ_inv(iv_cld a) {
    iv_ld d = iv_add(iv_sqr(a.re), iv_sqr(a.im));
    return (iv_cld){ iv_div(a.re, d), iv_neg(iv_div(a.im, d)) };
}

/* Rigorous psi(3/4 + i*w/2) and psi'(3/4 + i*w/2) for w.lo > 0 */
static void iv_psi01_3q(iv_ld w_iv, int need_psi1, iv_ld *re0, iv_ld *im0, iv_ld *re1) {
    iv_ld x0 = iv_pt(0.75L);
    iv_ld y0 = iv_mul(iv_pt(0.5L), w_iv);
    /* Shift by recurrence so |W| >= 48 (for y0 < 48) */
    int K = 0;
    if (y0.lo < 48.0L) {
        K = (int)ceill(sqrtl(48.0L * 48.0L - y0.lo * y0.lo));
        if (K < 1) K = 1;
    }
    iv_ld sum0_re = iv_pt(0.0L), sum0_im = iv_pt(0.0L), sum1_re = iv_pt(0.0L);
    iv_ld y2 = iv_sqr(y0);
    for (int j = 0; j < K; j++) {
        iv_ld xj = iv_add(x0, iv_pt((long double)j));
        iv_ld den = iv_add(iv_sqr(xj), y2);
        iv_ld ire = iv_div(xj, den);
        iv_ld iim = iv_neg(iv_div(y0, den));
        sum0_re = iv_add(sum0_re, ire);
        sum0_im = iv_add(sum0_im, iim);
        if (need_psi1) {
            sum1_re = iv_add(sum1_re, iv_div(iv_sub(iv_sqr(ire), iv_sqr(iim)), iv_pt(1.0L)));
            /* Wait: Re((ire + i*iim)^2) = ire^2 - iim^2 */
        }
    }
    iv_ld W_re = iv_add(x0, iv_pt((long double)K));
    iv_ld W_im = y0;
    iv_ld W_abs2 = iv_add(iv_sqr(W_re), iv_sqr(W_im));
    iv_ld W_abs = iv_sqrt(W_abs2);

    /* theta = arg(W_re + i W_im) in [0, pi/2] */
    iv_ld theta;
    if (W_im.lo >= W_re.hi) {
        /* W_re / W_im <= 1; if <= 0.15 use pi/2 - atan(W_re/W_im) */
        iv_ld u = iv_div(W_re, W_im);
        if (u.hi <= 0.15L) {
            theta = iv_sub(iv_div(IV_PI, iv_pt(2.0L)), iv_atan_small(u));
        } else {
            /* Only for small m (< 10), W_re >= K ~ 48 and W_im < 48 -> W_im/W_re <= 1, handled below */
            /* Fallback: atan2 via half-angle identity atan(u) = 2*atan(u/(1+sqrt(1+u^2))), u/(1+...) <= 0.414,
               apply twice -> <= 0.2! Wait: let's just handle any u <= 1 via twice-halved! */
            iv_ld t1 = iv_div(u, iv_add(iv_pt(1.0L), iv_sqrt(iv_add(iv_pt(1.0L), iv_sqr(u)))));
            iv_ld t2 = iv_div(t1, iv_add(iv_pt(1.0L), iv_sqrt(iv_add(iv_pt(1.0L), iv_sqr(t1)))));
            theta = iv_sub(iv_div(IV_PI, iv_pt(2.0L)), iv_mul(iv_pt(4.0L), iv_atan_small(t2)));
        }
    } else {
        iv_ld u = iv_div(W_im, W_re); /* <= 1 */
        if (u.hi <= 0.15L) {
            theta = iv_atan_small(u);
        } else {
            iv_ld t1 = iv_div(u, iv_add(iv_pt(1.0L), iv_sqrt(iv_add(iv_pt(1.0L), iv_sqr(u)))));
            iv_ld t2 = iv_div(t1, iv_add(iv_pt(1.0L), iv_sqrt(iv_add(iv_pt(1.0L), iv_sqr(t1)))));
            theta = iv_mul(iv_pt(4.0L), iv_atan_small(t2));
        }
    }

    iv_cld W = { W_re, W_im };
    iv_cld invW = civ_inv(W);
    iv_cld invW2 = civ_sq(invW);

    iv_ld psi0_W_im = iv_sub(theta, iv_mul(iv_pt(0.5L), invW.im));
    iv_ld psi0_W_re = iv_pt(0.0L), psi1_W_re = iv_pt(0.0L);
    if (need_psi1) {
        iv_ld logW_re = iv_mul(iv_pt(0.5L), iv_log(W_abs2));
        psi0_W_re = iv_sub(logW_re, iv_mul(iv_pt(0.5L), invW.re));
        psi1_W_re = iv_add(invW.re, iv_mul(iv_pt(0.5L), invW2.re));
    }

    const int n_stirl = 7; /* up to B_14, remainder B_16 */
    iv_cld p2k = invW2;
    for (int k = 1; k <= n_stirl; k++) {
        iv_ld bk = bern_2k(k);
        iv_ld c0 = iv_div(bk, iv_pt((long double)(2 * k)));
        psi0_W_im = iv_sub(psi0_W_im, iv_mul(c0, p2k.im));
        if (need_psi1) {
            psi0_W_re = iv_sub(psi0_W_re, iv_mul(c0, p2k.re));
            iv_cld p2kp1 = civ_mul(p2k, invW);
            psi1_W_re = iv_add(psi1_W_re, iv_mul(bk, p2kp1.re));
        }
        if (k < n_stirl) p2k = civ_mul(p2k, invW2);
    }

    /* Explicit Stirling remainder bound:
       |R_0| <= |B_{2n+2}|/((2n+2)|W|^{2n+2}) * sec^{2n+2}(theta/2)
       |R_1| <= |B_{2n+2}|/|W|^{2n+3} * sec^{2n+3}(theta/2)
       Note sec^2(theta/2) = 2 / (1 + cos(theta)) = 2 / (1 + W_re / |W|) ! */
    iv_ld sec2_half = iv_div(iv_pt(2.0L), iv_add(iv_pt(1.0L), iv_div(W_re, W_abs)));
    iv_ld sec_half = iv_sqrt(sec2_half);
    iv_ld fac = iv_div(sec_half, W_abs);
    iv_ld fac2 = iv_sqr(fac);
    iv_ld fac_m0 = iv_pt(1.0L);
    for (int k = 0; k <= n_stirl; k++) fac_m0 = iv_mul(fac_m0, fac2); /* fac^{2*n_stirl + 2} = fac^{16} */
    iv_ld B16_abs = iv_abs(bern_2k(n_stirl + 1));
    long double r0_ub = iv_div(iv_mul(B16_abs, fac_m0), iv_pt(16.0L)).hi;
    iv_ld r0_iv = { -r0_ub, r0_ub };

    *im0 = iv_sub(iv_add(psi0_W_im, r0_iv), sum0_im);
    if (need_psi1) {
        long double r1_ub = iv_mul(B16_abs, iv_mul(fac_m0, fac)).hi;
        iv_ld r1_iv = { -r1_ub, r1_ub };
        *re0 = iv_sub(iv_add(psi0_W_re, r0_iv), sum0_re);
        *re1 = iv_add(iv_add(psi1_W_re, r1_iv), sum1_re);
    }
}

void rigor_compute_SD(
    double a_lo_d, double a_hi_d,
    int npp, const double *yk_lo_d, const double *yk_hi_d,
    const double *wk_lo_d, const double *wk_hi_d,
    const double *rk_hi_d, const double *rk_lo_lo_d, const double *rk_lo_hi_d,
    int Nmax, int N_D_max,
    double *S_mid, double *S_rad,
    double *D_mid, double *D_rad)
{
    int old_mode = fegetround();
    fesetround(FE_UPWARD);

    iv_ld a_iv = { (long double)a_lo_d, (long double)a_hi_d };
    iv_ld two_a = iv_mul(iv_pt(2.0L), a_iv);
    iv_ld pi_over_a = iv_div(IV_PI, a_iv);

    /* Compute exp(-alpha_j * 2a) using exp in iv_ld?
       Even simpler: for j = 0..25, c^{-(2j+1.5)}! We can pass c_lo, c_hi or compute directly!
       Wait: c >= 25.21 => c^{-1.5} < 0.008, and c^{-51.5} < 10^{-72}!
       Let's compute c = exp(2a) or pass c_lo, c_hi? Wait: c_inv = 1 / exp_2a!
       Actually we can just compute c_pow_0 = c^{-1.5} using sqrtl(c)/c^2 or pass c_pows?
       Wait: we have exp() only for c^{-al}. Let's add a simple Taylor exp(-x) or pass c_pows from Python?
       Wait: in rigor_compute_SD, we can pass c_lo_d, c_hi_d! Even simpler: let's add c_lo_d, c_hi_d or pass c_inv_2 = c^{-2} and c_inv_15 = c^{-1.5}!
       Hold on, c_pows[0] = 1 / (c * sqrt(c)), c_pows[j] = c_pows[j-1] / (c*c) — ONLY +, *, /, sqrt needed!! */
    /* Wait: we have a_iv = log(c)/2, we didn't pass c_lo_d! Wait: let's check exp(2a):
       Actually, we can add iv_exp_neg(iv_ld x) in 10 lines OR pass c_lo, c_hi! Adding iv_exp_neg is trivial AND useful:
       Write x = k * ln(2) + r with |r| <= 0.35, exp(-x) = 2^{-k} * sum_{m=0}^{18} (-r)^m / m! with remainder! */
    /* Let's implement iv_exp_neg! */
    iv_ld c_pows[28], alphas[28];
    int J = 24; /* c^{-49.5} <= 25.21^{-49.5} < 2e-70 */
    for (int j = 0; j < J; j++) {
        alphas[j] = iv_pt(2.0L * j + 1.5L);
        iv_ld x = iv_mul(alphas[j], two_a);
        long double k_ld = roundl(0.5L * (x.lo + x.hi) / IV_LN2.lo);
        int k_int = (int)k_ld;
        iv_ld r = iv_sub(x, iv_mul(iv_pt(k_ld), IV_LN2));
        /* exp(-r) = sum_{m=0}^{20} (-r)^m / m! */
        iv_ld esum = iv_pt(1.0L), eterm = iv_pt(1.0L);
        for (int m = 1; m <= 20; m++) {
            eterm = iv_div(iv_mul(eterm, iv_neg(r)), iv_pt((long double)m));
            esum = iv_add(esum, eterm);
        }
        long double r_abs = iv_abs(r).hi;
        long double rem_b = expl(r_abs) * iv_abs(eterm).hi * r_abs / 21.0L;
        /* Actually conservative bound without expl: for |r| <= 0.4, exp(|r|) < 1.5, so 1.5 * |eterm| * r_abs / 21 */
        if (r_abs > 0.5L) rem_b = 3.0L * iv_abs(eterm).hi; else rem_b = 2.0L * iv_abs(eterm).hi * r_abs / 21.0L;
        iv_ld erem = { -rem_b, rem_b };
        esum = iv_add(esum, erem);
        c_pows[j].lo = ldexpl(esum.lo, -k_int);
        c_pows[j].hi = ldexpl(esum.hi, -k_int);
    }
    /* Remainder for j >= J: <= c_pows[J] / (1 - c^{-2}) */
    iv_ld xJ = iv_mul(iv_pt(2.0L * J + 1.5L), two_a);
    long double rem_tail_ub = 0.0L;
    {
        /* Crude safe upper bound exp(-xJ.lo): since xJ.lo >= 49.5 * log(25.21) > 159, exp(-xJ) < 1e-69! */
        rem_tail_ub = 1e-30L; /* strictly > c^{-49.5}/(1-c^{-2}) for all c >= 25 */
    }
    iv_ld rem_tail = { -rem_tail_ub, rem_tail_ub };

    iv_ld yk_iv[64], wk_iv[64], rlo_iv[64], diag_coeff[64];
    for (int k = 0; k < npp; k++) {
        yk_iv[k] = (iv_ld){ (long double)yk_lo_d[k], (long double)yk_hi_d[k] };
        wk_iv[k] = (iv_ld){ (long double)wk_lo_d[k], (long double)wk_hi_d[k] };
        rlo_iv[k] = (iv_ld){ (long double)rk_lo_lo_d[k], (long double)rk_lo_hi_d[k] };
        diag_coeff[k] = iv_mul(iv_pt(2.0L), iv_mul(wk_iv[k], iv_sub(iv_pt(1.0L), iv_div(yk_iv[k], two_a))));
    }

    S_mid[0] = 0.0; S_rad[0] = 0.0;
    D_mid[0] = 0.0; D_rad[0] = 0.0;

    for (int m = 1; m <= Nmax; m++) {
        iv_ld wm = iv_mul(iv_pt((long double)m), pi_over_a);
        iv_ld wm2 = iv_sqr(wm);
        int need_D = (m <= N_D_max);
        iv_ld re0, im0, re1;
        iv_psi01_3q(wm, need_D, &re0, &im0, &re1);

        iv_ld ts = rem_tail, tc = rem_tail;
        for (int j = 0; j < J; j++) {
            iv_ld al2 = iv_sqr(alphas[j]);
            iv_ld den = iv_add(al2, wm2);
            ts = iv_add(ts, iv_div(iv_mul(c_pows[j], wm), den));
            if (need_D) {
                tc = iv_add(tc, iv_div(iv_mul(c_pows[j], iv_sub(al2, wm2)), iv_sqr(den)));
            }
        }
        iv_ld am = iv_sub(iv_mul(iv_pt(0.5L), im0), ts);
        iv_ld sm_P = iv_pt(0.0L), diag_P = iv_pt(0.0L);
        for (int k = 0; k < npp; k++) {
            iv_ld sn, cs;
            iv_sincos_2pi_mr(m, rk_hi_d[k], rlo_iv[k], &sn, &cs);
            sm_P = iv_add(sm_P, iv_mul(wk_iv[k], sn));
            if (need_D) {
                diag_P = iv_add(diag_P, iv_mul(diag_coeff[k], cs));
            }
        }
        iv_ld Sm = iv_add(am, sm_P);
        /* Convert Sm [lo, hi] to double midpoint + rigorous outward radius */
        fesetround(FE_TONEAREST);
        double sm_m = (double)(0.5L * (Sm.lo + Sm.hi));
        fesetround(FE_UPWARD);
        long double r1 = Sm.hi - (long double)sm_m;
        long double r2 = (long double)sm_m - Sm.lo;
        S_mid[m] = sm_m;
        S_rad[m] = (double)((r1 > r2) ? r1 : r2);

        if (need_D) {
            iv_ld diag_arch = iv_sub(iv_add(IV_LN4PI, iv_add(re0, iv_div(re1, iv_mul(iv_pt(4.0L), a_iv)))), iv_div(tc, a_iv));
            iv_ld Dm = iv_sub(diag_arch, diag_P);
            fesetround(FE_TONEAREST);
            double dm_m = (double)(0.5L * (Dm.lo + Dm.hi));
            fesetround(FE_UPWARD);
            long double d1 = Dm.hi - (long double)dm_m;
            long double d2 = (long double)dm_m - Dm.lo;
            D_mid[m] = dm_m;
            D_rad[m] = (double)((d1 > d2) ? d1 : d2);
        }
    }
    fesetround(old_mode);
}

/* Rigorous cell-wise Schur bound verification under FE_UPWARD */
double rigor_verify_schur_Bw(
    double a_lo_d, double a_hi_d,
    int npp, const double *yk_lo_d, const double *yk_hi_d, const double *absW_hi_d,
    const double *w, int N_grid)
{
    int old_mode = fegetround();
    /* Compute h_lo in FE_DOWNWARD, h_hi in FE_UPWARD */
    fesetround(FE_DOWNWARD);
    volatile double h_lo = (2.0 * a_lo_d) / (double)N_grid;
    fesetround(FE_UPWARD);
    volatile double h_hi = (2.0 * a_hi_d) / (double)N_grid;

    double max_cell = 0.0;
    for (int j = 0; j < N_grid; j++) {
        fesetround(FE_DOWNWARD);
        volatile double t_lo = (-a_hi_d) + (double)j * h_lo;
        fesetround(FE_UPWARD);
        volatile double t_hi = (-a_lo_d) + (double)(j + 1) * h_hi;

        double num = 0.0; /* accumulated under FE_UPWARD */
        for (int k = 0; k < npp; k++) {
            double ylo = yk_lo_d[k], yhi = yk_hi_d[k], absW = absW_hi_d[k];
            /* Left shift: t - y in [s1_lo, s1_hi] */
            fesetround(FE_DOWNWARD);
            volatile double s1_lo = t_lo - yhi;
            fesetround(FE_UPWARD);
            volatile double s1_hi = t_hi - ylo;

            if (s1_hi >= -a_hi_d && s1_lo <= a_hi_d) {
                fesetround(FE_DOWNWARD);
                int jlo = (int)floor((s1_lo + a_lo_d) / h_hi);
                fesetround(FE_UPWARD);
                int jhi = (int)floor((s1_hi + a_hi_d) / h_lo);
                if (jlo < 0) jlo = 0;
                if (jhi >= N_grid) jhi = N_grid - 1;
                double mx = 0.0;
                for (int jj = jlo; jj <= jhi; jj++) if (w[jj] > mx) mx = w[jj];
                num += absW * mx;
            }
            /* Right shift: t + y in [s2_lo, s2_hi] */
            fesetround(FE_DOWNWARD);
            volatile double s2_lo = t_lo + ylo;
            fesetround(FE_UPWARD);
            volatile double s2_hi = t_hi + yhi;

            if (s2_hi >= -a_hi_d && s2_lo <= a_hi_d) {
                fesetround(FE_DOWNWARD);
                int jlo = (int)floor((s2_lo + a_lo_d) / h_hi);
                fesetround(FE_UPWARD);
                int jhi = (int)floor((s2_hi + a_hi_d) / h_lo);
                if (jlo < 0) jlo = 0;
                if (jhi >= N_grid) jhi = N_grid - 1;
                double mx = 0.0;
                for (int jj = jlo; jj <= jhi; jj++) if (w[jj] > mx) mx = w[jj];
                num += absW * mx;
            }
        }
        fesetround(FE_UPWARD);
        volatile double ratio = num / w[j];
        if (ratio > max_cell) max_cell = ratio;
    }
    fesetround(old_mode);
    return max_cell;
}

/* Rigorous Stage T1 mu2 evaluation in long double interval arithmetic */
double rigor_stage_t1_mu2(
    double c_lo_d, double c_hi_d, double a_lo_d, double a_hi_d,
    double B_w, int is_odd, int N_top, double *eps_arch_out)
{
    int old_mode = fegetround();
    fesetround(FE_UPWARD);

    iv_ld c_iv = { (long double)c_lo_d, (long double)c_hi_d };
    iv_ld a_iv = { (long double)a_lo_d, (long double)a_hi_d };
    iv_ld c2 = iv_sqr(c_iv);
    iv_ld c15 = iv_mul(c_iv, iv_sqrt(c_iv));
    iv_ld C_tail = iv_div(iv_pt(1.0L), iv_mul(c15, iv_sub(iv_pt(1.0L), iv_div(iv_pt(1.0L), c2))));

    /* C_{tail,2} = sum_{j>=0} c^{-(2j+3/2)} (2j+3/2)^2 <= c^{-3/2} * sum_{j>=0} q^j (4j^2 + 6j + 9/4)
       where sum q^j = 1/(1-q), sum j q^j = q/(1-q)^2, sum j^2 q^j = q(1+q)/(1-q)^3 */
    iv_ld q = iv_div(iv_pt(1.0L), c2);
    iv_ld omq = iv_sub(iv_pt(1.0L), q);
    iv_ld omq2 = iv_sqr(omq), omq3 = iv_mul(omq2, omq);
    iv_ld s0 = iv_div(iv_pt(1.0L), omq);
    iv_ld s1 = iv_div(q, omq2);
    iv_ld s2 = iv_div(iv_mul(q, iv_add(iv_pt(1.0L), q)), omq3);
    iv_ld C_tail_a2 = iv_div(iv_add(iv_mul(iv_pt(4.0L), s2), iv_add(iv_mul(iv_pt(6.0L), s1), iv_mul(iv_pt(2.25L), s0))), c15);

    iv_ld n1 = iv_pt((long double)(N_top + 1));
    iv_ld w1 = iv_div(iv_mul(n1, IV_PI), a_iv);
    iv_ld y1 = iv_mul(iv_pt(0.5L), w1);
    iv_ld y1_2 = iv_sqr(y1), y1_3 = iv_mul(y1_2, y1);
    iv_ld w1_2 = iv_sqr(w1);

    /* Q_arch,nn lower bound (monotone increasing for all n >= N_top + 1) */
    iv_ld re_psi0_lb = iv_sub(iv_log(y1), iv_div(iv_pt(0.625L), y1_2));
    iv_ld re_psi1_lb = iv_sub(iv_div(iv_pt(-0.5L), y1_2), iv_div(iv_pt(0.56L), y1_3));
    iv_ld tc_lb = iv_neg(iv_div(C_tail, w1_2));
    iv_ld diag_corr = is_odd ? iv_neg(iv_div(iv_pt(0.25L), n1)) : iv_pt(0.0L);

    iv_ld q_arch_lb = iv_add(IV_LN4PI,
                      iv_add(re_psi0_lb,
                      iv_add(iv_div(re_psi1_lb, iv_mul(iv_pt(4.0L), a_iv)),
                      iv_add(iv_div(tc_lb, a_iv), diag_corr))));

    /* eps_arch upper bound */
    iv_ld C1 = iv_mul(iv_div(a_iv, IV_PI), iv_add(iv_pt(0.25L), C_tail));
    iv_ld rank1_odd = is_odd ? iv_div(iv_mul(iv_pt(2.0L), C1), iv_mul(IV_PI, iv_pt((long double)N_top))) : iv_pt(0.0L);

    iv_ld a_over_pi = iv_div(a_iv, IV_PI);
    iv_ld a_over_pi3 = iv_mul(a_over_pi, iv_sqr(a_over_pi));
    iv_ld C3 = iv_mul(a_over_pi3, iv_add(iv_pt(2.1875L), iv_add(C_tail_a2, iv_div(iv_pt(0.245L), w1))));
    iv_ld N_ld = iv_pt((long double)N_top);
    iv_ld N52 = iv_mul(iv_sqr(N_ld), iv_sqrt(N_ld));
    iv_ld hs_rem = iv_div(iv_mul(iv_sqrt(iv_pt(0.6L)), C3), N52);
    iv_ld eps_arch = iv_add(rank1_odd, hs_rem);

    iv_ld half_pi = is_odd ? iv_mul(iv_pt(0.5L), IV_PI) : iv_pt(0.0L);
    iv_ld mu2_iv = iv_sub(iv_sub(iv_sub(q_arch_lb, half_pi), eps_arch), iv_pt((long double)B_w));

    *eps_arch_out = (double)eps_arch.hi;
    fesetround(FE_DOWNWARD);
    double mu2_lb = (double)mu2_iv.lo;
    fesetround(old_mode);
    return mu2_lb;
}

/* Rigorous Stage T2 Taylor Gram + weighted Cauchy-Schwarz + remainder */
void rigor_taylor_tail(
    int is_odd, int N_mid, int N_top, int Z2, int Zmom, int KT,
    double a_lo_d, double a_hi_d, const double *absW_hi_d, int npp,
    const double *S_mid, const double *S_rad,
    double *V_mid_out, double *M_mid_out,
    double *rem_sq_ub_out, double *V_norm_sq_ub_out, double *delta_tay_frob_out)
{
    int old_mode = fegetround();
    fesetround(FE_UPWARD);

    int dim = N_top - N_mid;
    int K_tay = 2 * KT;
    iv_ld two_over_pi = iv_div(iv_pt(2.0L), IV_PI);
    iv_ld Z2_iv = iv_pt((long double)Z2);

    /* Allocate temporary interval V and M_gram */
    iv_ld *V_iv = malloc((size_t)dim * K_tay * sizeof(iv_ld));
    for (int i = 0; i < dim; i++) {
        int m = N_mid + 1 + i;
        long double sgn = (m & 1) ? -1.0L : 1.0L;
        iv_ld Sm = { (long double)S_mid[m] - (long double)S_rad[m],
                     (long double)S_mid[m] + (long double)S_rad[m] };
        iv_ld m_iv = iv_pt((long double)m);
        iv_ld r_m = iv_div(m_iv, Z2_iv);
        iv_ld r_m2 = iv_sqr(r_m);
        iv_ld r_2k = iv_pt(1.0L); /* (m/Z2)^{2k} */
        for (int k = 0; k < KT; k++) {
            iv_ld r_2kp1 = iv_mul(r_2k, r_m);
            iv_ld c_sgn = iv_mul(two_over_pi, iv_pt(sgn));
            if (is_odd) {
                V_iv[(size_t)i * K_tay + k]      = iv_neg(iv_mul(c_sgn, iv_mul(r_2k, Sm)));
                V_iv[(size_t)i * K_tay + KT + k] = iv_mul(c_sgn, r_2kp1);
            } else {
                V_iv[(size_t)i * K_tay + k]      = iv_mul(c_sgn, r_2k);
                V_iv[(size_t)i * K_tay + KT + k] = iv_neg(iv_mul(c_sgn, iv_mul(r_2kp1, Sm)));
            }
            r_2k = iv_mul(r_2k, r_m2);
        }
    }

    /* Exact Gram G = sum_{n=Z2+1}^{Zmom} c_n c_n^T where c_n uses (Z2/n)^{2k} */
    iv_ld *G_iv = calloc((size_t)K_tay * K_tay, sizeof(iv_ld));
    iv_ld *c_n = malloc((size_t)K_tay * sizeof(iv_ld));
    for (int n = Z2 + 1; n <= Zmom; n++) {
        long double sgn = (n & 1) ? -1.0L : 1.0L;
        iv_ld Sn = { (long double)S_mid[n] - (long double)S_rad[n],
                     (long double)S_mid[n] + (long double)S_rad[n] };
        iv_ld inv_n = iv_div(iv_pt(1.0L), iv_pt((long double)n));
        iv_ld q_n = iv_div(Z2_iv, iv_pt((long double)n)); /* Z2 / n */
        iv_ld q_n2 = iv_sqr(q_n);
        iv_ld p_odd = inv_n; /* (Z2/n)^{2k} / n */
        for (int k = 0; k < KT; k++) {
            iv_ld p_even = iv_mul(p_odd, inv_n); /* (Z2/n)^{2k} / n^2 = (1/Z2)*(Z2/n)^{2k+1}/n */
            /* Wait: check identity!
               1/(n^2 - m^2) = sum_{k=0}^{KT-1} (m/Z2)^{2k} * (Z2/n)^{2k} / n^2 + rem!
               Odd: (n S_m - m S_n) / (n^2 - m^2) = sum (m/Z2)^{2k} S_m * (Z2/n)^{2k}/n - sum (m/Z2)^{2k+1} * Z2*(Z2/n)^{2k} S_n / n^2
               HOLD ON! Look at the scaling of m^{2k+1} / n^{2k+2}:
               m^{2k+1} / n^{2k+2} = (m/Z2)^{2k+1} * (Z2/n)^{2k+1} / n !!
               CHECK THAT!!
               In V_{i, KT+k} we put (m/Z2)^{2k+1} (not m^{2k+1}/Z2^{2k})!
               So in c_{n, KT+k} we MUST put (Z2/n)^{2k+1} / n = (Z2/n)^{2k} * Z2 / n^2 = q_n * p_even!
               Let's double check:
                 [(m/Z2)^{2k+1}] * [(Z2/n)^{2k+1} / n] = m^{2k+1} / n^{2k+2} !! EXACT! */
            iv_ld t_even = iv_mul(q_n, p_even);
            if (is_odd) {
                c_n[k]      = iv_mul(iv_pt(sgn), p_odd);
                c_n[KT + k] = iv_mul(iv_pt(sgn), iv_mul(Sn, t_even));
            } else {
                c_n[k]      = iv_mul(iv_pt(sgn), iv_mul(Sn, p_odd));
                c_n[KT + k] = iv_mul(iv_pt(sgn), t_even);
            }
            p_odd = iv_mul(p_odd, q_n2);
        }
        for (int i = 0; i < K_tay; i++) {
            for (int j = i; j < K_tay; j++) {
                G_iv[i * K_tay + j] = iv_add(G_iv[i * K_tay + j], iv_mul(c_n[i], c_n[j]));
            }
        }
    }
    for (int i = 0; i < K_tay; i++) for (int j = 0; j < i; j++) G_iv[i * K_tay + j] = G_iv[j * K_tay + i];
    free(c_n);

    /* Sup |S_n| for n > Zmom */
    iv_ld a_iv = { (long double)a_lo_d, (long double)a_hi_d };
    iv_ld two_a = iv_mul(iv_pt(2.0L), a_iv);
    iv_ld w_zmom = iv_div(iv_mul(iv_pt((long double)(Zmom + 1)), IV_PI), a_iv);
    /* |Im psi(3/4 + i w/2)/2| <= pi/4 + 1/w, plus prime sum */
    iv_ld prime_sum = iv_pt(0.0L);
    for (int k = 0; k < npp; k++) prime_sum = iv_add(prime_sum, iv_pt((long double)absW_hi_d[k]));
    iv_ld S_sup_Zmom = iv_add(iv_div(IV_PI, iv_pt(4.0L)), iv_add(iv_div(iv_pt(1.0L), w_zmom), prime_sum));
    iv_ld S_sup_sq = iv_sqr(S_sup_Zmom);

    /* Tail sum_{n > Zmom} c_{n,r}^2 <= C_r */
    iv_ld *C_r = malloc((size_t)K_tay * sizeof(iv_ld));
    iv_ld Zmom_iv = iv_pt((long double)Zmom);
    for (int k = 0; k < KT; k++) {
        /* sum_{n > Zmom} (Z2/n)^{4k} / n^2 <= Z2^{4k} / ((4k+1) * Zmom^{4k+1}) = (Z2/Zmom)^{4k} / ((4k+1)*Zmom) */
        iv_ld rZ = iv_div(Z2_iv, Zmom_iv);
        iv_ld rZ2 = iv_sqr(rZ);
        iv_ld pow_4k = iv_pt(1.0L);
        for (int s = 0; s < 2 * k; s++) pow_4k = iv_mul(pow_4k, rZ2);
        iv_ld s_odd  = iv_div(pow_4k, iv_mul(iv_pt((long double)(4 * k + 1)), Zmom_iv));
        /* sum_{n > Zmom} (Z2/n)^{4k+2} / n^2 <= (Z2/Zmom)^{4k+2} / ((4k+3)*Zmom) */
        iv_ld pow_4kp2 = iv_mul(pow_4k, rZ2);
        iv_ld s_even = iv_div(pow_4kp2, iv_mul(iv_pt((long double)(4 * k + 3)), Zmom_iv));
        if (is_odd) {
            C_r[k]      = s_odd;
            C_r[KT + k] = iv_mul(S_sup_sq, s_even);
        } else {
            C_r[k]      = iv_mul(S_sup_sq, s_odd);
            C_r[KT + k] = s_even;
        }
    }

    /* Column norms ||V[:, r]||^2 */
    iv_ld *V_nsq = calloc((size_t)K_tay, sizeof(iv_ld));
    for (int i = 0; i < dim; i++) {
        for (int r = 0; r < K_tay; r++) {
            V_nsq[r] = iv_add(V_nsq[r], iv_sqr(V_iv[(size_t)i * K_tay + r]));
        }
    }
    iv_ld *w_r = malloc((size_t)K_tay * sizeof(iv_ld));
    iv_ld sum_w = iv_pt(0.0L);
    for (int r = 0; r < K_tay; r++) {
        iv_ld pr = iv_sqrt(iv_mul(C_r[r], V_nsq[r]));
        long double wpt = 0.5L * (pr.lo + pr.hi);
        if (wpt <= 0.0L) wpt = 1.0L;
        w_r[r] = iv_pt(wpt);
        sum_w = iv_add(sum_w, w_r[r]);
    }
    for (int r = 0; r < K_tay; r++) {
        iv_ld d_r = iv_div(iv_mul(sum_w, C_r[r]), w_r[r]);
        G_iv[r * K_tay + r] = iv_add(G_iv[r * K_tay + r], d_r);
    }

    /* Remainder sum_{m=N_mid+1..N_top, n>Z2} R_{mn}^2 */
    int Z_split = Z2 + 250;
    iv_ld w_z2 = iv_div(iv_mul(iv_pt((long double)(Z2 + 1)), IV_PI), a_iv);
    iv_ld S_sup_Z2 = iv_add(iv_div(IV_PI, iv_pt(4.0L)), iv_add(iv_div(iv_pt(1.0L), w_z2), prime_sum));
    iv_ld w_zs = iv_div(iv_mul(iv_pt((long double)(Z_split + 1)), IV_PI), a_iv);
    iv_ld S_sup_Zs = iv_add(iv_div(IV_PI, iv_pt(4.0L)), iv_add(iv_div(iv_pt(1.0L), w_zs), prime_sum));

    /* inv_n_tail = sum_{n > Z_split} n^{-(4*KT+2)} <= Z_split^{-(4*KT+1)} / (4*KT+1) */
    iv_ld Zs_iv = iv_pt((long double)Z_split);
    iv_ld Zsp1_iv = iv_pt((long double)(Z_split + 1));
    iv_ld two_over_pi_sq = iv_sqr(two_over_pi);

    iv_ld sum_R_sq = iv_pt(0.0L);
    for (int i = 0; i < dim; i++) {
        int m = N_mid + 1 + i;
        iv_ld m_iv = iv_pt((long double)m);
        iv_ld abs_Sm = iv_abs((iv_ld){ (long double)S_mid[m] - (long double)S_rad[m],
                                        (long double)S_mid[m] + (long double)S_rad[m] });
        iv_ld m_over_Zsp1 = iv_div(m_iv, Zsp1_iv);
        iv_ld r_m_z2 = iv_div(m_iv, Z2_iv);
        iv_ld m_over_Z2_2KT = iv_pt(1.0L);
        for (int k = 0; k < KT; k++) m_over_Z2_2KT = iv_mul(m_over_Z2_2KT, iv_sqr(r_m_z2));

        for (int n = Z2 + 1; n <= Z_split; n++) {
            iv_ld n_iv = iv_pt((long double)n);
            iv_ld Sn_ub = (n <= Zmom)
                ? iv_abs((iv_ld){ (long double)S_mid[n] - (long double)S_rad[n],
                                  (long double)S_mid[n] + (long double)S_rad[n] })
                : S_sup_Z2;
            iv_ld num = is_odd ? iv_add(iv_mul(n_iv, abs_Sm), iv_mul(m_iv, Sn_ub))
                               : iv_add(iv_mul(m_iv, abs_Sm), iv_mul(n_iv, Sn_ub));
            iv_ld Z2_over_n = iv_div(Z2_iv, n_iv);
            iv_ld z2n_2KT = iv_pt(1.0L);
            for (int k = 0; k < KT; k++) z2n_2KT = iv_mul(z2n_2KT, iv_sqr(Z2_over_n));
            iv_ld den = iv_sub(iv_sqr(n_iv), iv_sqr(m_iv));
            iv_ld r_ub = iv_div(iv_mul(two_over_pi, iv_mul(iv_mul(m_over_Z2_2KT, z2n_2KT), num)), den);
            sum_R_sq = iv_add(sum_R_sq, iv_sqr(r_ub));
        }

        /* Tail n > Z_split */
        iv_ld m_over_Zs = iv_div(m_iv, Zs_iv);
        iv_ld mZs_4KT = iv_pt(1.0L);
        for (int k = 0; k < 2 * KT; k++) mZs_4KT = iv_mul(mZs_4KT, iv_sqr(m_over_Zs));
        iv_ld one_minus_r2 = iv_sub(iv_pt(1.0L), iv_sqr(m_over_Zsp1));
        iv_ld cm = is_odd ? iv_add(abs_Sm, iv_mul(m_over_Zsp1, S_sup_Zs))
                          : iv_add(iv_mul(m_over_Zsp1, abs_Sm), S_sup_Zs);
        iv_ld tail_m = iv_div(
            iv_mul(two_over_pi_sq, iv_mul(mZs_4KT, iv_sqr(cm))),
            iv_mul(iv_sqr(one_minus_r2), iv_mul(iv_pt((long double)(4 * KT + 1)), Zs_iv)));
        sum_R_sq = iv_add(sum_R_sq, tail_m);
    }

    *rem_sq_ub_out = (double)sum_R_sq.hi;

    /* Convert V_iv -> V_mid_out (double) and compute Frobenius norm error bounds! */
    iv_ld V_frob_sq = iv_pt(0.0L), dV_frob_sq = iv_pt(0.0L);
    for (int i = 0; i < dim; i++) {
        for (int r = 0; r < K_tay; r++) {
            iv_ld v = V_iv[(size_t)i * K_tay + r];
            fesetround(FE_TONEAREST);
            double vm = (double)(0.5L * (v.lo + v.hi));
            fesetround(FE_UPWARD);
            V_mid_out[(size_t)i * K_tay + r] = vm;
            long double dv1 = v.hi - (long double)vm, dv2 = (long double)vm - v.lo;
            long double dv = (dv1 > dv2) ? dv1 : dv2;
            V_frob_sq = iv_add(V_frob_sq, iv_sqr(v));
            dV_frob_sq = iv_add(dV_frob_sq, iv_sqr(iv_pt(dv)));
        }
    }
    iv_ld M_frob_sq = iv_pt(0.0L), dM_frob_sq = iv_pt(0.0L);
    for (int i = 0; i < K_tay * K_tay; i++) {
        iv_ld g = G_iv[i];
        fesetround(FE_TONEAREST);
        double gm = (double)(0.5L * (g.lo + g.hi));
        fesetround(FE_UPWARD);
        M_mid_out[i] = gm;
        long double dg1 = g.hi - (long double)gm, dg2 = (long double)gm - g.lo;
        long double dg = (dg1 > dg2) ? dg1 : dg2;
        M_frob_sq = iv_add(M_frob_sq, iv_sqr(g));
        dM_frob_sq = iv_add(dM_frob_sq, iv_sqr(iv_pt(dg)));
    }
    iv_ld V_f = iv_sqrt(V_frob_sq), dV_f = iv_sqrt(dV_frob_sq);
    iv_ld M_f = iv_sqrt(M_frob_sq), dM_f = iv_sqrt(dM_frob_sq);
    /* Error in (V M V^T) before coeff_tay:
       || (V+dV)(M+dM)(V+dV)^T - V M V^T ||_F <= dM_f * (V_f + dV_f)^2 + M_f * (2*V_f*dV_f + dV_f^2) */
    iv_ld Vf_tot = iv_add(V_f, dV_f);
    iv_ld dVMVt = iv_add(iv_mul(dM_f, iv_sqr(Vf_tot)),
                         iv_mul(M_f, iv_add(iv_mul(iv_pt(2.0L), iv_mul(V_f, dV_f)), iv_sqr(dV_f))));
    *V_norm_sq_ub_out = (double)V_frob_sq.hi;
    *delta_tay_frob_out = (double)dVMVt.hi;

    free(V_iv); free(G_iv); free(C_r); free(V_nsq); free(w_r);
    fesetround(old_mode);
}

int rigor_gap_bounds(double mu2, double mu, double eta, double rem_sq_ub,
                     double *inv_gap_hi, double *inv_gap_sqrt_hi,
                     double *coeff_tay_hi, double *rem_diag_hi)
{
    int old_mode = fegetround();
    fesetround(FE_DOWNWARD);
    volatile double gap_dn = mu2 - mu;
    if (gap_dn <= 0.0) { fesetround(old_mode); return 0; }
    fesetround(FE_UPWARD);
    *inv_gap_hi = 1.0 / gap_dn;
    *inv_gap_sqrt_hi = sqrt(*inv_gap_hi);
    *coeff_tay_hi = (1.0 + eta) / gap_dn;
    *rem_diag_hi = ((1.0 + 1.0 / eta) / gap_dn) * rem_sq_ub;
    fesetround(old_mode);
    return 1;
}

double rigor_sqrt_up(double x) {
    int old_mode = fegetround();
    fesetround(FE_UPWARD);
    volatile double r = sqrt(x);
    fesetround(old_mode);
    return r;
}

double rigor_sum_sq_up(const double *arr, size_t n) {
    int old_mode = fegetround();
    fesetround(FE_UPWARD);
    double s = 0.0;
    for (size_t i = 0; i < n; i++) {
        volatile double v = arr[i];
        s += v * v;
    }
    fesetround(old_mode);
    return s;
}

double rigor_compute_rump_shift(
    int dim, const double *X_diag,
    double C1_frob, double B_frob, int K_ex, int n_chunks,
    double V_norm_sq_ub, double M_frob, double delta_tay_frob,
    double coeff_tay_hi, double inv_gap_hi, double inv_gap_sqrt_hi,
    double eps_S_c1, double eps_D_c1, double eps_S_all,
    double *c_rump_out, double *r_rump_out)
{
    (void)K_ex;
    int old_mode = fegetround();
    fesetround(FE_UPWARD);

    const double eps = 0x1.0p-53;
    const double eta = 0x1.0p-1074;

    double max_diag = 0.0;
    double sum_bd = 0.0;
    for (int j = 0; j < dim; j++) {
        if (X_diag[j] <= 0.0) { fesetround(old_mode); return -1.0; }
        if (X_diag[j] > max_diag) max_diag = X_diag[j];
        double k2 = (double)(j + 2);
        double num = k2 * eps;
        fesetround(FE_DOWNWARD);
        volatile double den = 1.0 - k2 * eps;
        fesetround(FE_UPWARD);
        double beta = num / den;
        fesetround(FE_DOWNWARD);
        volatile double omb = 1.0 - beta;
        fesetround(FE_UPWARD);
        double betap = beta / omb;
        sum_bd += betap * X_diag[j];
    }
    double M_const = 3.0 * (2.0 * (double)dim + max_diag);
    double underflow_term = (double)dim * M_const * eta;
    double c_rump = sum_bd + underflow_term;

    double d_dim = (double)dim;
    double gamma8 = (8.0 * eps) / (1.0 - 8.0 * eps);
    double inv_pi_hi = 1.0 / 3.141592653589793238;
    double dC1_in = sqrt(d_dim * (2.0 * eps_D_c1 * eps_D_c1 + 4.0 * eps_S_c1 * eps_S_c1));
    double dC1_fl = gamma8 * C1_frob;

    double log_dim_p2 = 2.0 + log(d_dim + 1.0);
    double dB_in = inv_gap_sqrt_hi * (2.0 * eps_S_all * inv_pi_hi) * sqrt(log_dim_p2);
    double dB_fl = gamma8 * B_frob;
    double dB = dB_in + dB_fl;
    double dBB_in = 2.0 * B_frob * dB + dB * dB;
    double k_chunk_eps = (128.0 * eps) / (1.0 - 128.0 * eps);
    double dBB_syrk = k_chunk_eps * (B_frob * B_frob) + (double)n_chunks * eps * (C1_frob + B_frob * B_frob);

    double k16_eps = (16.0 * eps) / (1.0 - 16.0 * eps);
    double dTay_in = coeff_tay_hi * delta_tay_frob;
    double dTay_fl = coeff_tay_hi * (2.0 * k16_eps * V_norm_sq_ub * M_frob) + eps * (C1_frob + B_frob * B_frob);

    double r_rump = dC1_in + dC1_fl + dBB_in + dBB_syrk + dTay_in + dTay_fl;
    r_rump += 16.0 * eps * max_diag * sqrt(d_dim);

    *c_rump_out = c_rump;
    *r_rump_out = r_rump;
    double s_total = c_rump + r_rump;
    fesetround(old_mode);
    return s_total;
}

int rigor_shift_diag_down(double *X, int dim, double s_total) {
    int old_mode = fegetround();
    fesetround(FE_DOWNWARD);
    int diag_ok = 1;
    for (int i = 0; i < dim; i++) {
        volatile double d_shifted = X[(size_t)i * dim + i] - s_total;
        X[(size_t)i * dim + i] = d_shifted;
        if (!(d_shifted > 0.0)) diag_ok = 0;
    }
    fesetround(old_mode);
    return diag_ok;
}

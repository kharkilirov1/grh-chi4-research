"""
Rigorous interval enclosures of Re/Im psi(3/4 + i*w/2) and Re psi'(3/4 + i*w/2)
using recurrence + Stirling asymptotic expansion with explicit remainder bound,
computed strictly in real mpmath interval arithmetic (mp.iv).
"""

import mpmath as mp


def _iv_cos_bound(theta_iv):
    """
    Rigorous interval enclosure of cos(theta) for theta_iv in [0, pi/2].
    Since cos is monotone decreasing on [0, pi/2], we can evaluate at endpoints
    or call mp.iv.cos directly (which is rigorous in mpmath).
    """
    return mp.iv.cos(theta_iv)


def _iv_atan2_pos(y_iv, x_iv):
    """
    Rigorous enclosure of theta = arg(x + i*y) for x_iv.a > 0, y_iv.a >= 0.
    Uses monotonicity of atan2(y, x) for x > 0, y >= 0:
      theta in [atan2(y_lo, x_hi), atan2(y_hi, x_lo)] (and <= pi/2).
    """
    assert x_iv.a > 0 and y_iv.a >= 0
    if y_iv.b == 0:
        return mp.iv.mpf(0)
    th_lo = mp.iv.atan2(mp.iv.mpf(y_iv.a), mp.iv.mpf(x_iv.b)).a
    th_hi = mp.iv.atan2(mp.iv.mpf(y_iv.b), mp.iv.mpf(x_iv.a)).b
    half_pi_hi = (mp.iv.pi / 2).b
    if th_hi > half_pi_hi:
        th_hi = half_pi_hi
    return mp.iv.mpf([th_lo, th_hi])


def _exact_bernoulli_iv(k_max):
    """
    Compute exact rational Bernoulli numbers B_{2k} for k = 1 .. k_max
    using Akiyama-Tanigawa or mp.bernoulli converted from exact integer/rational,
    Wait: we can compute exact rational B_m via standard recurrence
      sum_{j=0}^{m} C(m+1, j) B_j = 0  (for m >= 1, B_0 = 1)
    and return mp.iv.mpf(num) / mp.iv.mpf(den) so there is zero heuristic error!
    """
    from fractions import Fraction
    B = [Fraction(1)]
    for m in range(1, 2 * k_max + 1):
        if m > 1 and (m & 1):
            B.append(Fraction(0))
            continue
        # sum_{j=0}^{m-1} C(m+1, j) B_j + (m+1) B_m = 0
        s = Fraction(0)
        c = 1  # C(m+1, 0)
        for j in range(m):
            if B[j] != 0:
                s += c * B[j]
            c = c * (m + 1 - j) // (j + 1)
        B.append(-s / (m + 1))
    out = {}
    for k in range(1, k_max + 1):
        bk = B[2 * k]
        out[k] = mp.iv.mpf(bk.numerator) / mp.iv.mpf(bk.denominator)
    return out


_BERN_CACHE = {}


def _get_bernoulli_iv(k_max, dps):
    key = (k_max, dps)
    if key not in _BERN_CACHE:
        _BERN_CACHE[key] = _exact_bernoulli_iv(k_max)
    return _BERN_CACHE[key]


def _c_inv(re_iv, im_iv):
    """Complex interval reciprocal 1 / (re + i*im) in real interval arithmetic."""
    denom = re_iv * re_iv + im_iv * im_iv
    return re_iv / denom, -im_iv / denom


def _c_mul(a_re, a_im, b_re, b_im):
    """Complex interval multiplication."""
    return a_re * b_re - a_im * b_im, a_re * b_im + a_im * b_re


def _c_sq(a_re, a_im):
    """Complex interval squaring (tighter than _c_mul for Re part)."""
    return a_re * a_re - a_im * a_im, 2 * a_re * a_im


def psi_0_1_3q_iv(w_iv, K=None, n_stirling=None, im_only=False):
    """
    Rigorous real-interval enclosures of:
      (re_psi0, im_psi0, re_psi1)
    at z = 3/4 + i * w / 2, where w_iv >= 0 is a real mp.iv interval.
    If im_only=True, returns (None, im_psi0, None) skipping psi1 work.

    Uses:
      psi(z)  = psi(z + K) - sum_{j=0}^{K-1} 1 / (z + j)
      psi'(z) = psi'(z + K) + sum_{j=0}^{K-1} 1 / (z + j)^2
    and Stirling's asymptotic series at W = z + K with explicit remainder bound:
      |R_0| <= |B_{2n+2}| / ((2n+2) |W|^{2n+2}) * sec^{2n+2}(arg(W)/2)
      |R_1| <= |B_{2n+2}| / |W|^{2n+3} * sec^{2n+3}(arg(W)/2)
    for Re(W) > 0.
    """
    w_iv = mp.iv.mpf(w_iv)
    if w_iv.a < 0:
        raise ValueError("w_iv must be >= 0")

    x0 = mp.iv.mpf(3) / 4
    y0 = w_iv / 2

    # Dynamically choose K and n_stirling based on mp.iv.dps and |z| so remainder < 10^-(dps+12)
    dps = mp.iv.dps
    if K is None or n_stirling is None:
        import math
        R_min = 1.15 * dps + 18.0
        req_W = 1.45 * R_min
        y_min = float(y0.a)
        if K is None:
            if y_min >= req_W:
                K = 0
            else:
                K = max(0, int(math.ceil(math.sqrt(max(0.0, req_W * req_W - y_min * y_min)))))
        if n_stirling is None:
            W_eff = math.hypot(K + 0.75, y_min) / math.sqrt(2.0)
            # Remainder ~ ((2n+2)/(2*pi*e*W_eff))^(2n+2) < 10^-(dps+12)
            # Roughly 2n+2 >= (dps+15) / log10(W_eff / 3) for moderate n:
            if W_eff >= 250.0:
                n_est = int(math.ceil((dps + 15) / (2.0 * max(0.5, math.log10(W_eff / 10.0)))))
                n_stirling = max(10, min(n_est, int(math.ceil(0.35 * req_W))))
            else:
                n_stirling = max(22, int(math.ceil(0.34 * req_W)))

    bern = _get_bernoulli_iv(n_stirling + 1, dps)

    # Recurrence sums: sum_{j=0}^{K-1} 1/(z+j) and sum_{j=0}^{K-1} 1/(z+j)^2
    sum0_re = mp.iv.mpf(0)
    sum0_im = mp.iv.mpf(0)
    sum1_re = mp.iv.mpf(0)
    sum1_im = mp.iv.mpf(0)

    y2 = y0 * y0
    for j in range(K):
        xj = x0 + j
        denom = xj * xj + y2
        inv_re = xj / denom
        inv_im = -y0 / denom
        sum0_re += inv_re
        sum0_im += inv_im
        if not im_only:
            sq_re, sq_im = _c_sq(inv_re, inv_im)
            sum1_re += sq_re
            sum1_im += sq_im

    # Shifted argument W = (3/4 + K) + i * (w/2)
    W_re = x0 + K
    W_im = y0
    W_abs2 = W_re * W_re + W_im * W_im
    W_abs = mp.iv.sqrt(W_abs2)

    theta = _iv_atan2_pos(W_im, W_re)

    # 1/W and 1/W^2
    invW_re, invW_im = _c_inv(W_re, W_im)
    invW2_re, invW2_im = _c_sq(invW_re, invW_im)

    psi0_W_im = theta - invW_im / 2
    if not im_only:
        logW_re = mp.iv.log(W_abs2) / 2
        psi0_W_re = logW_re - invW_re / 2
        psi1_W_re = invW_re + invW2_re / 2
        psi1_W_im = invW_im + invW2_im / 2

    # Powers of W^{-2}: p2k = W^{-2k}, p2kp1 = W^{-(2k+1)}
    p_re = invW2_re
    p_im = invW2_im
    for k in range(1, n_stirling + 1):
        Bk = bern[k]
        c0 = Bk / (2 * k)
        psi0_W_im -= c0 * p_im
        if not im_only:
            psi0_W_re -= c0 * p_re
            p1_re, p1_im = _c_mul(p_re, p_im, invW_re, invW_im)
            psi1_W_re += Bk * p1_re
            psi1_W_im += Bk * p1_im

        if k < n_stirling:
            p_re, p_im = _c_mul(p_re, p_im, invW2_re, invW2_im)

    B_next_abs = abs(bern[n_stirling + 1])
    cos_half = mp.iv.cos(theta / 2)
    sec_half = 1 / cos_half
    fac = sec_half / W_abs
    m0 = 2 * n_stirling + 2
    fac_m0 = fac ** m0

    rem0_ub = (B_next_abs / m0 * fac_m0).b
    rem0_iv = mp.iv.mpf([-rem0_ub, rem0_ub])
    im_psi0 = psi0_W_im + rem0_iv - sum0_im

    if im_only:
        return None, im_psi0, None

    fac_m1 = fac_m0 * fac
    rem1_ub = (B_next_abs * fac_m1).b
    rem1_iv = mp.iv.mpf([-rem1_ub, rem1_ub])
    re_psi0 = psi0_W_re + rem0_iv - sum0_re
    re_psi1 = psi1_W_re + rem1_iv + sum1_re

    return re_psi0, im_psi0, re_psi1


def psi_0_1_real_3q_iv(dps=None):
    """Convenience wrapper for w = 0 (z = 3/4)."""
    return psi_0_1_3q_iv(mp.iv.mpf(0))

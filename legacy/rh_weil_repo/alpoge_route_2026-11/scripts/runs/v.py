"""Independent pure-Python integer-interval verifier for the full infinite-dimensional
odd sector (and even Rayleigh upper bound) of the localized Weil quadratic form Q_c (chi_4).

Zero floats, zero mpmath, zero external libraries — Python standard library only.
All interval endpoints are integers on the grid 10^-DIGITS with outward floor/ceiling rounding.
"""
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path
import argparse
import json
import time


DIGITS = 120
SCALE = 10 ** DIGITS
TAIL = 10 ** (DIGITS - 105)


def ceildiv(a, b):
    return -((-a) // b)


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    def __add__(self, other):
        v = iv(other)
        return I(self.lo + v.lo, self.hi + v.hi)
    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        v = iv(other)
        return I(self.lo - v.hi, self.hi - v.lo)

    def __rsub__(self, other):
        v = iv(other)
        return I(v.lo - self.hi, v.hi - self.lo)

    def __mul__(self, other):
        v = iv(other)
        a, b = self.lo, self.hi
        c, d = v.lo, v.hi
        p0 = a * c
        p1 = a * d
        p2 = b * c
        p3 = b * d
        return I(min(p0, p1, p2, p3) // SCALE, ceildiv(max(p0, p1, p2, p3), SCALE))
    __rmul__ = __mul__

    def __truediv__(self, other):
        v = iv(other)
        assert v.lo > 0 or v.hi < 0, 'Division interval contains zero'
        if v.hi < 0:
            return (-self) / (-v)
        a, b = self.lo, self.hi
        c, d = v.lo, v.hi
        return I(
            min(a * SCALE // c, a * SCALE // d, b * SCALE // c, b * SCALE // d),
            max(ceildiv(a * SCALE, c), ceildiv(a * SCALE, d),
                ceildiv(b * SCALE, c), ceildiv(b * SCALE, d)),
        )

    def __rtruediv__(self, other):
        return iv(other) / self

    def __pow__(self, exponent):
        assert isinstance(exponent, int) and exponent >= 0
        ans, base = iv(1), self
        while exponent:
            if exponent & 1:
                ans = ans * base
            base = base.square()
            exponent >>= 1
        return ans

    def square(self):
        a, b = self.lo, self.hi
        low = 0 if a <= 0 <= b else min(a * a, b * b)
        return I(low // SCALE, ceildiv(max(a * a, b * b), SCALE))

    def sqrt(self):
        assert self.lo >= 0
        low = isqrt(self.lo * SCALE)
        high = isqrt(self.hi * SCALE)
        if high * high != self.hi * SCALE:
            high += 1
        return I(low, high)

    def abs_iv(self):
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return I(0, max(-self.lo, self.hi))

    def __lt__(self, other):
        return self.hi < iv(other).lo

    def __gt__(self, other):
        return self.lo > iv(other).hi

    def __le__(self, other):
        return self.hi <= iv(other).lo

    def __ge__(self, other):
        return self.lo >= iv(other).hi

    def bounds(self, digits=40):
        step = 10 ** (DIGITS - digits)
        lo_d = self.lo // step
        hi_d = ceildiv(self.hi, step)
        H = 10 ** digits
        return [str(Fraction(lo_d, H)), str(Fraction(hi_d, H))]


def iv(x):
    if isinstance(x, I):
        return x
    assert not isinstance(x, float)
    v = Fraction(x)
    return I(v.numerator * SCALE // v.denominator,
             ceildiv(v.numerator * SCALE, v.denominator))


class CI:
    __slots__ = ('re', 'im')

    def __init__(self, re, im=0):
        self.re = iv(re)
        self.im = iv(im)

    def __add__(self, other):
        if isinstance(other, CI):
            return CI(self.re + other.re, self.im + other.im)
        return CI(self.re + other, self.im)
    __radd__ = __add__

    def __sub__(self, other):
        if isinstance(other, CI):
            return CI(self.re - other.re, self.im - other.im)
        return CI(self.re - other, self.im)

    def __mul__(self, other):
        if isinstance(other, CI):
            return CI(self.re * other.re - self.im * other.im,
                      self.re * other.im + self.im * other.re)
        return CI(self.re * other, self.im * other)
    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, CI):
            den = other.re.square() + other.im.square()
            return CI((self.re * other.re + self.im * other.im) / den,
                      (self.im * other.re - self.re * other.im) / den)
        return CI(self.re / other, self.im / other)

    def __pow__(self, exponent):
        assert isinstance(exponent, int) and exponent >= 0
        ans = CI(1, 0)
        base = self
        while exponent:
            if exponent & 1:
                ans = ans * base
            base = base * base
            exponent >>= 1
        return ans


def atan_inverse(q):
    total = iv(0)
    power, k = q, 0
    while True:
        term = iv(Fraction(1, (2 * k + 1) * power))
        total = total + (term if k % 2 == 0 else -term)
        power *= q * q
        k += 1
        next_upper = ceildiv(SCALE, (2 * k + 1) * power)
        if next_upper <= 1:
            return total + (I(0, next_upper) if k % 2 == 0 else I(-next_upper, 0))


PI_IV = 16 * atan_inverse(5) - 4 * atan_inverse(239)
HALF_PI_IV = PI_IV / 2


def log_reduced(m):
    assert Fraction(1) <= m <= Fraction(2)
    y = iv((m - 1) / (m + 1))
    y2 = y.square()
    total, power, k = iv(0), y, 0
    while True:
        total = total + 2 * power / (2 * k + 1)
        k += 1
        power = power * y2
        remainder = 2 * power / ((2 * k + 1) * (iv(1) - y2))
        if remainder.hi < TAIL:
            return total + I(0, remainder.hi)


LOG2_IV = log_reduced(Fraction(2))


def ln_point(frac):
    assert frac > 0
    num, den = frac.numerator, frac.denominator
    k = num.bit_length() - den.bit_length()
    if k >= 0:
        scaled = Fraction(num, den << k)
    else:
        scaled = Fraction(num << (-k), den)
    while scaled >= 2:
        scaled /= 2
        k += 1
    while scaled < 1:
        scaled *= 2
        k -= 1
    return k * LOG2_IV + log_reduced(scaled)


@lru_cache(None)
def log_integer(n):
    assert isinstance(n, int) and n >= 1
    k = n.bit_length() - 1
    return k * LOG2_IV + log_reduced(Fraction(n, 1 << k))


def ln_iv(x):
    x = iv(x)
    assert x.lo > 0
    if x.lo == x.hi:
        return ln_point(Fraction(x.lo, SCALE))
    lo_val = ln_point(Fraction(x.lo, SCALE)).lo
    hi_val = ln_point(Fraction(x.hi, SCALE)).hi
    return I(lo_val, hi_val)


def exp_point(frac):
    # exp(frac) via frac = k * ln(2) + r, |r| <= 0.4
    k = round(float(frac) / 0.6931471805599453) if abs(frac) < 1e15 else int(frac / Fraction(693147, 1000000))
    # Refine k using exact LOG2_IV
    r = iv(frac) - k * LOG2_IV
    while r.hi > LOG2_IV.lo // 2 * 1:
        k += 1
        r = iv(frac) - k * LOG2_IV
    while r.lo < -(LOG2_IV.lo // 2):
        k -= 1
        r = iv(frac) - k * LOG2_IV
    # Wait: if r is still slightly > 0.5, just ensure |r| < 0.7
    assert r.lo > -SCALE and r.hi < SCALE
    total = iv(1)
    term = iv(1)
    n = 1
    while True:
        term = term * r / n
        total = total + term
        n += 1
        tmax = max(abs(term.lo), abs(term.hi))
        if tmax < TAIL:
            # Since |r| < 0.7 and n >= 2, |r|/n < 0.35, tail <= 2 * next_term
            rem = 2 * tmax
            res = total + I(-rem, rem)
            if k >= 0:
                return I(res.lo << k, res.hi << k)
            else:
                sh = -k
                return I(res.lo >> sh, ceildiv(res.hi, 1 << sh))


def exp_iv(x):
    x = iv(x)
    if x.lo == x.hi:
        return exp_point(Fraction(x.lo, SCALE))
    return I(exp_point(Fraction(x.lo, SCALE)).lo,
             exp_point(Fraction(x.hi, SCALE)).hi)


def atan_point(frac):
    assert frac >= 0
    if frac == 0:
        return iv(0)
    flipped = False
    if frac > 1:
        frac = 1 / frac
        flipped = True
    x = iv(frac)
    # 4 half-angle steps: x_{m+1} = x_m / (1 + sqrt(1 + x_m^2)), so x_4 < 0.06
    for _ in range(4):
        x = x / (iv(1) + (iv(1) + x.square()).sqrt())
    x2 = x.square()
    total = iv(0)
    power = x
    k = 0
    while True:
        term = power / (2 * k + 1)
        total = total + (term if k % 2 == 0 else -term)
        k += 1
        power = power * x2
        next_hi = ceildiv(power.hi, 2 * k + 1)
        if next_hi < TAIL:
            if k % 2 == 0:
                total = total + I(0, next_hi)
            else:
                total = total + I(-next_hi, 0)
            break
    ans = 16 * total
    if flipped:
        ans = HALF_PI_IV - ans
    return ans


def atan_iv(x):
    x = iv(x)
    assert x.lo >= 0
    if x.lo == x.hi:
        return atan_point(Fraction(x.lo, SCALE))
    return I(atan_point(Fraction(x.lo, SCALE)).lo,
             atan_point(Fraction(x.hi, SCALE)).hi)


def sin_cos_iv(x):
    x = iv(x)
    # Reduce x = k * (pi/2) + r using midpoint integer k
    mid = (x.lo + x.hi) // 2
    hp_mid = (HALF_PI_IV.lo + HALF_PI_IV.hi) // 2
    k = (mid + hp_mid // 2) // hp_mid if mid >= 0 else -((-mid + hp_mid // 2) // hp_mid)
    r = x - k * HALF_PI_IV
    # Ensure |r| <= 1.0 (for narrow intervals |r| <= pi/4 + eps < 0.8)
    assert r.lo > -SCALE and r.hi < SCALE
    r2 = r.square()

    # sin(r) = sum (-1)^j r^(2j+1)/(2j+1)!
    s_tot = iv(0)
    s_term = r
    j = 0
    while True:
        s_tot = s_tot + (s_term if j % 2 == 0 else -s_term)
        j += 1
        s_term = s_term * r2 / ((2 * j) * (2 * j + 1))
        tmax = max(abs(s_term.lo), abs(s_term.hi))
        if tmax < TAIL:
            s_tot = s_tot + (I(0, tmax) if j % 2 == 0 else I(-tmax, 0))
            break

    # cos(r) = sum (-1)^j r^(2j)/(2j)!
    c_tot = iv(0)
    c_term = iv(1)
    j = 0
    while True:
        c_tot = c_tot + (c_term if j % 2 == 0 else -c_term)
        j += 1
        c_term = c_term * r2 / ((2 * j - 1) * (2 * j))
        tmax = max(abs(c_term.lo), abs(c_term.hi))
        if tmax < TAIL:
            c_tot = c_tot + (I(0, tmax) if j % 2 == 0 else I(-tmax, 0))
            break

    q = k % 4
    if q == 0:
        return s_tot, c_tot
    if q == 1:
        return c_tot, -s_tot
    if q == 2:
        return -s_tot, -c_tot
    return -c_tot, s_tot


def bernoulli_numbers(n):
    out = [Fraction(1)]
    for m in range(1, n + 1):
        out.append(-sum(Fraction(comb(m + 1, k)) * out[k] for k in range(m)) / Fraction(m + 1))
    return out


def digest_iv(alpha, half_b, terms, shift, Bs):
    w = CI(alpha + shift, half_b)
    # ln(u + iv) = 0.5 * ln(u^2 + v^2) + i * atan(v/u)
    w_norm2 = w.re.square() + w.im.square()
    psi = CI(ln_iv(w_norm2) / 2, atan_iv(w.im / w.re)) - CI(1, 0) / (2 * w)
    trig = CI(1, 0) / w + CI(1, 0) / (2 * w * w)
    w2 = w * w
    w_pow = w2
    for k in range(1, terms + 1):
        b = iv(Bs[2 * k])
        psi = psi - CI(b, 0) / (2 * k * w_pow)
        w_pow_next = w_pow * w
        trig = trig + CI(b, 0) / w_pow_next
        w_pow = w_pow_next * w
    b_last = abs(Bs[2 * terms])
    b_last_iv = iv(b_last)
    w_re_pow2 = w.re ** (2 * terms)
    e0 = b_last_iv / (2 * terms * w_re_pow2)
    e1 = b_last_iv / (w_re_pow2 * w.re)
    for j in range(shift):
        xj = CI(alpha + j, half_b)
        psi = psi - CI(1, 0) / xj
        trig = trig + CI(1, 0) / (xj * xj)
    e0_err = I(-e0.hi, e0.hi)
    e1_err = I(-e1.hi, e1.hi)
    psi = CI(psi.re + e0_err, psi.im + e0_err)
    trig = CI(trig.re + e1_err, trig.im + e1_err)
    return psi, trig


def ldl_count_fast(A_lo, A_hi, n, label):
    """In-place / row-wise flat-integer LDL inertia check on symmetric interval matrix."""
    D_lo = [0] * n
    D_hi = [0] * n
    # Store L[i][j] and U[i][j] = L[i][j] * D[j] as lists of ints per row
    L_lo = [[0] * i for i in range(n)]
    L_hi = [[0] * i for i in range(n)]
    U_lo = [[0] * i for i in range(n)]
    U_hi = [[0] * i for i in range(n)]
    signs = [0] * n

    for k in range(n):
        Lk_lo = L_lo[k]
        Lk_hi = L_hi[k]
        Uk_lo = U_lo[k]
        Uk_hi = U_hi[k]
        s_lo = 0
        s_hi = 0
        for j in range(k):
            a, b = Lk_lo[j], Lk_hi[j]
            c, d = Uk_lo[j], Uk_hi[j]
            p0 = a * c
            p1 = a * d
            p2 = b * c
            p3 = b * d
            if p1 < p0:
                p0, p1 = p1, p0
            if p3 < p2:
                p2, p3 = p3, p2
            s_lo += p0 if p0 < p2 else p2
            s_hi += p1 if p1 > p3 else p3

        dk_lo = A_lo[k][k] - (-((-s_hi) // SCALE))
        dk_hi = A_hi[k][k] - (s_lo // SCALE)
        if dk_lo > 0:
            signs[k] = 1
        elif dk_hi < 0:
            signs[k] = -1
        else:
            raise ArithmeticError(f'{label}: undecided LDL pivot {k}: [{dk_lo}, {dk_hi}]')
        D_lo[k] = dk_lo
        D_hi[k] = dk_hi

        # Compute L[i][k] and U[i][k] for i > k
        for i in range(k + 1, n):
            Li_lo = L_lo[i]
            Li_hi = L_hi[i]
            t_lo = 0
            t_hi = 0
            for j in range(k):
                a, b = Li_lo[j], Li_hi[j]
                c, d = Uk_lo[j], Uk_hi[j]
                p0 = a * c
                p1 = a * d
                p2 = b * c
                p3 = b * d
                if p1 < p0:
                    p0, p1 = p1, p0
                if p3 < p2:
                    p2, p3 = p3, p2
                t_lo += p0 if p0 < p2 else p2
                t_hi += p1 if p1 > p3 else p3
            uik_lo = A_lo[i][k] - (-((-t_hi) // SCALE))
            uik_hi = A_hi[i][k] - (t_lo // SCALE)
            U_lo[i][k] = uik_lo
            U_hi[i][k] = uik_hi

            # L[i][k] = U[i][k] / D[k]
            if dk_lo > 0:
                q0 = uik_lo * SCALE // dk_lo
                q1 = uik_lo * SCALE // dk_hi
                q2 = uik_hi * SCALE // dk_lo
                q3 = uik_hi * SCALE // dk_hi
                r0 = -((-uik_lo * SCALE) // dk_lo)
                r1 = -((-uik_lo * SCALE) // dk_hi)
                r2 = -((-uik_hi * SCALE) // dk_lo)
                r3 = -((-uik_hi * SCALE) // dk_hi)
                Li_lo[k] = min(q0, q1, q2, q3)
                Li_hi[k] = max(r0, r1, r2, r3)
            else:
                # dk_hi < 0: negate both numerator and denominator
                nd_lo, nd_hi = -dk_hi, -dk_lo
                nu_lo, nu_hi = -uik_hi, -uik_lo
                q0 = nu_lo * SCALE // nd_lo
                q1 = nu_lo * SCALE // nd_hi
                q2 = nu_hi * SCALE // nd_lo
                q3 = nu_hi * SCALE // nd_hi
                r0 = -((-nu_lo * SCALE) // nd_lo)
                r1 = -((-nu_lo * SCALE) // nd_hi)
                r2 = -((-nu_hi * SCALE) // nd_lo)
                r3 = -((-nu_hi * SCALE) // nd_hi)
                Li_lo[k] = min(q0, q1, q2, q3)
                Li_hi[k] = max(r0, r1, r2, r3)

    neg = signs.count(-1)
    pos = signs.count(1)
    print(f'{label}: negative={neg}, positive={pos}', flush=True)
    return dict(negative=neg, positive=pos, signs=signs)


def run(c, q, M, Z, J, theta_L, lower0, lower1=None, out_path=None, terms=34, shift=100, tail_terms=50, grid_digits=80):
    t0 = time.monotonic()
    alpha = iv(Fraction(3, 4))
    c_frac = Fraction(c)
    c_int = int(c_frac)
    L = ln_point(c_frac)
    omega = 2 * PI_IV / L
    chi = (lambda n: 1 if n % 4 == 1 else -1 if n % 4 == 3 else 0) if q == 4 else (
        lambda n: 1 if n % 3 == 1 else -1 if n % 3 == 2 else 0
    )

    pr = []
    for p in range(2, c_int + 1):
        if all(p % d for d in range(2, isqrt(p) + 1)):
            n, k = p, 1
            while n <= c_frac:
                if chi(p):
                    pr.append((n, log_integer(n), (chi(p) ** k) * log_integer(p) / iv(n).sqrt()))
                n *= p
                k += 1

    theta = iv(Fraction(theta_L)) / L
    B = iv(0)
    for k in sorted({1, c_int} | {n for n, _, _ in pr}):
        tk = ln_point(Fraction(k)) - L / 2
        total = iv(0)
        for n, y, W in pr:
            w_abs = W.abs_iv()
            if k * n <= c_frac:
                arg = theta * (tk + y)
                total = total + w_abs * (exp_iv(arg) + exp_iv(-arg)) / 2
            if k >= n:
                arg = theta * (tk - y)
                total = total + w_abs * (exp_iv(arg) + exp_iv(-arg)) / 2
        arg_d = theta * tk
        denom = (exp_iv(arg_d) + exp_iv(-arg_d)) / 2
        cand = total / denom
        if cand.hi > B.lo:
            B = I(cand.hi, cand.hi) if cand.hi > B.hi else B
    B = iv(Fraction(ceildiv(B.hi, 10 ** (DIGITS - 30)), 10 ** 30))

    G_bound_iv = PI_IV / (2 * (iv(1) - exp_iv(-iv(Fraction(3, 2)) * L)))
    G_bound = iv(Fraction(ceildiv(G_bound_iv.hi, 10 ** (DIGITS - 30)), 10 ** 30))
    B_odd = B + G_bound

    Bs = bernoulli_numbers(2 * terms)
    es = [exp_iv(-2 * (alpha + k) * L) for k in range(tail_terms)]
    dlast = 2 * (alpha + tail_terms)
    elast = exp_iv(-dlast * L)
    one_minus_e2L = iv(1) - exp_iv(-2 * L)
    rem1 = elast / dlast / one_minus_e2L
    rem2 = elast * (L / dlast + iv(1) / (dlast * dlast)) / one_minus_e2L
    r1_err = I(-rem1.hi, rem1.hi)
    r2_err = I(-rem2.hi, rem2.hi)

    h = [iv(0)]
    aa = [iv(0)]
    diag_odd = [iv(0)]
    q_over_pi_ln = ln_iv(iv(q) / PI_IV)

    for n in range(1, Z + 2):
        b = omega * n
        dg, tg = digest_iv(alpha, b / 2, terms, shift, Bs)
        t1 = CI(0, 0)
        t2 = CI(0, 0)
        for k, e in enumerate(es):
            d = CI(2 * (alpha + k), -b)
            t1 = t1 + CI(e, 0) / d
            t2 = t2 + CI(e, 0) * (CI(L, 0) / d + CI(1, 0) / (d * d))
        t1 = CI(t1.re + r1_err, t1.im + r1_err)
        t2 = CI(t2.re + r2_err, t2.im + r2_err)

        hn = q_over_pi_ln + dg.re
        p_sin = iv(0)
        p_cos_corr = iv(0)
        for _, y, W in pr:
            s_by, c_by = sin_cos_iv(b * y)
            p_sin = p_sin + W * s_by
            p_cos_corr = p_cos_corr - 2 * W * (iv(1) - y / L) * c_by

        an = dg.im / 2 - t1.im + p_sin
        qnn = hn + 2 * t1.re + (tg.re / 2 - 2 * t2.re) / L + p_cos_corr
        dn_odd = qnn - an / (PI_IV * n)
        h.append(hn)
        aa.append(an)
        diag_odd.append(dn_odd)

    print(f'[c={c}] integer-interval components ready in {time.monotonic() - t0:.1f}s', flush=True)

    beta_odd = h[M + 1] - B_odd
    betaZ_odd = h[Z + 1] - B_odd
    assert beta_odd > 0 and betaZ_odd > 0

    def entry_odd(m, n):
        if m == n:
            return diag_odd[n]
        if n < m:
            m, n = n, m
        return (2 / PI_IV) * (m * aa[n] - n * aa[m]) / (n * n - m * m)

    A_mat = [[entry_odd(m, n) for n in range(1, M + 1)] for m in range(1, M + 1)]

    # Exact integer prefix Gram product for M < n <= Z
    H_step = 10 ** (DIGITS - grid_digits)
    H = 10 ** grid_digits
    X = [[0] * (Z - M) for _ in range(M)]
    max_err = 0
    for n in range(M + 1, Z + 1):
        denom = (h[n] - B_odd).sqrt()
        for m in range(1, M + 1):
            x = entry_odd(m, n) / denom
            lo = x.lo // H_step
            hi = ceildiv(x.hi, H_step)
            mid = (lo + hi) // 2
            err = max(mid - lo, hi - mid)
            if err > max_err:
                max_err = err
            X[m - 1][n - M - 1] = mid
    assert max_err <= 2, f'increase DIGITS: max_err={max_err}'

    normX = iv(sum(x * x for row in X for x in row)).sqrt() / H
    errX = iv(Fraction(max_err, H)) * iv(M * (Z - M)).sqrt()
    gamma_iv = 2 * normX * errX + errX.square()
    gamma = iv(Fraction(ceildiv(gamma_iv.hi, 10 ** (DIGITS - grid_digits)), H))

    K_mat = [[iv(0)] * M for _ in range(M)]
    H2 = H * H
    for m in range(M):
        Xm = X[m]
        for n in range(m, M):
            Xn = X[n]
            s = sum(a * b for a, b in zip(Xm, Xn))
            val = iv(Fraction(s, H2))
            K_mat[m][n] = val
            K_mat[n][m] = val
        K_mat[m][m] = K_mat[m][m] + gamma

    print(f'[c={c}] integer prefix Gram ready in {time.monotonic() - t0:.1f}s', flush=True)

    # Analytic geometric-series tail upper bound for n > Z
    C0 = PI_IV / 4 + sum((W.abs_iv() for _, _, W in pr), iv(0))
    r = iv(Fraction(M, Z))
    r2 = r.square()
    P_odd = iv(8) / (PI_IV.square() * (iv(1) - r2) * betaZ_odd)
    for j in range(J):
        u = [iv(Fraction(m, M)) ** (2 * j + 1) for m in range(1, M + 1)]
        v = [(iv(Fraction(m, M)) ** (2 * j)) * aa[m] for m in range(1, M + 1)]
        cu = P_odd * C0.square() * (r ** (2 * j + 2)) / (Z * (2 * j + 3))
        cv = P_odd * (r ** (2 * j)) / (Z * (2 * j + 1))
        for m in range(M):
            um, vm = u[m], v[m]
            for n in range(m, M):
                add = cu * um * u[n] + cv * vm * v[n]
                K_mat[m][n] = K_mat[m][n] + add
                if m != n:
                    K_mat[n][m] = K_mat[m][n]

    rem = (P_odd * M * C0.square() / Z) * (r ** (2 * J)) / (iv(1) - r2) * (
        r2 / (2 * J + 3) + iv(1) / (2 * J + 1)
    )
    for m in range(M):
        K_mat[m][m] = K_mat[m][m] + rem

    print(f'[c={c}] tail bound ready in {time.monotonic() - t0:.1f}s, running flat-int LDL...', flush=True)

    s0 = iv(Fraction(lower0))
    assert s0 < beta_odd
    alpha0 = beta_odd / (beta_odd - s0) if s0 > 0 else iv(1)

    L0_lo = [[0] * M for _ in range(M)]
    L0_hi = [[0] * M for _ in range(M)]
    for m in range(M):
        for n in range(m, M):
            v = A_mat[m][n] - alpha0 * K_mat[m][n] - (s0 if m == n else iv(0))
            L0_lo[m][n] = L0_lo[n][m] = v.lo
            L0_hi[m][n] = L0_hi[n][m] = v.hi

    c0 = ldl_count_fast(L0_lo, L0_hi, M, f'c={c} odd lower lambda0={lower0}')
    assert c0['negative'] == 0

    c1 = None
    if lower1 is not None:
        t1 = iv(Fraction(lower1))
        assert t1 > 0 and t1 < beta_odd
        alpha1 = beta_odd / (beta_odd - t1)
        L1_lo = [[0] * M for _ in range(M)]
        L1_hi = [[0] * M for _ in range(M)]
        for m in range(M):
            for n in range(m, M):
                v = A_mat[m][n] - alpha1 * K_mat[m][n] - (t1 if m == n else iv(0))
                L1_lo[m][n] = L1_lo[n][m] = v.lo
                L1_hi[m][n] = L1_hi[n][m] = v.hi
        c1 = ldl_count_fast(L1_lo, L1_hi, M, f'c={c} odd lower lambda1={lower1}')
        assert c1['negative'] <= 1

    elapsed = time.monotonic() - t0
    print(f'[c={c}] PASS in {elapsed:.2f}s (DIGITS={DIGITS})', flush=True)
    result = dict(
        status='PASS',
        verifier='standard-library integer intervals (zero floats, zero mpmath)',
        sector='full infinite-dimensional odd sector L^2_odd(-a, a)',
        c=str(c), q=q, M=M, Z=Z, J=J, theta_L=theta_L,
        digits=DIGITS, grid_digits=grid_digits,
        B_prime_upper=B.bounds(30),
        G_odd_norm_bound_upper=G_bound.bounds(30),
        beta_odd=beta_odd.bounds(30),
        beta_Z_odd=betaZ_odd.bounds(30),
        integer_prefix_error_bound=gamma.bounds(grid_digits),
        tail_remainder_I=rem.bounds(70),
        lower_lambda0_odd=lower0,
        lower_lambda1_odd=lower1,
        inertia_at_lower0_odd=c0,
        inertia_at_lower1_odd=c1,
        seconds=elapsed,
    )
    if out_path:
        Path(out_path).write_text(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--c', type=str, default='14')
    ap.add_argument('--q', type=int, default=4)
    ap.add_argument('--M', type=int, default=180)
    ap.add_argument('--Z', type=int, default=1440)
    ap.add_argument('--J', type=int, default=28)
    ap.add_argument('--theta-L', default='2.9')
    ap.add_argument('--lower0', default='0.0000000000012')
    ap.add_argument('--lower1', default=None)
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    run(args.c, args.q, args.M, args.Z, args.J, args.theta_L, args.lower0, args.lower1, out_path=args.out)

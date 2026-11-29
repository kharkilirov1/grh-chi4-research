"""Independent negative-witness verifier for Q_c^DH using ONLY Python's standard library.

Zero floats, zero mpmath, zero external libraries.
All interval endpoints are integers on the grid 10^-110. Every arithmetic and
transcendental operation rounds strictly outwards via integer floor/ceiling.
  - pi: Machin's alternating series 16*atan(1/5) - 4*atan(1/239)
  - sqrt: exact integer isqrt
  - ln(x) (x > 0): dyadic reduction + positive atanh series with geometric tail
  - exp(x): halving to |y| <= 1/2 + Taylor series with geometric tail + repeated squaring
  - sin(x), cos(x): integer reduction mod 2*pi + Taylor series with explicit remainder
  - atan(t): half-angle reduction to |t| <= 1/8 + Taylor series with explicit remainder
  - psi_0, psi_1: argument shift R=120 + Euler--Maclaurin (2J=60) with exact Fraction
    Bernoulli numbers and explicit periodic-Bernoulli remainder bounds.
  - kappa, Lambda_DH(n): exact algebraic formula and Dirichlet convolution in intervals.

Verifies w^T A_M(c) w < 0 for a stored rational cosine trial vector w, proving
unconditionally that Q_c^DH is NOT positive semidefinite on L^2([-a, a]) (a = (log c)/2),
hence c_DH^natural < c.
"""
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path
import argparse
import hashlib
import json
import time

DIGITS = 110
SCALE = 10 ** DIGITS
TAIL = 10 ** (DIGITS - 98)  # 1e-98 stopping tolerance


def ceildiv(a, b):
    return -((-a) // b)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi, f"Invalid interval [{self.lo}, {self.hi}]"

    def __add__(self, other):
        v = iv(other)
        return I(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return iv(other) + (-self)

    def __mul__(self, other):
        v = iv(other)
        a, b, c, d = self.lo, self.hi, v.lo, v.hi
        p1, p2, p3, p4 = a * c, a * d, b * c, b * d
        return I(min(p1, p2, p3, p4) // SCALE, ceildiv(max(p1, p2, p3, p4), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        v = iv(other)
        assert v.lo > 0 or v.hi < 0, "Division interval contains zero"
        if v.hi < 0:
            return (-self) / (-v)
        a, b, c, d = self.lo, self.hi, v.lo, v.hi
        lo = min(a * SCALE // c, a * SCALE // d, b * SCALE // c, b * SCALE // d)
        hi = max(ceildiv(a * SCALE, c), ceildiv(a * SCALE, d),
                 ceildiv(b * SCALE, c), ceildiv(b * SCALE, d))
        return I(lo, hi)

    def __rtruediv__(self, other):
        return iv(other) / self

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo * self.lo, self.hi * self.hi)
        high = max(self.lo * self.lo, self.hi * self.hi)
        return I(low // SCALE, ceildiv(high, SCALE))

    def sqrt(self):
        assert self.lo >= 0, "sqrt of negative interval"
        low = isqrt(self.lo * SCALE)
        high = isqrt(self.hi * SCALE)
        if high * high != self.hi * SCALE:
            high += 1
        return I(low, high)

    def abs_upper(self):
        return max(-self.lo, self.hi)

    def __lt__(self, other):
        return self.hi < iv(other).lo

    def __gt__(self, other):
        return self.lo > iv(other).hi

    def bounds(self, digits=50):
        step = 10 ** (DIGITS - digits)
        lo_d = self.lo // step
        hi_d = ceildiv(self.hi, step)
        scale_d = 10 ** digits
        def fmt(n):
            sign = "-" if n < 0 else ""
            a, b = divmod(abs(n), scale_d)
            return f"{sign}{a}.{str(b).zfill(digits)}"
        return [fmt(lo_d), fmt(hi_d)]


def iv(x):
    if isinstance(x, I):
        return x
    assert not isinstance(x, float), "Floats are strictly forbidden!"
    v = Fraction(x)
    return I(v.numerator * SCALE // v.denominator,
             ceildiv(v.numerator * SCALE, v.denominator))


class CI:
    """Complex outward interval (re + i * im)."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = iv(re)
        self.im = iv(im)

    def __add__(self, o):
        if not isinstance(o, CI):
            o = CI(o)
        return CI(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        if not isinstance(o, CI):
            o = CI(o)
        return CI(self.re - o.re, self.im - o.im)

    def __neg__(self):
        return CI(-self.re, -self.im)

    def __mul__(self, o):
        if not isinstance(o, CI):
            v = iv(o)
            return CI(self.re * v, self.im * v)
        return CI(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def inv(self):
        denom = self.re.square() + self.im.square()
        return CI(self.re / denom, (-self.im) / denom)

    def __truediv__(self, o):
        if not isinstance(o, CI):
            v = iv(o)
            return CI(self.re / v, self.im / v)
        return self * o.inv()


# --- Transcendental functions in pure integer intervals ---

def atan_inverse_int(q):
    total = iv(0)
    power, k = q, 0
    while True:
        term = iv(Fraction(1, (2 * k + 1) * power))
        total = total + term if k % 2 == 0 else total - term
        power *= q * q
        k += 1
        next_upper = ceildiv(SCALE, (2 * k + 1) * power)
        if next_upper <= 1:
            return total + (I(0, next_upper) if k % 2 == 0 else I(-next_upper, 0))


PI = 16 * atan_inverse_int(5) - 4 * atan_inverse_int(239)
TWO_PI = PI + PI
HALF_PI = PI / 2


def log_reduced_iv(m):
    """ln(m) for interval m subset [1/2, 2] using y = (m-1)/(m+1) and atanh series."""
    # Ensure |y| <= 1/3
    y = (m - 1) / (m + 1)
    y2 = y.square()
    assert y2.hi < SCALE // 4, f"log_reduced_iv out of range: y2.hi={y2.hi}"
    total = iv(0)
    power = y
    k = 0
    while True:
        total = total + (2 * power) / (2 * k + 1)
        k += 1
        power = power * y2
        # Remainder <= 2 * |y|^{2k+1} / ((2k+1)*(1 - |y|^2))
        rem_hi = (2 * I(0, power.abs_upper()) / ((2 * k + 1) * (iv(1) - y2))).hi
        if rem_hi < TAIL:
            return total + I(-rem_hi, rem_hi)


LOG2 = log_reduced_iv(iv(2))


def log_pos_iv(x):
    """ln(x) for strictly positive interval x > 0."""
    x = iv(x)
    assert x.lo > 0, "log of non-positive interval"
    # Choose integer k so that x / 2^k lies in [0.7, 1.5]
    # Midpoint in integer units: mid_scaled / SCALE
    mid = (x.lo + x.hi) // 2
    # Approximate log2(mid / SCALE) = mid.bit_length() - SCALE.bit_length()
    k = mid.bit_length() - SCALE.bit_length()
    if k >= 0:
        pow2 = 1 << k
        m = I(x.lo // pow2, ceildiv(x.hi, pow2))
    else:
        pow2 = 1 << (-k)
        m = I(x.lo * pow2, x.hi * pow2)
    # Fine adjust if m.lo < 0.6*SCALE or m.hi > 1.6*SCALE
    while m.hi > (3 * SCALE) // 2:
        m = I(m.lo // 2, ceildiv(m.hi, 2))
        k += 1
    while m.lo < (3 * SCALE) // 4:
        m = I(m.lo * 2, m.hi * 2)
        k -= 1
    return k * LOG2 + log_reduced_iv(m)


@lru_cache(None)
def log_integer(n):
    assert isinstance(n, int) and n >= 1
    return log_pos_iv(iv(n))


def exp_iv(x):
    """exp(x) via halving to |y| <= 1/2, Taylor series, and repeated squaring."""
    x = iv(x)
    k = 0
    y = x
    while y.abs_upper() > SCALE // 2:
        y = I(y.lo // 2, ceildiv(y.hi, 2))
        k += 1
    total = iv(1)
    term = iv(1)
    n = 0
    while True:
        n += 1
        term = (term * y) / n
        total = total + term
        # Since |y| <= 1/2 and n >= 1, sum_{j>n} |y|^j/j! <= |y|^n/n! * (|y|/(n+1)) / (1 - |y|/(n+2)) <= term_abs
        rem = term.abs_upper()
        if rem < TAIL:
            total = total + I(-rem, rem)
            break
    for _ in range(k):
        total = total.square()
    return total


def sin_cos_iv(x):
    """Return (sin(x), cos(x)) via integer reduction mod 2*pi and Taylor series."""
    x = iv(x)
    # Reduce x by an exact integer multiple of 2*pi
    mid_x = (x.lo + x.hi) // 2
    mid_2pi = (TWO_PI.lo + TWO_PI.hi) // 2
    k = (mid_x + mid_2pi // 2) // mid_2pi if mid_x >= 0 else -((-mid_x + mid_2pi // 2) // mid_2pi)
    u = x - k * TWO_PI
    # Further halve u if needed? Direct Taylor for |u| <= 4 is super fast (~85 terms)
    # To avoid interval wrapping/blowup, halve u so |u| <= 1/4, then double-angle!
    p = 0
    v = u
    while v.abs_upper() > SCALE // 4:
        v = I(v.lo // 2, ceildiv(v.hi, 2))
        p += 1
    v2 = v.square()
    # sin(v) = v * sum (-1)^j v^{2j}/(2j+1)!, cos(v) = sum (-1)^j v^{2j}/(2j)!
    s_tot = v
    c_tot = iv(1)
    s_term = v
    c_term = iv(1)
    j = 0
    while True:
        j += 1
        c_term = -(c_term * v2) / ((2 * j - 1) * (2 * j))
        s_term = -(s_term * v2) / ((2 * j) * (2 * j + 1))
        c_tot = c_tot + c_term
        s_tot = s_tot + s_term
        rem_c = c_term.abs_upper()
        rem_s = s_term.abs_upper()
        if rem_c < TAIL and rem_s < TAIL:
            c_tot = c_tot + I(-rem_c, rem_c)
            s_tot = s_tot + I(-rem_s, rem_s)
            break
    # Double-angle formulas: sin(2a) = 2 sin(a) cos(a), cos(2a) = cos^2(a) - sin^2(a)
    for _ in range(p):
        s_new = 2 * s_tot * c_tot
        c_new = c_tot.square() - s_tot.square()
        s_tot, c_tot = s_new, c_new
    return s_tot, c_tot


def atan_small_iv(t):
    """atan(t) for |t| <= 1/8 via Taylor series."""
    t = iv(t)
    assert t.abs_upper() <= SCALE // 8
    t2 = t.square()
    total = t
    power = t
    k = 0
    while True:
        k += 1
        power = -(power * t2)
        term = power / (2 * k + 1)
        total = total + term
        rem = term.abs_upper()
        if rem < TAIL:
            return total + I(-rem, rem)


def atan_iv(t):
    """atan(t) for any real interval t."""
    t = iv(t)
    if t.lo > SCALE:
        return HALF_PI - atan_iv(iv(1) / t)
    if t.hi < -SCALE:
        return -HALF_PI - atan_iv(iv(1) / t)
    # Half-angle reduction: atan(t) = 2 * atan(t / (1 + sqrt(1 + t^2)))
    mult = 1
    u = t
    while u.abs_upper() > SCALE // 8:
        u = u / (iv(1) + (iv(1) + u.square()).sqrt())
        mult *= 2
    return mult * atan_small_iv(u)


def ln_complex_right_iv(w):
    """Principal ln(w) for complex interval w with Re(w) > 0."""
    assert w.re.lo > 0, "ln_complex_right_iv requires Re(w) > 0"
    r2 = w.re.square() + w.im.square()
    re_ln = log_pos_iv(r2) / 2
    im_ln = atan_iv(w.im / w.re)
    return CI(re_ln, im_ln)


def bernoulli_numbers(n):
    out = [Fraction(1)]
    for m in range(1, n + 1):
        out.append(-sum(Fraction(comb(m + 1, k)) * out[k] for k in range(m)) / Fraction(m + 1))
    return out


def digest_int(x, terms, shift, Bs):
    """psi_0(x) and psi_1(x) via shift + Euler--Maclaurin with explicit remainders."""
    w = CI(x.re + shift, x.im)
    inv_w = w.inv()
    inv_w2 = inv_w * inv_w
    psi = ln_complex_right_iv(w) - inv_w / 2
    trig = inv_w + inv_w2 / 2
    # Powers of inv_w^(2k)
    p2k = inv_w2
    for k in range(1, terms + 1):
        b = iv(Bs[2 * k])
        psi = psi - (p2k * b) / (2 * k)
        trig = trig + (p2k * inv_w) * b
        if k < terms:
            p2k = p2k * inv_w2
    # Remainder bounds: |R_psi| <= |B_{2J}|/(2J Re(w)^{2J}), |R_psi'| <= |B_{2J}|/Re(w)^{2J+1}
    b_last = iv(abs(Bs[2 * terms]))
    # Compute Re(w)^{2*terms} via integer power
    rw = w.re
    rw2 = rw.square()
    rw_pow = iv(1)
    base, exp = rw2, terms
    while exp:
        if exp & 1:
            rw_pow = rw_pow * base
        base = base.square()
        exp >>= 1
    e0 = (b_last / (2 * terms * rw_pow)).hi
    e1 = (b_last / (rw_pow * rw)).hi
    for j in range(shift):
        xj = CI(x.re + j, x.im)
        inv_xj = xj.inv()
        psi = psi - inv_xj
        trig = trig + inv_xj * inv_xj
    psi = CI(psi.re + I(-e0, e0), psi.im + I(-e0, e0))
    trig = CI(trig.re + I(-e1, e1), trig.im + I(-e1, e1))
    return psi, trig


def compute_lambda_dh_int(N_max):
    s5 = iv(5).sqrt()
    kappa = ((iv(10) - 2 * s5).sqrt() - 2) / (s5 - 1)
    a = [iv(0)] * (N_max + 1)
    for n in range(1, N_max + 1):
        r = n % 5
        if r == 1:
            a[n] = iv(1)
        elif r == 2:
            a[n] = kappa
        elif r == 3:
            a[n] = -kappa
        elif r == 4:
            a[n] = iv(-1)
    Lam = [iv(0)] * (N_max + 1)
    for n in range(2, N_max + 1):
        if n % 5 == 0:
            Lam[n] = iv(0)
            continue
        s = a[n] * log_integer(n)
        for d in range(2, n):
            if n % d == 0:
                s = s - a[d] * Lam[n // d]
        Lam[n] = s
    return kappa, Lam


def verify_witness_file(witness_file, out_file, terms=30, shift=120, tail_terms=50):
    start = time.monotonic()
    p = Path(witness_file)
    raw = json.loads(p.read_text())
    c_frac = Fraction(raw["c"])
    M = int(raw["M"])
    w_fracs = [Fraction(s) for s in raw["w_rational"]]
    assert len(w_fracs) == M + 1
    assert raw["sector"] == "even"

    c = iv(c_frac)
    L = log_pos_iv(c)
    omega = TWO_PI / L
    q = iv(5)
    alpha = iv(Fraction(3, 4))
    log_q_over_pi = log_pos_iv(q / PI)

    N_int = (c_frac.numerator - 1) // c_frac.denominator
    kappa, Lam = compute_lambda_dh_int(N_int)
    pr = []
    for n in range(2, N_int + 1):
        if n % 5 != 0:
            pr.append((n, log_integer(n), Lam[n] / iv(n).sqrt()))

    Bs = bernoulli_numbers(2 * terms)
    es = [exp_iv(-2 * (alpha + k) * L) for k in range(tail_terms)]
    dlast = 2 * (alpha + tail_terms)
    elast = exp_iv(-dlast * L)
    one_m_e2L = iv(1) - exp_iv(-2 * L)
    rem1 = (elast / dlast / one_m_e2L).hi
    rem2 = (elast * (L / dlast + iv(1) / dlast.square()) / one_m_e2L).hi

    aa = []
    diag = []
    for n in range(M + 1):
        b = omega * n
        dg, tg = digest_int(CI(alpha, b / 2), terms, shift, Bs)
        t1 = CI(0, 0)
        t2 = CI(0, 0)
        for k, e in enumerate(es):
            d = CI(2 * (alpha + k), -b)
            inv_d = d.inv()
            t1 = t1 + inv_d * e
            t2 = t2 + (inv_d * L + inv_d * inv_d) * e
        t1 = CI(t1.re + I(-rem1, rem1), t1.im + I(-rem1, rem1))
        t2 = CI(t2.re + I(-rem2, rem2), t2.im + I(-rem2, rem2))
        hn = log_q_over_pi + dg.re
        an = dg.im / 2 - t1.im
        dn = hn + 2 * t1.re + (tg.re / 2 - 2 * t2.re) / L
        for _, y, W in pr:
            s_by, c_by = sin_cos_iv(b * y)
            an = an + W * s_by
            dn = dn - 2 * W * (iv(1) - y / L) * c_by
        if n > 0:
            dn = dn + an / (PI * n)
        aa.append(an)
        diag.append(dn)

    sqrt2 = iv(2).sqrt()
    w = [iv(f) for f in w_fracs]
    norm2 = iv(0)
    for x in w:
        norm2 = norm2 + x.square()

    quad = iv(0)
    for m in range(M + 1):
        quad = quad + diag[m] * w[m].square()
        scale = sqrt2 if m == 0 else iv(2)
        for n in range(m + 1, M + 1):
            A_mn = (scale / PI) * (n * aa[n] - m * aa[m]) / (n * n - m * m)
            quad = quad + 2 * A_mn * w[m] * w[n]
    rayleigh = quad / norm2

    assert norm2 > 0, "Norm squared not strictly positive"
    assert quad < 0, f"Quadratic form NOT strictly negative: {quad.bounds()}"
    assert rayleigh < 0, f"Rayleigh quotient NOT strictly negative: {rayleigh.bounds()}"

    result = {
        "status": "PASS",
        "verifier": "pure Python standard-library integer intervals (zero floats, zero mpmath)",
        "interval_grid_decimal_digits": DIGITS,
        "euler_maclaurin_shift": shift,
        "euler_maclaurin_terms": terms,
        "exp_tail_terms": tail_terms,
        "c": str(c_frac),
        "M": M,
        "num_modes": M + 1,
        "witness_file": p.name,
        "witness_sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
        "pi": PI.bounds(40),
        "kappa": kappa.bounds(40),
        "w_norm_squared": norm2.bounds(40),
        "quadratic_form_wTAw": quad.bounds(50),
        "rayleigh_quotient": rayleigh.bounds(50),
        "seconds": round(time.monotonic() - start, 3),
    }
    Path(out_file).write_text(json.dumps(result, indent=2))
    print(f"INTEGER PASS c={c_frac} (M={M}): Rayleigh in [{result['rayleigh_quotient'][0]}, {result['rayleigh_quotient'][1]}] ({result['seconds']}s)", flush=True)
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", default="dh_neg_c31_witness.json")
    ap.add_argument("--out", default="dh_neg_c31_certificate_integers.json")
    args = ap.parse_args()
    verify_witness_file(args.witness, args.out)

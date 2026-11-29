"""Independent pure-integer certificate verifier for Track 2 generalizations.

Uses ONLY Python's standard library (int, Fraction, math.isqrt, hashlib, json).
All interval endpoints are exact Python integers on the grid 10^-300. Every
arithmetic operation rounds outwards via integer floor/ceiling. No float is
permitted anywhere in verification (`assert not isinstance(x, float)` and
`assert isinstance(lo, int) and isinstance(hi, int)`).

Verifies five rigorous computer-assisted theorems documented in
PROOF_generalized_obstruction.md:
  1. chi4_c29_sharp: Minimal integer threshold c=29 (odd prime 29 == 1 mod 4)
     for the exact first odd prolate function with sharp cutoff.
  2. chi4_c30_sharp_and_C1: Minimal even integer threshold c=30 for the exact
     first odd prolate function, BOTH sharp cutoff O(x^-1) AND C^1-smoothed
     continuous cutoff O(x^-2) via tilde_psi(x) = psi(x) - psi(1)*x.
  3. chi4_c48_C1: Survival of the Kronecker-Hurwitz obstruction at O(x^-2)
     under C^1-smoothed continuous cutoff for the exact c=48 prolate function,
     with rigorous uniform C^1 error bound ||u' - psi'||_inf via D^2 graph norm.
  4. zeta_c5_unregularized_real_rooted: Unregularized zeta(s) (q=1, even first
     prolate mode psi_0 at c=5, b=10*pi): certifies alpha_raw > 6e11 >> sum n^-1/2,
     establishing the Rouche asymptotic real-rootedness dichotomy.
  5. zeta_c31_c32_pole_free: Pole-free/regularized zeta(s) obstruction at
     minimal Liouville-odd thresholds c=31 and c=32 (lambda(31)=lambda(32)=-1).
"""
from fractions import Fraction
from functools import lru_cache
from math import isqrt
from pathlib import Path
import hashlib
import json
import time

DIGITS = 300
SCALE = 10**DIGITS
TAIL = 10**(DIGITS - 250)


def ceildiv(a, b):
    assert isinstance(a, int) and isinstance(b, int) and b > 0
    return -((-a) // b)


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        hi = lo if hi is None else hi
        assert isinstance(lo, int) and isinstance(hi, int), 'Endpoints must be int'
        assert lo <= hi, 'Inverted interval'
        self.lo = lo
        self.hi = hi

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
        p = (self.lo * v.lo, self.lo * v.hi, self.hi * v.lo, self.hi * v.hi)
        return I(min(p) // SCALE, ceildiv(max(p), SCALE))
    __rmul__ = __mul__

    def __truediv__(self, other):
        v = iv(other)
        assert v.lo > 0 or v.hi < 0, 'Division interval contains zero'
        if v.hi < 0:
            return (-self) / (-v)
        q_lo = min(a * SCALE // b for a in (self.lo, self.hi) for b in (v.lo, v.hi))
        q_hi = max(ceildiv(a * SCALE, b) for a in (self.lo, self.hi) for b in (v.lo, v.hi))
        return I(q_lo, q_hi)

    def __rtruediv__(self, other):
        return iv(other) / self

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo * self.lo, self.hi * self.hi)
        return I(low // SCALE, ceildiv(max(self.lo * self.lo, self.hi * self.hi), SCALE))

    def sqrt(self):
        assert self.lo >= 0, 'Square root of negative interval'
        low = isqrt(self.lo * SCALE)
        high = isqrt(self.hi * SCALE)
        if high * high != self.hi * SCALE:
            high += 1
        return I(low, high)

    def __lt__(self, other):
        return self.hi < iv(other).lo

    def __gt__(self, other):
        return self.lo > iv(other).hi

    def bounds(self, show_digits=40):
        def decimal(n):
            sign = '-' if n < 0 else ''
            a, b = divmod(abs(n), SCALE)
            frac = str(b).zfill(DIGITS)[:show_digits]
            return f'{sign}{a}.{frac}'
        return [decimal(self.lo), decimal(self.hi)]


def iv(x):
    if isinstance(x, I):
        return x
    assert not isinstance(x, float), 'Floating-point input forbidden'
    v = Fraction(x)
    return I(v.numerator * SCALE // v.denominator,
             ceildiv(v.numerator * SCALE, v.denominator))


def atan_inverse(q):
    assert isinstance(q, int) and q >= 2
    total = iv(0)
    power, k = q, 0
    while True:
        term = iv(Fraction(1, (2 * k + 1) * power))
        total += term if k % 2 == 0 else -term
        power *= q * q
        k += 1
        next_upper = ceildiv(SCALE, (2 * k + 1) * power)
        if next_upper <= 1:
            return total + (I(0, next_upper) if k % 2 == 0 else I(-next_upper, 0))


def log_reduced(m):
    assert isinstance(m, Fraction) and Fraction(1) <= m <= Fraction(2)
    y = iv((m - 1) / (m + 1))
    y2 = y.square()
    total, power, k = iv(0), y, 0
    while True:
        total += 2 * power / (2 * k + 1)
        k += 1
        power *= y2
        remainder = 2 * power / ((2 * k + 1) * (1 - y2))
        if remainder.hi < TAIL:
            return total + I(0, remainder.hi)


LOG2 = log_reduced(Fraction(2))


@lru_cache(None)
def log_integer(n):
    assert isinstance(n, int) and n >= 1
    k = n.bit_length() - 1
    return k * LOG2 + log_reduced(Fraction(n, 2**k))


def hyperbolic(x, odd=False):
    x = iv(x)
    x2 = x.square()
    assert x2 < 4
    term, total, k = iv(1), iv(1), 0
    while True:
        den = (2 * k + 2) * (2 * k + 3) if odd else (2 * k + 1) * (2 * k + 2)
        term = term * x2 / den
        k += 1
        if term.hi < TAIL:
            enclosed = total + I(0, 2 * term.hi)
            return x * enclosed if odd else enclosed
        total += term


def polynomial_l2_norm2(coeff, parity):
    out = [iv(0)] * (2 * len(coeff) - 1)
    for i in range(parity, len(coeff), 2):
        ci = coeff[i]
        for j in range(parity, len(coeff), 2):
            out[i + j] += ci * coeff[j]
    return sum((2 * out[k] / (k + 1) for k in range(0, len(out), 2)), iv(0))


def apply_H(poly, b2, e_shift=None):
    out = [iv(0)] * (len(poly) + 2)
    for j, v in enumerate(poly):
        diag = j * (j + 1) if e_shift is None else (j * (j + 1) - e_shift)
        out[j] += diag * v
        if j >= 2:
            out[j - 2] -= (j * (j - 1)) * v
        out[j + 2] += b2 * v
    return out


def eval_poly(coeff, x):
    ans = iv(0)
    for v in reversed(coeff):
        ans = ans * x + v
    return ans


def eval_poly_deriv(coeff, x):
    ans = iv(0)
    for k in range(len(coeff) - 1, 0, -1):
        ans = ans * x + k * coeff[k]
    return ans


def liouville(n):
    assert isinstance(n, int) and n >= 1
    sign = 1
    d = 2
    while d * d <= n:
        while n % d == 0:
            n //= d
            sign = -sign
        d += 1
    if n > 1:
        sign = -sign
    return sign


def chi4(n):
    return 1 if n % 4 == 1 else (-1 if n % 4 == 3 else 0)


def certify_prolate_mode(raw_coeff, parity, K, b2, T_gap, tau_limit,
                         e_bounds, r_bound_str, compute_c1=False):
    """Certify exact prolate eigenfunction psi, ||u - psi||_inf, and optionally ||u' - psi'||_inf."""
    f = [Fraction(v) for v in raw_coeff]
    deg_max = 2 * (K - 1) + parity
    assert len(f) >= deg_max + 1
    assert all(f[k] == 0 for k in range(len(f)) if (k % 2 != parity or k > deg_max))
    p = [iv(v) for v in f]

    if parity == 1:
        e = iv(2 - 6 * f[3] / f[1])
    else:
        e = iv(-2 * f[2] / f[0])
    assert e > e_bounds[0] and e < e_bounds[1]

    norm2 = polynomial_l2_norm2(p, parity)
    assert norm2 > '0.999' and norm2 < '1.001'
    norm = norm2.sqrt()

    rho_unnorm = apply_H(p, b2, e_shift=e)
    residual2 = polynomial_l2_norm2(rho_unnorm, parity) / norm2
    rb = iv(r_bound_str)
    assert residual2 < rb.square()

    # Schur complement + LDL inertia on the K x K Legendre block
    link2 = lambda l: Fraction((l + 1)**2, (2 * l + 1) * (2 * l + 3))
    l_last = 2 * (K - 1) + parity
    l_comp = l_last + 2
    beta2 = b2.square() * link2(l_last) * link2(l_last + 1)
    tau = beta2 / (l_comp * (l_comp + 1) - T_gap)
    assert tau < tau_limit

    shift = T_gap + tau_limit
    pivot, negatives = None, 0
    for k in range(K):
        l = 2 * k + parity
        l_diag = link2(l) + (link2(l - 1) if l >= 1 else Fraction(0))
        current = l * (l + 1) + b2 * l_diag - shift
        if k > 0:
            current -= b2.square() * link2(l - 2) * link2(l - 1) / pivot
        assert current < 0 or current > 0, f'Zero pivot at k={k}'
        if current < 0:
            negatives += 1
        pivot = current
    assert negatives == 1

    # L^2 and C^0 graph-norm error bounds
    assert e + rb < T_gap
    delta0 = iv(2).sqrt() * rb / (T_gap - e)
    deltaH = e * delta0 + 2 * rb
    deltaD = deltaH + b2 * delta0
    c0_err = delta0 + deltaD  # ||u - psi||_inf <= ||(1+D)(u-psi)||_2

    out = dict(
        e=e, norm2=norm2, residual2=residual2, tau=tau, negatives=negatives,
        u=[v / norm for v in p], c0_err=c0_err,
    )

    if compute_c1:
        # Compute ||H rho||_2 / ||P||_2 directly on the exact residual polynomial
        H_rho_unnorm = apply_H(rho_unnorm, b2, e_shift=None)
        rH2 = polynomial_l2_norm2(H_rho_unnorm, parity) / norm2
        rH = rH2.sqrt()
        deltaH2 = e * deltaH + rb * (e + rb) + rH
        deltaD2 = (deltaH2 + b2 * deltaH + b2 * deltaD
                   + 2 * b2 * (deltaD * delta0).sqrt() + 4 * b2 * delta0)
        c1_err = (delta0 + 2 * deltaD + deltaD2) / (2 * iv(2).sqrt())
        out['rH'] = rH
        out['c1_err'] = c1_err

    return out


def certify_imaginary_root(alpha_iv, c, odd_only, y_lo_str, y_hi_str, deriv_min_str):
    a = log_integer(c) / 2
    ns = range(1, c + 1, 2) if odd_only else range(1, c + 1)

    def g(y, derivative=False):
        if derivative:
            return alpha_iv * a * hyperbolic(a * y, True) + sum((
                liouville(n) * (a - log_integer(n)) * hyperbolic((a - log_integer(n)) * y, True) / iv(n).sqrt()
                for n in ns), iv(0))
        return alpha_iv * hyperbolic(a * y, False) + sum((
            liouville(n) * hyperbolic((a - log_integer(n)) * y, False) / iv(n).sqrt()
            for n in ns), iv(0))

    y_lo, y_hi = iv(y_lo_str), iv(y_hi_str)
    val_lo, val_hi = g(y_lo), g(y_hi)
    deriv = g(I(y_lo.lo, y_hi.hi), True)
    assert val_lo < 0 and val_hi > 0 and deriv > iv(deriv_min_str)
    return dict(
        enclosure=[y_lo_str, y_hi_str],
        g_at_lower=val_lo.bounds(15),
        g_at_upper=val_hi.bounds(15),
        derivative_on_interval=deriv.bounds(15),
    )


def rational_A_B_S(c, odd_only):
    ns = list(range(1, c + 1, 2) if odd_only else range(1, c + 1))
    A_exact = sum((Fraction(liouville(n), n) for n in ns), Fraction(0))
    S_exact = sum(liouville(n) for n in ns)
    B_upper = Fraction(0)
    for n in ns:
        k = isqrt(n * 10000**2)
        B_upper += Fraction(10000, k) if liouville(n) > 0 else -Fraction(10000, k + 1)
    return A_exact, B_upper, S_exact


def main():
    t0 = time.monotonic()
    root = Path(__file__).resolve().parent
    src = root / 'prolate_inputs.json'
    inputs = json.loads(src.read_text())
    pi = 16 * atan_inverse(5) - 4 * atan_inverse(239)
    pi2 = pi.square()

    cert = dict(
        status='RUNNING',
        verifier='pure stdlib Python integer outward-rounded intervals (zero float)',
        interval_grid_decimal_digits=DIGITS,
        inputs_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
        pi=pi.bounds(35),
        theorems={},
    )

    # ------------------------------------------------------------------
    # 1. chi4 at c = 29 (minimal integer threshold; 29 == 1 mod 4 prime)
    # ------------------------------------------------------------------
    b2_29 = iv(Fraction(29**2, 4)) * pi2
    m29 = certify_prolate_mode(
        inputs['chi4_c29']['coeff'], parity=1, K=80, b2=b2_29,
        T_gap=250, tau_limit=50, e_bounds=(134, 135), r_bound_str='1e-75',
    )
    assert m29['c0_err'] < '1e-70'
    eta29 = I(-m29['c0_err'].hi, m29['c0_err'].hi)
    u29 = m29['u']
    psi1_29 = eval_poly(u29, iv(1)) + eta29
    assert psi1_29 > 0
    num29 = sum((chi4(n) * eval_poly(u29, iv(Fraction(n, 29))) for n in range(1, 30, 2)), iv(0)) + 15 * eta29
    alpha29 = num29 / (iv(29).sqrt() * psi1_29)
    assert alpha29 > '0.9710' and alpha29 < '0.9712'
    A29, B29_up, S29 = rational_A_B_S(29, odd_only=True)
    assert B29_up < -Fraction(103, 100)
    root29 = certify_imaginary_root(alpha29, 29, True, '0.1696', '0.1698', '0.5')
    cert['theorems']['chi4_c29_sharp'] = dict(
        c=29, q=4, parity='odd',
        e=m29['e'].bounds(15), residual_norm_upper='1e-75',
        schur_tau=m29['tau'].bounds(10), negative_pivots=m29['negatives'],
        c0_error_upper_certified='1e-70',
        alpha=alpha29.bounds(15),
        A_exact=str(A29), B_rational_upper=str(B29_up), S_exact=S29,
        imaginary_root=root29,
    )
    print('PASS 1/5: chi4_c29_sharp', flush=True)

    # ------------------------------------------------------------------
    # 2. chi4 at c = 30 (minimal even integer; BOTH sharp AND C^1)
    # ------------------------------------------------------------------
    b2_30 = iv(225) * pi2
    m30 = certify_prolate_mode(
        inputs['chi4_c30']['coeff'], parity=1, K=80, b2=b2_30,
        T_gap=250, tau_limit=50, e_bounds=(139, 140), r_bound_str='1e-75',
        compute_c1=True,
    )
    assert m30['c0_err'] < '1e-70' and m30['c1_err'] < '1e-65'
    eta0_30 = I(-m30['c0_err'].hi, m30['c0_err'].hi)
    eta1_30 = I(-m30['c1_err'].hi, m30['c1_err'].hi)
    u30 = m30['u']
    psi1_30 = eval_poly(u30, iv(1)) + eta0_30
    assert psi1_30 > 0
    num30 = sum((chi4(n) * eval_poly(u30, iv(Fraction(n, 30))) for n in range(1, 31, 2)), iv(0)) + 15 * eta0_30
    alpha30 = num30 / (iv(30).sqrt() * psi1_30)
    assert alpha30 > '0.9932' and alpha30 < '0.9935'
    root30_sharp = certify_imaginary_root(alpha30, 30, True, '0.1310', '0.1312', '0.4')

    # C^1 smoothing: tilde_psi(x) = psi(x) - psi(1)*x
    u1_30 = eval_poly(u30, iv(1))
    u1p_30 = eval_poly_deriv(u30, iv(1))
    lpsi_p1_30 = (u1p_30 - u1_30) + eta1_30 + eta0_30
    assert lpsi_p1_30 < 0
    num_beta30 = iv(0)
    for n in range(1, 31, 2):
        x = iv(Fraction(n, 30))
        ux = eval_poly(u30, x)
        upx = eval_poly_deriv(u30, x)
        tval = ux - u1_30 * x
        tder = upx - u1_30
        term = iv(Fraction(1, 2)) * tval + x * tder
        num_beta30 += chi4(n) * term
    # Error per term: <= 2*c0_err + c1_err, across 15 odd terms
    term_err30 = 2 * m30['c0_err'] + m30['c1_err']
    num_beta30 = num_beta30 + 15 * I(-term_err30.hi, term_err30.hi)
    minus_beta30 = -num_beta30 / (iv(30).sqrt() * lpsi_p1_30)
    assert minus_beta30 > '1.0078' and minus_beta30 < '1.0080'
    root30_c1 = certify_imaginary_root(minus_beta30, 30, True, '0.1015', '0.1017', '0.3')

    cert['theorems']['chi4_c30_sharp_and_C1'] = dict(
        c=30, q=4, parity='odd',
        e=m30['e'].bounds(15), residual_norm_upper='1e-75',
        schur_tau=m30['tau'].bounds(10), negative_pivots=m30['negatives'],
        c0_error_upper_certified='1e-70',
        c1_error_upper_certified='1e-65',
        sharp_alpha=alpha30.bounds(15),
        sharp_imaginary_root=root30_sharp,
        c1_minus_beta=minus_beta30.bounds(15),
        c1_imaginary_root=root30_c1,
    )
    print('PASS 2/5: chi4_c30_sharp_and_C1', flush=True)

    # ------------------------------------------------------------------
    # 3. chi4 at c = 48 with C^1-smoothed cutoff O(x^-2)
    # ------------------------------------------------------------------
    b2_48 = iv(576) * pi2
    m48 = certify_prolate_mode(
        inputs['chi4_c48']['coeff'], parity=1, K=105, b2=b2_48,
        T_gap=400, tau_limit=50, e_bounds=(224, 225), r_bound_str='1e-80',
        compute_c1=True,
    )
    assert m48['c0_err'] < '1e-77' and m48['c1_err'] < '1e-70'
    eta0_48 = I(-m48['c0_err'].hi, m48['c0_err'].hi)
    eta1_48 = I(-m48['c1_err'].hi, m48['c1_err'].hi)
    u48 = m48['u']
    u1_48 = eval_poly(u48, iv(1))
    u1p_48 = eval_poly_deriv(u48, iv(1))
    lpsi_p1_48 = (u1p_48 - u1_48) + eta1_48 + eta0_48
    assert lpsi_p1_48 < 0
    num_beta48 = iv(0)
    for n in range(1, 49, 2):
        x = iv(Fraction(n, 48))
        ux = eval_poly(u48, x)
        upx = eval_poly_deriv(u48, x)
        tval = ux - u1_48 * x
        tder = upx - u1_48
        num_beta48 += chi4(n) * (iv(Fraction(1, 2)) * tval + x * tder)
    term_err48 = 2 * m48['c0_err'] + m48['c1_err']
    num_beta48 = num_beta48 + 24 * I(-term_err48.hi, term_err48.hi)
    minus_beta48 = -num_beta48 / (iv(48).sqrt() * lpsi_p1_48)
    assert minus_beta48 > '1.0029' and minus_beta48 < '1.0031'
    root48_c1 = certify_imaginary_root(minus_beta48, 48, True, '0.4365', '0.4367', '2')

    cert['theorems']['chi4_c48_C1'] = dict(
        c=48, q=4, parity='odd',
        e=m48['e'].bounds(15), residual_norm_upper='1e-80',
        schur_tau=m48['tau'].bounds(10), negative_pivots=m48['negatives'],
        c0_error_upper_certified='1e-77',
        c1_error_upper_certified='1e-70',
        c1_minus_beta=minus_beta48.bounds(15),
        c1_imaginary_root=root48_c1,
    )
    print('PASS 3/5: chi4_c48_C1', flush=True)

    # ------------------------------------------------------------------
    # 4. zeta(s) unregularized at c = 5 (q=1, even psi_0, b = 10*pi)
    # ------------------------------------------------------------------
    b2_z5 = iv(100) * pi2
    mz5 = certify_prolate_mode(
        inputs['zeta_c5']['coeff'], parity=0, K=70, b2=b2_z5,
        T_gap=100, tau_limit=30, e_bounds=(30, 31), r_bound_str='1e-75',
    )
    assert mz5['c0_err'] < '1e-70'
    etaz5 = I(-mz5['c0_err'].hi, mz5['c0_err'].hi)
    uz5 = mz5['u']
    psi1_z5 = eval_poly(uz5, iv(1)) + etaz5
    assert psi1_z5 > 0
    num_z5 = sum((eval_poly(uz5, iv(Fraction(n, 5))) for n in range(1, 6)), iv(0)) + 5 * etaz5
    alpha_z5 = num_z5 / (iv(5).sqrt() * psi1_z5)
    sum_inv_sqrt_5 = sum((iv(1) / iv(n).sqrt() for n in range(1, 6)), iv(0))
    assert alpha_z5 > iv(6 * 10**11) and sum_inv_sqrt_5 < 4
    cert['theorems']['zeta_c5_unregularized_real_rooted'] = dict(
        c=5, q=1, parity='even',
        e=mz5['e'].bounds(15), residual_norm_upper='1e-75',
        schur_tau=mz5['tau'].bounds(10), negative_pivots=mz5['negatives'],
        c0_error_upper_certified='1e-70',
        alpha_raw=alpha_z5.bounds(10),
        sum_inv_sqrt=sum_inv_sqrt_5.bounds(10),
        rouche_dominance_verified=True,
    )
    print('PASS 4/5: zeta_c5_unregularized_real_rooted', flush=True)

    # ------------------------------------------------------------------
    # 5. zeta(s) pole-free/regularized at minimal c = 31 and c = 32
    # ------------------------------------------------------------------
    z_general = {}
    for c_z, alpha_max_frac, y_lo_s, y_hi_s, d_min_s in [
        (31, Fraction(103, 100), '0.1468', '0.1470', '0.4'),
        (32, Fraction(6, 5),     '0.3799', '0.3801', '1.0'),
    ]:
        assert liouville(c_z) == -1
        Az, Bz_up, Sz = rational_A_B_S(c_z, odd_only=False)
        assert Bz_up < -alpha_max_frac
        # Check G_alpha(0) < 0 < G_alpha(i/2) uniformly for alpha in [1, alpha_max]
        alpha_box = I(iv(1).lo, iv(alpha_max_frac).hi)
        a_z = log_integer(c_z) / 2
        g0_box = alpha_box + sum((liouville(n) / iv(n).sqrt() for n in range(1, c_z + 1)), iv(0))
        ghalf_scaled = iv(c_z).sqrt() * (alpha_box + iv(Az)) + alpha_box + iv(Sz)
        assert g0_box < 0 and ghalf_scaled > 0
        # Also enclose root specifically at alpha = 1
        root_at_1 = certify_imaginary_root(iv(1), c_z, False, y_lo_s, y_hi_s, d_min_s)
        z_general[f'c{c_z}'] = dict(
            c=c_z, liouville_c=liouville(c_z),
            alpha_interval=['1', str(alpha_max_frac)],
            A_exact=str(Az), B_rational_upper=str(Bz_up), S_exact=Sz,
            G0_on_alpha_box=g0_box.bounds(12),
            scaled_Ghalf_on_alpha_box=ghalf_scaled.bounds(12),
            root_at_alpha_1=root_at_1,
        )
    cert['theorems']['zeta_c31_c32_pole_free'] = z_general
    print('PASS 5/5: zeta_c31_c32_pole_free', flush=True)

    cert['status'] = 'PASS'
    cert['seconds'] = round(time.monotonic() - t0, 3)
    out_path = root / 'obstruction_certificate_integers.json'
    out_path.write_text(json.dumps(cert, indent=2))
    print(json.dumps({
        'status': cert['status'],
        'verifier': cert['verifier'],
        'theorems_passed': list(cert['theorems'].keys()),
        'seconds': cert['seconds'],
    }, indent=2), flush=True)


if __name__ == '__main__':
    main()

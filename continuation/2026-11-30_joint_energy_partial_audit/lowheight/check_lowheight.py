#!/usr/bin/env python3
"""Independent finite controls for the low-height audit.

Exact checks use Fraction coefficients of log(prime) and their quadratic
products. Numerical checks are diagnostics at 70 decimal digits, not certified
interval bounds or a proof for unbounded D.
"""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path
import mpmath as mp

ROOT = Path(__file__).resolve().parent
mp.mp.dps = 70
COUNTS = defaultdict(int)


@lru_cache(None)
def factors(n):
    n = int(n)
    out = {}
    p = 2
    while p * p <= n:
        if n % p == 0:
            z = 0
            while n % p == 0:
                n //= p
                z += 1
            out[p] = z
        p += 1 if p == 2 else 2
    if n > 1:
        out[n] = 1
    return out


def mu(n):
    ff = factors(n)
    return 0 if any(z > 1 for z in ff.values()) else (-1) ** len(ff)


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def radodd(n):
    r = 1
    for p in factors(n):
        if p != 2:
            r *= p
    return r


def sfodd(n):
    return n % 2 == 1 and mu(n) != 0


def clean(v):
    return {k: x for k, x in v.items() if x}


def add(*terms):
    out = defaultdict(F)
    for v in terms:
        for k, x in v.items():
            out[k] += x
    return clean(out)


def scale(v, z):
    return clean({k: z * x for k, x in v.items()})


def lv(x):
    x = F(x)
    assert x > 0
    out = defaultdict(F)
    for p, k in factors(x.numerator).items():
        out[p] += k
    for p, k in factors(x.denominator).items():
        out[p] -= k
    return clean(out)


def mul(a, b):
    out = defaultdict(F)
    for p, x in a.items():
        for q, y in b.items():
            out[tuple(sorted((p, q)))] += x * y
    return clean(out)


@lru_cache(None)
def H(V, X):
    X = F(X)
    return add(*(scale(lv(X / n), F(mu(n), n))
                 for n in range(1, X.numerator // X.denominator + 1)
                 if gcd(n, V) == 1 and mu(n)))


def d(X):
    return add(H(1, 2 * X), scale(H(1, X), -1))


def b(q, X):
    return add(H(2 * q, 2 * X), scale(H(2 * q, X), -1))


def smooth(n, V):
    return all(V % p == 0 for p in factors(n))


def exact_scalar_checks():
    XX = [F(1, 4), F(1, 2), F(3, 4), F(1), F(3, 2), F(2),
          F(3), F(4), F(9, 2), F(7), F(11)]
    for q in range(1, 64, 2):
        if not sfodd(q):
            continue
        for X in XX:
            rhs = add(*(scale(d(X / ell), F(1, ell))
                        for ell in range(1, int(2 * X) + 1)
                        if smooth(ell, 2 * q)))
            assert b(q, X) == rhs, (q, X, 'smooth convolution')
            COUNTS['exact_smooth_convolution'] += 1
    for X in XX + [F(k, 7) for k in range(1, 71)]:
        endpoints = sorted({X, 2 * X} | {F(n) for n in range(int(X) + 1, int(2 * X) + 1)
                                       if X < n < 2 * X})
        rhs = {}
        for a, z in zip(endpoints, endpoints[1:]):
            mid = (a + z) / 2
            m = sum((F(mu(n), n) for n in range(1, int(mid) + 1)), F())
            rhs = add(rhs, scale(lv(z / a), m))
        assert d(X) == rhs, (X, 'integrated m')
        COUNTS['exact_d_integral'] += 1


def structural_checks():
    alphas = [a for a in range(1, 22, 2) if sfodd(a)]
    for D in range(1, 65):
        for m in range(1, 2 * D + 1):
            q = radodd(m)
            ell = m // q
            assert sfodd(q) and m == q * ell and smooth(ell, 2 * q)
            COUNTS['exact_radical_bijection'] += 1
            for alpha in alphas:
                assert (q % alpha == 0) == (m % alpha == 0)
                COUNTS['exact_divisibility_transfer'] += 1
            for beta in alphas:
                if m % beta:
                    continue
                g = q // beta
                assert sfodd(g) and gcd(g, beta) == 1
                actual = set(factors(q // beta))
                wanted = {p for p in factors(m // beta) if p != 2 and beta % p}
                assert actual == wanted
                COUNTS['exact_removed_prime_weight'] += 1


def f_rational(n, excluded=1):
    out = F(1)
    for p in factors(n):
        if p != 2 and excluded % p:
            out *= 1 + F(1, p + 1)
    return out


def positive_mean_checks():
    alphas = [a for a in range(1, 22, 2) if sfodd(a)]
    for Y in range(1, 129):
        primes = [p for p in range(3, Y + 1, 2) if factors(p) == {p: 1}]
        A = F(1)
        for p in primes:
            A *= 1 + F(1, p * (p + 1))
        assert sum((f_rational(n) for n in range(1, Y + 1)), F()) <= Y * A
        COUNTS['exact_positive_mean'] += 1
        for alpha in alphas:
            lhs = sum((f_rational(n) for n in range(alpha, Y + 1, alpha)), F())
            assert lhs <= A * f_rational(alpha) * F(Y, alpha)
            COUNTS['exact_divisible_mean'] += 1
            removed = sum((f_rational(radodd(n) // alpha)
                           for n in range(alpha, Y + 1, alpha)), F())
            assert removed <= A * F(Y, alpha)
            COUNTS['exact_removed_prime_mean'] += 1


def S(y):
    k = int(y)
    return 1 if k % 4 in (1, 2) else 0


def Sq(q, y):
    return sum(chi(k) for k in range(1, int(y) + 1) if gcd(k, q) == 1)


def Xi(q, t):
    return -2 * mu(q) * chi(q) * Sq(q, q * t)


def direct_center(D, t):
    return add(*(scale(lv(F(D, n)), F(-2 * mu(n) * chi(n) * S(n * t), n))
                 for n in range(1, D + 1) if mu(n) * chi(n)))


def points(qs, a, z):
    xx = {a, z}
    for q in qs:
        for k in range(1, int(q * z) + 1, 2):
            t = F(k, q)
            if a < t < z:
                xx.add(t)
    return sorted(xx)


def gram(qs, a, z):
    out = {(q, r): F() for iq, q in enumerate(qs) for r in qs[iq:]}
    xx = points(qs, a, z)
    for left, right in zip(xx, xx[1:]):
        vals = {q: Xi(q, (left + right) / 2) for q in qs}
        mass = (1 / left - 1 / right) / 4
        for q, r in out:
            if vals[q] and vals[r]:
                out[q, r] += mass * vals[q] * vals[r]
    return out


def dot(G, q, r):
    return G[tuple(sorted((q, r)))]


def direct_energy(D, a, z):
    qs = [q for q in range(1, D + 1, 2) if sfodd(q)]
    xx = points(qs, a, z)
    out = {}
    for left, right in zip(xx, xx[1:]):
        val = direct_center(D, (left + right) / 2)
        out = add(out, scale(mul(val, val), (1 / left - 1 / right) / 4))
    return out


def signed_balance_checks():
    samples = []
    for D in [2, 3, 5, 8, 12, 18]:
        qs = [q for q in range(1, 2 * D + 1, 2) if sfodd(q)]
        BB = {q: scale(H(2 * q, F(D, q)), F(1, q)) for q in qs}
        JJ = {q: scale(b(q, F(D, q)), F(1, q)) for q in qs}
        a, z, zo = F(1, 2 * D), F(2, 3), F(5, 6)
        xx = points(qs, a, zo)
        for left, right in zip(xx, xx[1:]):
            t = (left + right) / 2
            grouped_old = add(*(scale(BB[q], Xi(q, t)) for q in qs))
            grouped_inc = add(*(scale(JJ[q], Xi(q, t)) for q in qs))
            pd = direct_center(D, t)
            pe = direct_center(2 * D, t)
            assert grouped_old == pd
            assert grouped_inc == add(pe, scale(pd, -1))
            COUNTS['exact_step_grouping'] += 2
        G = gram(qs, a, z)
        O = direct_energy(D, z, zo)
        difference = add(direct_energy(2 * D, a, z),
                         scale(direct_energy(D, F(1, D), zo), -1))
        for R in [1, 3, 5, 9]:
            low, high = {}, {}
            for q in qs:
                low = add(low, scale(mul(JJ[q], JJ[q]), dot(G, q, q)))
            for i, q in enumerate(qs):
                for r in qs[i + 1:]:
                    term = scale(mul(JJ[q], JJ[r]), 2 * dot(G, q, r))
                    if r // gcd(q, r) <= R:
                        low = add(low, term)
                    else:
                        high = add(high, term)
            for q in qs:
                for r in qs:
                    term = scale(mul(BB[q], JJ[r]), 2 * dot(G, q, r))
                    if max(q, r) // gcd(q, r) <= R:
                        low = add(low, term)
                    else:
                        high = add(high, term)
            assert difference == add(low, high, scale(O, -1)), (D, R, 'signed balance')
            COUNTS['exact_signed_balance'] += 1
        samples.append({'D': D, 'number_of_groups': len(qs),
                        'quadratic_log_monomials': len(difference)})
    return samples


def val(v):
    return sum((mp.mpf(x.numerator) / x.denominator * mp.log(p)
                for p, x in v.items()), mp.mpf('0'))


def weight(n, typ):
    result = mp.mpf(1)
    for p in factors(n):
        if p == 2:
            continue
        z = 1 / mp.sqrt(p)
        vv = {'theta': 1 + z, 'eta': 1 / (1 - z),
              'kappa': (1 + z) / (1 - z),
              'half': mp.sqrt((1 + z) / (1 - z))}[typ]
        result *= vv
    return result


def euler(bound, typ):
    result = mp.mpf(1)
    for p in range(3, bound + 1, 2):
        if factors(p) == {p: 1}:
            result *= 1 + (weight(p, typ) - 1) / p
    return result


def finite_scalar_sup(D):
    # On each interval between consecutive half-integers, d is affine in log X.
    # Thus the absolute maximum on a dyadic block is attained at an endpoint.
    s1 = mp.mpf(0)
    s2 = mp.mpf(0)
    jmax = D.bit_length() - 1
    for j in range(-1, jmax + 1):
        lo = F(2) ** j
        hi = 2 * lo
        pts = [F(k, 2) for k in range(int(2 * lo), int(2 * hi) + 1)]
        sup = max(abs(val(d(x))) for x in pts)
        s1 += sup
        s2 += sup * sup
    return s1, s2


def numeric_checks():
    out = []
    for R in range(1, 65):
        ss = sum((mp.mpf(f_rational(n).numerator) / f_rational(n).denominator / mp.sqrt(n)
                  for n in range(1, R + 1, 2)), mp.mpf(0))
        AA = mp.mpf(1)
        for p in range(3, R + 1, 2):
            if factors(p) == {p: 1}:
                AA *= 1 + mp.mpf(1) / (p * (p + 1))
        assert ss <= AA * mp.sqrt(R) + mp.mpf('1e-55')
        COUNTS['numerical_odd_index_bound'] += 1
    for D in [8, 12, 20, 32, 50, 80]:
        qs = [q for q in range(1, 2 * D + 1, 2) if sfodd(q)]
        S1, S2 = finite_scalar_sup(D)
        B = mp.pi / 2 * euler(2 * D, 'kappa')
        Ahalf = euler(2 * D, 'half')
        Aeta = euler(2 * D, 'eta')
        Atheta = euler(2 * D, 'theta')
        K1 = 2 * B * S2 * Ahalf ** 2
        K2 = 16 * B * S1 * Aeta * Atheta
        uu = {q: mp.sqrt(mp.pi / 4) * weight(q, 'theta') * abs(val(b(q, F(D, q)))) / mp.sqrt(q)
              for q in qs}
        vv = {q: 8 * mp.sqrt(mp.pi / 4) * weight(q, 'eta') / mp.sqrt(q)
              for q in qs if q <= D}
        for R in [1, 2, 3, 5, 10, 20]:
            jj = sum((uu[q] ** 2 for q in qs), mp.mpf(0))
            for i, q in enumerate(qs):
                for r in qs[i + 1:]:
                    if r // gcd(q, r) <= R:
                        jj += 2 * uu[q] * uu[r]
            bj = sum((2 * vv[q] * uu[r] for q in vv for r in qs
                      if max(q, r) // gcd(q, r) <= R), mp.mpf(0))
            assert jj <= K1 * R + mp.mpf('1e-55'), (D, R, 'JJ')
            assert bj <= K2 * R + mp.mpf('1e-55'), (D, R, 'BJ')
            COUNTS['numerical_strengthened_budget'] += 2
            out.append({'D': D, 'R': R,
                        'JJ_norm_majorant': mp.nstr(jj, 24),
                        'JJ_budget': mp.nstr(K1 * R, 24),
                        'BJ_norm_majorant': mp.nstr(bj, 24),
                        'BJ_budget': mp.nstr(K2 * R, 24)})
    return out


def main():
    exact_scalar_checks()
    structural_checks()
    positive_mean_checks()
    samples = signed_balance_checks()
    numerics = numeric_checks()
    result = {
        'status': 'all finite controls passed',
        'arithmetic': {'exact': 'Fraction coefficients of log(prime) and quadratic log products',
                       'numerical': 'mpmath, 70 decimal digits; diagnostic, not interval-certified'},
        'scope': 'No finite check proves TARGET or an unbounded-parameter theorem.',
        'counts': dict(COUNTS),
        'exact_total': sum(v for k, v in COUNTS.items() if k.startswith('exact_')),
        'numerical_total': sum(v for k, v in COUNTS.items() if k.startswith('numerical_')),
        'balance_windows': {'increment': '[1/(2D),2/3]', 'old': '[1/D,5/6]',
                            'purpose': 'exact algebra on rational windows, not delta_D for small D'},
        'balance_samples': samples,
        'finite_budgets': numerics,
        'expectations_sha256': sha256((ROOT / 'EXPECTATIONS.md').read_bytes()).hexdigest(),
        'script_sha256': sha256(Path(__file__).read_bytes()).hexdigest()
    }
    (ROOT / 'lowheight_checks.json').write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ['status', 'counts', 'exact_total', 'numerical_total']}, ensure_ascii=False))


if __name__ == '__main__':
    main()

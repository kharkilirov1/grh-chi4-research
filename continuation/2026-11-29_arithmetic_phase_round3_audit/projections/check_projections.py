#!/usr/bin/env python3
"""Independent finite controls for the phase-round-3 projection audit.

Algebraic tests use exact rational coefficients of logarithms of primes.
Energy diagnostics use rational breakpoints and 80-digit Decimal, not intervals.
"""
from __future__ import annotations

from decimal import Decimal, getcontext
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import gcd, factorial
from pathlib import Path
import json

getcontext().prec = 80
ROOT = Path(__file__).resolve().parent


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


@lru_cache(None)
def factors(n):
    out = []
    p = 2
    while p * p <= n:
        exponent = 0
        while n % p == 0:
            exponent += 1
            n //= p
        if exponent:
            out.append((p, exponent))
        p += 1
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def mu(n):
    fs = factors(n)
    return 0 if any(e > 1 for _, e in fs) else (-1) ** len(fs)


def a(n):
    return mu(n) * chi(n)


def divisors(n):
    result = [1]
    for p, exponent in factors(n):
        result = [d * p ** e for d in result for e in range(exponent + 1)]
    return sorted(result)


def S(t):
    z = t.numerator // t.denominator if isinstance(t, F) else int(t)
    return int(z % 4 in (1, 2))


def r(t):
    return 1 - 2 * S(t)


def add(*terms):
    out = {}
    for scalar, vec in terms:
        for p, coefficient in vec.items():
            out[p] = out.get(p, F(0)) + scalar * coefficient
    return {p: q for p, q in out.items() if q}


def logvec(n):
    return {p: F(e) for p, e in factors(n)}


def logratio(D, n):
    return add((1, logvec(D)), (-1, logvec(n)))


def TA(D, t):
    return add(*[(F(a(n) * r(n * t), n), logratio(D, n))
                 for n in range(1, D + 1) if a(n)])


def orbit_QTA(D, M, t):
    return add(*[(F(1, M), TA(D, t + F(4 * j, M))) for j in range(M)])


def divisor_QTA(D, M, t):
    terms = []
    for g in divisors(M):
        for n in range(1, D // g + 1):
            if gcd(n, M) == 1 and a(n):
                terms.append((F(chi(M) * mu(g) * a(n) * r(M * n * t), M * n),
                              logratio(D, g * n)))
    return add(*terms)


def tauvec(D, n, p, q):
    return add(*[(mu(g), logratio(D, g * n))
                 for g in (1, p, q, p * q) if g * n < D])


def tau_QTA(D, p, q, t):
    M = p * q
    return add(*[(F(chi(M) * a(n) * r(M * n * t), M * n), tauvec(D, n, p, q))
                 for n in range(1, D + 1) if a(n) and gcd(n, M) == 1])


def Hvec(D, q):
    return add(*[(F(mu(n), n), logratio(D, q * n))
                 for n in range(1, D // q + 1) if mu(n) and gcd(n, 2 * q) == 1])


def S_q(q, y):
    end = y.numerator // y.denominator
    return sum(chi(n) for n in range(1, end + 1) if gcd(n, q) == 1)


def V_q(q, t):
    return sum(a(d) * r(d * t) for d in divisors(q))


def decimal(q):
    return Decimal(q.numerator) / Decimal(q.denominator) if isinstance(q, F) else Decimal(q)


@lru_cache(None)
def logdecimal(n):
    return Decimal(n).ln()


def evalvec(v):
    return sum((decimal(c) * logdecimal(p) for p, c in v.items()), Decimal(0))


def energy_pair(D, p, q):
    """Integrate all four quadratic terms over exact rational step intervals."""
    M = p * q
    left, right = F(1, D), F(1, 64)
    assert left < right
    ca = {n: Decimal(a(n)) / Decimal(n) * evalvec(logratio(D, n))
          for n in range(1, D + 1) if a(n) and n < D}
    cq = {M * n: Decimal(chi(M) * a(n)) / Decimal(M * n) * evalvec(tauvec(D, n, p, q))
          for n in range(1, D + 1) if a(n) and gcd(n, M) == 1 and n < D}
    cq = {k: v for k, v in cq.items() if v}
    events = {}
    xa = sum((c * S(k * left) for k, c in ca.items()), Decimal(0))
    xq = sum((c * S(k * left) for k, c in cq.items()), Decimal(0))
    for which, coeffs in enumerate((ca, cq)):
        for k, c in coeffs.items():
            start = (k * left).numerator // (k * left).denominator + 1
            if start % 2 == 0:
                start += 1
            stop = (k * right).numerator // (k * right).denominator
            for j in range(start, stop + 1, 2):
                t = F(j, k)
                if t >= right:
                    continue
                row = events.setdefault(t, [Decimal(0), Decimal(0)])
                row[which] += chi(j) * c
    events[right] = [Decimal(0), Decimal(0)]
    ia = iq = cross = complement = Decimal(0)
    previous = left
    for t, jump in sorted(events.items()):
        weight = decimal(1 / previous - 1 / t)
        ia += xa * xa * weight
        iq += xq * xq * weight
        cross += xa * xq * weight
        complement += (xa - xq) ** 2 * weight
        xa += jump[0]
        xq += jump[1]
        previous = t
    T = logdecimal(D)
    ia, iq, cross, complement = [z / T ** 2 for z in (ia, iq, cross, complement)]
    mismatch = abs(ia - complement - (2 * cross - iq))
    bconst = decimal(F(3169, 2048))
    bound_i = bconst * D / T ** 2
    bound_q = Decimal(D) / M ** 2 * (1 + T / 4) ** 2
    bound_return = 2 * bconst.sqrt() * D / (M * T) * (1 + T / 4) + bound_q
    assert mismatch < Decimal('1e-65')
    assert 0 <= ia <= bound_i and 0 <= iq <= bound_q
    assert abs(ia - complement) <= bound_return
    return {'D': D, 'p': p, 'q': q, 'right_endpoint': '1/64',
            'step_intervals': len(events), 'I': str(ia), 'Q_energy': str(iq),
            'cross': str(cross), 'complement_energy': str(complement),
            'quadratic_identity_residual': str(mismatch),
            'general_I_bound': str(bound_i), 'general_Q_bound': str(bound_q),
            'general_return_bound': str(bound_return)}


def main():
    projection_cases = []
    for D in (5, 10, 30, 100):
        points = (F(0), F(1, 2 * D), F(1, D), F(3, 2 * D), F(2, 3), F(1), F(4, 3))
        for p, q in ((3, 5), (3, 7), (5, 7), (7, 11)):
            for t in points:
                direct = orbit_QTA(D, p * q, t)
                assert direct == divisor_QTA(D, p * q, t)
                assert direct == tau_QTA(D, p, q, t)
            projection_cases.append({'D': D, 'M': p * q, 'points': len(points)})
    bridge_cases = 0
    for D in (10, 30, 100):
        for q in (1, 3, 5, 7, 15, 21, 35, 77):
            if q > D:
                continue
            hv = Hvec(D, q)
            for t in (F(0), F(1, 2 * D), F(1, D), F(1, q), F(3, q), F(1), F(4, 3)):
                original = add((F(-2 * a(q) * S_q(q, q * t), q), hv))
                projected = add((F(V_q(q, t) - V_q(q, F(0)), q), hv))
                assert original == projected
                bridge_cases += 1
    fourier_cases = 0
    for q in range(1, 106, 2):
        if not mu(q):
            continue
        for k in range(1, 502, 2):
            direct = sum(a(d) * d * chi(k // d) for d in divisors(q) if k % d == 0)
            product = chi(k)
            for p, _ in factors(gcd(q, k)):
                product *= 1 - p
            assert direct == product
            fourier_cases += 1
    product_projection_cases = 0
    for D in (2, 5, 10, 30, 100):
        small_primes = [p for p in range(3, D + 1, 2) if factors(p) == ((p, 1),)]
        for k in range(1, 1002, 2):
            if any(k % p == 0 for p in small_primes):
                continue
            coefficient = add(*[(mu(n), logratio(D, n))
                                for n in divisors(k) if n <= D])
            assert coefficient == logvec(D)
            product_projection_cases += 1
    reconstruction_cases = 0
    for D in (10, 30, 100):
        hs = {q: Hvec(D, q) for q in range(1, D + 1, 2) if mu(q)}
        for k in (1, 3, 5, 7, 9, 15, 21, 35, 77, 101, 105, 301):
            terms = []
            for q, hv in hs.items():
                multiplier = 1
                for p, _ in factors(gcd(k, q)):
                    multiplier *= 1 - p
                terms.append((F(multiplier, q), hv))
            lhs = add(*terms)
            rhs = add(*[(mu(n), logratio(D, n)) for n in divisors(k) if n <= D])
            assert lhs == rhs
            reconstruction_cases += 1
    constants = {
        'rough_energy_coefficient': str(F(3169, 2048)),
        'rough_energy_ceiling': str(F(25, 16)),
        'cross_coefficient': str(2 * F(5, 4) * F(7, 20)),
        'projection_square_coefficient': str(F(7, 20) ** 2),
        'M_ge_D_return_ceiling': str(F(7, 8) + F(49, 80000)),
        'endpoint_exp10_lower': str(F(65, 24) ** 10),
        'exp12over5_lower': str(sum((F(12, 5) ** j / factorial(j) for j in range(9)), F(0))),
    }
    assert F(3169, 2048) < F(25, 16)
    assert 2 * F(5, 4) * F(7, 20) == F(7, 8)
    assert F(7, 20) ** 2 == F(49, 400)
    assert F(7, 8) + F(49, 80000) < F(9, 10)
    assert F(65, 24) ** 10 > 20000
    assert sum((F(12, 5) ** j / factorial(j) for j in range(9)), F(0)) > 10
    assert F(3, 12500) < F(1, 4096)
    energies = [energy_pair(D, p, q) for D, p, q in ((96, 3, 5), (100, 7, 11),
                                                  (160, 11, 13), (200, 13, 17))]
    report = {'status': 'PASSED_FINITE_CONTROLS',
              'arithmetic': 'Exact rational log-prime coefficients; Decimal80 energy diagnostics',
              'projection_cases': projection_cases,
              'exact_projection_points': sum(c['points'] for c in projection_cases),
              'exact_group_projection_bridge_points': bridge_cases,
              'exact_fourier_multiplier_cases': fourier_cases,
              'exact_product_projection_frequency_cases': product_projection_cases,
              'exact_group_frequency_reconstruction_cases': reconstruction_cases,
              'rational_constant_checks': constants,
              'energy_diagnostics': energies, 'identity_tolerance': '1e-65',
              'energy_diagnostics_are_interval_certificates': False,
              'all_D_analytical_theorems_machine_verified': False,
              'infinite_bounded_subsequence_verified': False,
              'new_lean_theorems_verified': False,
              'original_user_archive_verified': False,
              'script_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
              'expectations_sha256': sha256((ROOT / 'EXPECTATIONS.md').read_bytes()).hexdigest()}
    (ROOT / 'projection_checks.json').write_text(json.dumps(report, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({'status': report['status'], 'projection_points': report['exact_projection_points'],
                      'group_bridge_points': bridge_cases, 'fourier_cases': fourier_cases,
                      'product_projection_cases': product_projection_cases,
                      'reconstruction_cases': reconstruction_cases,
                      'energy_cases': len(energies)}, ensure_ascii=False))


if __name__ == '__main__':
    main()

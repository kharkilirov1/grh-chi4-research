#!/usr/bin/env python3
"""Independent fixed-point interval checks for phase-round-3.

Only the Python standard library is used. No float operation is used in the
certificates. All numerical interval endpoints are integer multiples of 2^-160.
Analytical statements for all D are proved in the accompanying report, not by
the finite checks below.
"""
from __future__ import annotations

from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import math

BITS = 160
UNIT = 1 << BITS
TERMS = 60
TOLERANCE = Fraction(1, 10**27)


def ceil_div(a: int, b: int) -> int:
    assert b > 0
    return -((-a) // b)


class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int | None = None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    @staticmethod
    def integer(n: int) -> "IV":
        return IV(n * UNIT)

    @staticmethod
    def ratio(n: int, d: int) -> "IV":
        return IV(n * UNIT // d, ceil_div(n * UNIT, d))

    def __add__(self, other: "IV") -> "IV":
        return IV(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __sub__(self, other: "IV") -> "IV":
        return self + (-other)

    def __mul__(self, other: "IV") -> "IV":
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return IV(min(products) // UNIT, ceil_div(max(products), UNIT))

    def scale(self, n: int, d: int = 1) -> "IV":
        assert d > 0
        ends = (n * self.lo, n * self.hi)
        return IV(min(ends) // d, ceil_div(max(ends), d))

    def inverse_positive(self) -> "IV":
        assert self.lo > 0
        return IV(UNIT * UNIT // self.hi, ceil_div(UNIT * UNIT, self.lo))

    def square(self) -> "IV":
        lower = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return IV(lower // UNIT, ceil_div(max(self.lo**2, self.hi**2), UNIT))


ZERO = IV.integer(0)
ONE = IV.integer(1)


def log_from_z(n: int, d: int) -> IV:
    """Enclose 2*atanh(n/d), for 0 <= n/d <= 1/3."""
    assert 0 <= 3 * n <= d
    if not n:
        return ZERO
    z = IV.ratio(n, d)
    z2 = z * z
    power = z
    total = ZERO
    for j in range(TERMS):
        total = total + power.scale(1, 2*j + 1)
        power = power * z2
    # 2 sum_{j>=60} z^(2j+1)/(2j+1) <= 9/(4*121*3^121) < 2^-160.
    result = total.scale(2)
    return IV(result.lo, result.hi + 1)


LOG_TWO = log_from_z(1, 3)


@lru_cache(maxsize=None)
def log_integer(n: int) -> IV:
    assert n >= 1
    k = n.bit_length() - 1
    two_k = 1 << k
    return LOG_TWO.scale(k) + log_from_z(n - two_k, n + two_k)


def mobius_sieve(limit: int) -> list[int]:
    mu = [1] * (limit + 1)
    mu[0] = 0
    primes = bytearray(b"\x01") * (limit + 1)
    primes[0:2] = b"\x00\x00"
    for p in range(2, limit + 1):
        if not primes[p]:
            continue
        for n in range(p, limit + 1, p):
            mu[n] = -mu[n]
            if n > p:
                primes[n] = 0
        for n in range(p*p, limit + 1, p*p):
            mu[n] = 0
    return mu


def chi(n: int) -> int:
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def r_rational(numerator: int, denominator: int) -> int:
    residue = (numerator // denominator) % 4
    return 1 if residue in (0, 3) else -1


def outward_decimal(n: int, mode: str) -> str:
    with localcontext() as context:
        context.prec = 62
        context.rounding = mode
        return str(Decimal(n) / Decimal(UNIT))


def record(interval: IV) -> dict:
    return {
        "lower_numerator": str(interval.lo),
        "upper_numerator": str(interval.hi),
        "denominator_power_of_two": BITS,
        "lower_decimal": outward_decimal(interval.lo, ROUND_FLOOR),
        "upper_decimal": outward_decimal(interval.hi, ROUND_CEILING),
    }


def inside(interval: IV, lower: str, upper: str) -> None:
    a, b = Fraction(lower), Fraction(upper)
    assert interval.lo * a.denominator > a.numerator * UNIT
    assert interval.hi * b.denominator < b.numerator * UNIT


def verify_zero(interval: IV) -> dict:
    assert interval.lo <= 0 <= interval.hi
    assert max(abs(interval.lo), abs(interval.hi)) * TOLERANCE.denominator < UNIT
    return record(interval)


def coefficients(D: int, mu: list[int]) -> tuple[IV, list[tuple[int, IV]], IV]:
    T = log_integer(D)
    items = []
    h2 = ZERO
    for n in range(1, D + 1, 2):
        if mu[n]:
            term = (T - log_integer(n)).scale(mu[n], n)
            h2 = h2 + term
            items.append((n, term.scale(chi(n))))
    return T, items, h2


def direct_A(items: list[tuple[int, IV]], inverse_T: IV, t: Fraction) -> IV:
    value = ZERO
    for n, coefficient_times_T in items:
        value = value + coefficient_times_T.scale(r_rational(n*t.numerator, t.denominator))
    return value * inverse_T


def phase_certificates(mu: list[int]) -> list[dict]:
    targets = {
        22027: (("1.99994072643514288", "1.99994072643514289"),
                ("293.67450086561737", "293.67450086561739")),
        100000: (("1.99995531033692622", "1.99995531033692624"),
                 ("1005.88409660050626", "1005.88409660050628")),
    }
    results = []
    for D, (h_target, e_target) in targets.items():
        T, items, h2 = coefficients(D, mu)
        inverse_T = T.inverse_positive()
        predicted = h2 * inverse_T
        phase = Fraction(4*D-1, 4*D)
        checks = []
        for increment, sign in [(Fraction(0), 1), (Fraction(1, D), -1),
                                (Fraction(5, 4*D), -1), (Fraction(3, 2*D), -1)]:
            actual = direct_A(items, inverse_T, phase + increment)
            residual = actual - predicted.scale(sign)
            checks.append({"phase": str(phase + increment), "expected_sign": sign,
                           "direct_A": record(actual), "residual": verify_zero(residual)})
        energy = h2.square() * T.square().inverse_positive()
        energy = energy.scale(D, 3)
        inside(h2, *h_target)
        inside(energy, *e_target)
        results.append({"D": D, "H2": record(h2), "band_energy": record(energy),
                        "quoted_H2_interval": h_target, "quoted_energy_interval": e_target,
                        "direct_plateau_checks": checks})
    return results


JUMPS = [(30,1,1),(30,1,3),(30,5,3),(30,1,5),(30,3,5),(30,1,7),
         (30,1,9),(100,1,11),(100,3,11),(100,5,21),(100,1,15),
         (100,7,15),(100,9,35)]


def jump_certificates(mu: list[int]) -> list[dict]:
    results = []
    for D, alpha, q in JUMPS:
        assert alpha % 2 and q % 2 and math.gcd(alpha, q) == 1
        T = log_integer(D)
        inv_T = T.inverse_positive()
        direct = ZERO
        for n in range(1, D+1, 2):
            if mu[n] and n % q == 0:
                k = n*alpha//q
                direct = direct + (T-log_integer(n)).scale(-2*mu[n]*chi(n)*chi(k),n)
        direct = direct * inv_T
        grouped = ZERO
        if mu[q]:
            for m in range(1, D//q+1):
                if mu[m] and math.gcd(m, 2*q) == 1:
                    term = T-log_integer(q)-log_integer(m)
                    grouped = grouped + term.scale(mu[m],m)
            grouped = grouped.scale(-2*mu[q]*chi(q)*chi(alpha),q) * inv_T
        residual = verify_zero(direct-grouped)
        if q == 9:
            assert direct.lo == direct.hi == grouped.lo == grouped.hi == 0
        results.append({"D":D,"alpha":alpha,"q":q,"direct":record(direct),
                        "grouped":record(grouped),"residual":residual,
                        "exact_zero":direct.lo == direct.hi == grouped.lo == grouped.hi == 0})
    return results


def shift_energy(D: int, h: Fraction, mu: list[int]) -> tuple[IV, IV, int]:
    """Integrate the complete shifted difference on [1/D,1/2], exactly split."""
    T, items, _ = coefficients(D, mu)
    inv_T = T.inverse_positive()
    a, b = Fraction(1,D), Fraction(1,2)
    points = {a,b}
    for n, _ in items:
        # Include every relevant jump of either A(t) or A(t+h).
        limit = (max(b,b+h)*n).__floor__()
        for k in range(1, limit+1, 2):
            v = Fraction(k,n)
            for point in (v,v-h):
                if a < point < b:
                    points.add(point)
    points = sorted(points)
    energy = ZERO
    for left, right in zip(points,points[1:]):
        middle = (left+right)/2
        delta = direct_A(items,inv_T,middle+h)-direct_A(items,inv_T,middle)
        weight = (1/left-1/right)/4
        energy = energy + delta.square().scale(weight.numerator,weight.denominator)
    absolute_h = abs(h)
    rational = 240*D*absolute_h*(1+absolute_h*D*D/2)
    if h > 0:
        rational *= 1+D*h
    bound = T.square().inverse_positive().scale(rational.numerator,rational.denominator)
    assert energy.hi <= bound.lo
    return energy,bound,len(points)-1


def finite_shifts(mu: list[int]) -> list[dict]:
    results=[]
    for D in (10,30,100):
        for h in (Fraction(1,4*D),Fraction(1,8*D),Fraction(1,10*D*D),
                  Fraction(-1,4*D),Fraction(-1,8*D),Fraction(-1,10*D*D)):
            energy,bound,intervals=shift_energy(D,h,mu)
            results.append({"D":D,"h":str(h),"integration_upper":"1/2",
                            "intervals":intervals,"energy":record(energy),
                            "new_bound":record(bound),"upper_below_bound_lower":True})
    return results


def exact_controls() -> dict:
    assert 9*UNIT < 4*121*3**121
    taylor_exp5 = sum((Fraction(5**k,math.factorial(k)) for k in range(7)),Fraction(0))
    assert taylor_exp5 > 100
    enlarged_budget = Fraction(121,120)*(Fraction(1,50)+Fraction(5,6))
    assert enlarged_budget == Fraction(968,1125) < 1
    symmetric_budget = Fraction(3,800)+Fraction(5,128)+Fraction(1,256000)+Fraction(3,65536)
    assert symmetric_budget < Fraction(1,16)
    taylor_exp5_7 = sum((Fraction(5**k,math.factorial(k)) for k in range(8)),Fraction(0))
    assert taylor_exp5_7 > 125
    additive_center = Fraction(14,1024)/(1-Fraction(1,400**2))
    additive_lower = Fraction(1,102400)
    additive_upper = Fraction(14400,249001)
    assert additive_center < Fraction(1,64)
    assert additive_upper < Fraction(1,16)
    additive_total = additive_center+additive_lower+additive_upper
    assert additive_total < Fraction(1,8)
    # An exact check of the transferred weighted length at rational locations.
    cases=0
    for D in (2,3,10,30):
        a=Fraction(1,D)
        for h in (a/2,a/8,a/100):
            for v in (a,a+h/3,a+h,a+2*h,a+5*h):
                left=max(a,v-h)
                integral=Fraction(0) if left>=v else 1/left-1/v
                assert integral <= h*(1+D*h)/(v*v)
                cases+=1
    return {"log_remainder_below_unit":True,
            "log_remainder_numerator":"9",
            "log_remainder_denominator":str(4*121*3**121),
            "exp5_taylor_lower":str(taylor_exp5),
            "exp5_above_100":True,
            "enlarged_window_energy_budget":str(enlarged_budget),
            "symmetric_mean_difference_energy_budget":str(symmetric_budget),
            "symmetric_mean_difference_energy_below_1_over_16":True,
            "exp5_taylor7_lower":str(taylor_exp5_7),
            "exp5_above_125":True,
            "additive_symmetric_mean_center_bound":str(additive_center),
            "additive_symmetric_mean_lower_edge_bound":str(additive_lower),
            "additive_symmetric_mean_upper_edge_bound":str(additive_upper),
            "additive_symmetric_mean_total_bound":str(additive_total),
            "additive_symmetric_mean_below_1_over_8":True,
            "weighted_jump_length_cases":cases}


def main() -> None:
    root=Path(__file__).resolve().parent
    exact=exact_controls()
    mu=mobius_sieve(100000)
    phases=phase_certificates(mu)
    jumps=jump_certificates(mu)
    shifts=finite_shifts(mu)
    report={
        "status":"PASSED_FINITE_INTERVAL_CHECKS",
        "arithmetic":"standard-library integer fixed-point intervals, outward rounding",
        "bits":BITS,"log_terms":TERMS,"residual_tolerance":"1e-27",
        "uses_float_or_external_numerical_library":False,
        "original_user_archive_verified":False,
        "all_D_analytical_theorems_machine_verified":False,
        "bounded_subsequence_at_phase_zero_proved":False,
        "new_lean_theorems_verified":False,
        "exact_controls":exact,"phase_certificates":phases,
        "rational_jump_certificates":jumps,"finite_shift_energy_checks":shifts,
        "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "expectations_sha256":hashlib.sha256((root/'EXPECTATIONS.md').read_bytes()).hexdigest(),
    }
    path=root/'phase_shift_checks.json'
    path.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({"status":report['status'],"phase_cutoffs":[x['D'] for x in phases],
                      "plateau_cases":sum(len(x['direct_plateau_checks']) for x in phases),
                      "jump_cases":len(jumps),"finite_shift_cases":len(shifts),
                      "output":str(path)},ensure_ascii=False))


if __name__=='__main__':
    main()

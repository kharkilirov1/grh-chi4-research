#!/usr/bin/env python3
"""Independent finite checks for the second-response constant audit.

Python standard library only. Execute from any working directory. The JSON is
written next to this script. Analytic statements are proved in MATH_REPORT.md;
this runner does not infer asymptotics from finite data.
"""

from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path


BASE = Path(__file__).resolve().parent


def mobius_sieve(limit):
    mu = [1] * (limit + 1)
    mu[0] = 0
    prime = [True] * (limit + 1)
    if limit >= 0:
        prime[0] = False
    if limit >= 1:
        prime[1] = False
    for p in range(2, limit + 1):
        if prime[p]:
            for k in range(p, limit + 1, p):
                mu[k] *= -1
            for k in range(p * p, limit + 1, p * p):
                mu[k] = 0
            for k in range(p * p, limit + 1, p):
                prime[k] = False
    return mu


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def square_wave_at_rational(n, t):
    floor_nt = n * t.numerator // t.denominator
    return 1 if floor_nt % 4 in (0, 3) else -1


def periodic_float(D):
    mu = mobius_sieve(D)
    indices = [n for n in range(1, D + 1, 2) if mu[n]]
    weights = {n: 1.0 - math.log(n) / math.log(D) for n in indices}
    gram = math.fsum(
        mu[m] * mu[n] * weights[m] * weights[n]
        * math.gcd(m, n) ** 2 / (m * m * n * n)
        for m in indices for n in indices
    )
    jumps = sorted({Fraction(0), Fraction(1)} | {
        Fraction(j, n) for n in indices for j in range(1, n + 1, 2)
    })
    coeffs = {n: mu[n] * chi(n) * weights[n] / n for n in indices}
    pieces = []
    for left, right in zip(jumps, jumps[1:]):
        midpoint = (left + right) / 2
        value = math.fsum(coeffs[n] * square_wave_at_rational(n, midpoint)
                          for n in indices)
        pieces.append(float(right - left) * value * value)
    integral = math.fsum(pieces)
    return gram, integral, len(jumps) - 1


def periodic_decimal(D):
    with localcontext() as ctx:
        ctx.prec = 70
        mu = mobius_sieve(D)
        indices = [n for n in range(1, D + 1, 2) if mu[n]]
        logD = Decimal(D).ln()
        weights = {n: 1 - Decimal(n).ln() / logD for n in indices}
        gram = sum((
            Decimal(mu[m] * mu[n] * math.gcd(m, n) ** 2)
            * weights[m] * weights[n] / Decimal(m * m * n * n)
            for m in indices for n in indices
        ), Decimal(0))
        jumps = sorted({Fraction(0), Fraction(1)} | {
            Fraction(j, n) for n in indices for j in range(1, n + 1, 2)
        })
        coeffs = {n: Decimal(mu[n] * chi(n)) * weights[n] / n for n in indices}
        integral = Decimal(0)
        for left, right in zip(jumps, jumps[1:]):
            midpoint = (left + right) / 2
            value = sum((coeffs[n] * square_wave_at_rational(n, midpoint)
                         for n in indices), Decimal(0))
            length = right - left
            integral += Decimal(length.numerator) / length.denominator * value * value
        return str(gram), str(integral), str(abs(gram - integral))


def prime_power_bases(limit):
    prime = [True] * (limit + 1)
    prime[:2] = [False, False]
    for p in range(2, math.isqrt(limit) + 1):
        if prime[p]:
            for k in range(p * p, limit + 1, p):
                prime[k] = False
    bases = [0] * (limit + 1)
    for p in range(2, limit + 1):
        if prime[p]:
            power = p
            while power <= limit:
                bases[power] = p
                power *= p
    return bases


def low_energy_float(N):
    bases = prime_power_bases(N)
    q = [chi(k) * math.log(bases[k]) if bases[k] else 0.0
         for k in range(N + 1)]
    active = [k for k in range(1, N + 1) if q[k]]
    double = math.fsum(q[k] * q[l] / max(k, l)
                       for k in active for l in active)
    terms = []
    for k in range(1, N):
        partial = math.fsum(q[1:k + 1])
        terms.append(partial * partial / (k * (k + 1)))
    boundary = math.fsum(q[1:]) ** 2 / N
    integral = math.fsum(terms + [boundary])
    return double, integral, boundary


def low_energy_decimal(N):
    with localcontext() as ctx:
        ctx.prec = 70
        bases = prime_power_bases(N)
        q = [Decimal(chi(k)) * Decimal(bases[k]).ln() if bases[k] else Decimal(0)
             for k in range(N + 1)]
        active = [k for k in range(1, N + 1) if q[k]]
        double = sum((q[k] * q[l] / max(k, l)
                      for k in active for l in active), Decimal(0))
        partial = Decimal(0)
        integral = Decimal(0)
        for k in range(1, N):
            partial += q[k]
            integral += partial * partial / (k * (k + 1))
        partial += q[N]
        integral += partial * partial / N
        return str(double), str(integral), str(abs(double - integral))


def rational_certificates():
    e10_lower = sum((Fraction(10 ** k, math.factorial(k)) for k in range(15)), Fraction(0))
    # For k >= 8 the ratio of consecutive terms of exp(2) is <= 2/9.
    e2_upper = sum((Fraction(2 ** k, math.factorial(k)) for k in range(8)), Fraction(0))
    e2_upper += Fraction(2 ** 8, math.factorial(8)) / (1 - Fraction(2, 9))
    raw = [
        ("e10_positive_Taylor_lower_gt_10000", e10_lower, Fraction(10000), ">"),
        ("e2_Taylor_plus_geometric_upper_lt_10", e2_upper, Fraction(10), "<"),
        ("high_frequency_uniform_constant_lt_18", Fraction(160, 9) * (1 + Fraction(1, 9600)), Fraction(18), "<"),
        ("remainder_uniform_constant_lt_one_quarter", Fraction(12, 100) + Fraction(3, 1000000), Fraction(1, 4), "<"),
        ("sqrt18_lt_17_over_4", Fraction(18), Fraction(17, 4) ** 2, "<"),
    ]
    certificates = []
    for name, left, right, relation in raw:
        passed = left > right if relation == ">" else left < right
        certificates.append({
            "name": name,
            "left_exact": str(left), "relation": relation, "right_exact": str(right),
            "left_float": float(left), "right_float": float(right), "passed": passed,
        })
    return certificates


def main():
    periodic_expected = {10: 0.8897348486707274, 30: 0.8526169688388117, 100: 0.8346931235883828}
    periodic_rows = []
    for D, expected in periodic_expected.items():
        gram, integral, intervals = periodic_float(D)
        dgram, dintegral, derror = periodic_decimal(D)
        passed = max(abs(gram - integral), abs(gram - expected), abs(integral - expected)) < 1e-10
        passed = passed and Decimal(derror) < Decimal("1e-55")
        periodic_rows.append({
            "D": D, "gcd_sum_binary64": gram, "rational_jump_integral_binary64": integral,
            "absolute_route_difference_binary64": abs(gram - integral),
            "supplied_value": expected, "jump_intervals_on_0_1": intervals,
            "gcd_sum_decimal70": dgram, "rational_jump_integral_decimal70": dintegral,
            "absolute_route_difference_decimal70": derror, "passed": passed,
        })
    low_expected = {10: 0.253796755028872, 100: 0.695620499570173, 400: 0.899183509335655}
    low_rows = []
    for N, expected in low_expected.items():
        double, integral, boundary = low_energy_float(N)
        ddouble, dintegral, derror = low_energy_decimal(N)
        passed = max(abs(double - integral), abs(double - expected), abs(integral - expected)) < 1e-10
        passed = passed and Decimal(derror) < Decimal("1e-55")
        low_rows.append({
            "N": N, "double_kernel_binary64": double, "step_integral_plus_boundary_binary64": integral,
            "boundary_binary64": boundary, "absolute_route_difference_binary64": abs(double - integral),
            "supplied_value": expected, "double_kernel_decimal70": ddouble,
            "step_integral_plus_boundary_decimal70": dintegral,
            "absolute_route_difference_decimal70": derror, "passed": passed,
        })
    component_rows = []
    for T in [10.0, 10.1, 12.0, 20.0, 50.0, 100.0]:
        N = math.floor(T * T)
        delta = math.sqrt(math.log(T)) / (T * T)
        low2 = 18 * N / (T * T)
        high2 = (160 / 9) * (1 + math.pi ** 2 * math.log(T) / (96 * T ** 4))
        remainder2 = 24 * T * T / (math.exp(T) * math.log(T)) + 3 / (math.exp(T) * T * T)
        component_rows.append({
            "T": T, "N": N, "delta": delta, "harmonic_norm_bound": 1.0,
            "low_frequency_squared_bound": low2,
            "high_frequency_squared_bound_as_supplied": high2,
            "remainder_squared_bound": remainder2,
            "triangle_squared_bound_using_these_values": (1 + math.sqrt(low2) + math.sqrt(high2) + math.sqrt(remainder2)) ** 2,
            "passed": low2 <= 18 and high2 <= 18 and remainder2 <= 0.25,
        })
    certificates = rational_certificates()
    all_passed = all(row["passed"] for row in periodic_rows + low_rows + component_rows + certificates)
    data = {
        "status": "PASS" if all_passed else "FAIL",
        "scope": "Independent finite identity checks and exact arithmetic checks for the analytic constant proof; no claim of full-norm boundedness.",
        "theorem_domain": "integer D >= ceil(exp(10)) = 22027",
        "table_domain_note": "The supplied D <= 100 and N <= 400 tables test identities only; they do not sample the theorem's D-domain.",
        "precision_note": "Binary64 and Decimal(precision=70) are not interval enclosures. Rational certificates are exact.",
        "periodic_gram": periodic_rows,
        "low_frequency_energy": low_rows,
        "component_diagnostics": component_rows,
        "exact_rational_certificates": certificates,
        "sha256": {
            "EXPECTATIONS.md": hashlib.sha256((BASE / "EXPECTATIONS.md").read_bytes()).hexdigest(),
            "check_second_constants.py": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        },
    }
    output = BASE / "constant_audit_results.json"
    output.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": data["status"], "output": output.name,
                      "periodic_cases": len(periodic_rows), "low_frequency_cases": len(low_rows),
                      "component_cases": len(component_rows), "rational_certificates": len(certificates)}))
    if not all_passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

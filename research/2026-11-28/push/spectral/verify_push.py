"""Small exact and interval checks; no large LZ matrix or zero search."""
from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
import json
from flint import arb, ctx
ctx.prec = 160


def chi4(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def mu(n):
    result, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            result = -result
            if n % p == 0:
                return 0
        p += 1
    return -result if n > 1 else result


def step(u):
    n = u.numerator // u.denominator if isinstance(u, Q) else u
    return int(n % 4 in (1, 2))


def exact_cell(a, m):
    left, right = Q(m), Q(m + 1)
    cuts = [left, right]
    for n in range(1, int(a * (m + 1)) + 2, 2):
        pos = Q(n) / a
        if left < pos < right:
            cuts.append(pos)
    cuts.sort()
    integral = Q(0)
    for u, v in zip(cuts, cuts[1:]):
        integral += step(a * (u + v) / 2) * (1 / u - 1 / v)
    return m * (m + 1) * integral


def closed_cell(m):
    r = m % 6
    if r in (0, 5):
        return Q(0)
    if r in (2, 3):
        return Q(1)
    if r == 1:
        return Q(m, 2 * m + 1)
    return Q(m + 1, 2 * m + 1)


N = 120
c = [Q(0)] + [exact_cell(Q(2, 3), m) for m in range(1, N + 1)]
assert all(c[m] == closed_cell(m) for m in range(1, N + 1))
d = [Q(0)] + [c[m] - c[m - 1] for m in range(1, N + 1)]
bcoef = [Q(0)]
for n in range(1, N + 1):
    bcoef.append(sum((mu(k) * chi4(k) * d[n // k]
                      for k in range(1, n + 1) if n % k == 0), Q(0)))
for m in range(1, N + 1):
    assert sum((bcoef[n] * step(m // n) for n in range(1, m + 1)), Q(0)) == c[m]
denominator_checks = []
for n in (1, 4, 7, 16, 32, 64, 120):
    actual_c = lcm(*(x.denominator for x in c[1:n + 1]))
    actual_b = lcm(*(x.denominator for x in bcoef[1:n + 1]))
    U = 2 * ((n - 1) // 3) + 1
    predicted = 3 * lcm(*range(1, U + 1, 2))
    assert actual_c == actual_b == predicted
    denominator_checks.append({"N": n, "U": U, "minimal_denominator": str(predicted)})

# Exact projected binary control.
a = Q(2, 3)
intervals = [(a / 4, a), (a / 16, a / 8)]
ctoy = [Q(0)]
for m in range(1, 26):
    lo, hi = Q(1, m + 1), Q(1, m)
    length = sum((max(Q(0), min(hi, v) - max(lo, u)) for u, v in intervals), Q(0))
    ctoy.append(m * (m + 1) * length)
dtoy = {m: ctoy[m] - ctoy[m - 1] for m in range(1, len(ctoy))
        if ctoy[m] != ctoy[m - 1]}
assert dtoy == {1: Q(1, 3), 2: Q(2, 3), 6: Q(-1), 12: Q(1), 24: Q(-1)}

# Rigorous elementary upper bound beta(1/2)<0.67 using Euler's transform.
terms = [1 / arb(2 * n + 1).sqrt() for n in range(10)]
euler = arb(0)
for k in range(10):
    euler += terms[0] / 2 ** (k + 1)
    terms = [terms[j] - terms[j + 1] for j in range(len(terms) - 1)]
beta_upper = euler + arb(1) / 1024
cap_b = arb(67) / 100
assert beta_upper < cap_b

pi = arb.pi()
mean = pi / 4
theta = cap_b.acos()
radius = 4 * theta ** 2 / pi ** 2
integral_upper = (theta ** 3 / 6 + theta ** 5 / 60 + theta ** 7 / 315
                  + 17 * theta ** 9 / 22680
                  + theta * (pi ** 2 / 8) * radius ** 5 / (5 * 11 * (1 - radius)))
capped_mean = 1 - 2 * theta / pi + 2 * cap_b * (1 - cap_b ** 2).sqrt() / pi
A_upper = 2 / pi * (theta * cap_b.log() + integral_upper) + (mean - capped_mean) / 2
J_upper = A_upper - mean.log()
D_upper = 1 - (-2 * J_upper).exp()
assert J_upper < arb(769) / 8000  # 0.096125
assert D_upper < arb(7) / 40

# Algebraic root control, using exact rational isolating interval.
lo, hi = Q(6823278, 10**7), Q(6823279, 10**7)
assert lo ** 3 + lo - 1 < 0 < hi ** 3 + hi - 1
assert lo > Q(1, 2) and hi * hi < Q(1, 2)

result = {
    "all_checks_passed": True,
    "exact_projected_chi4_cells_checked": N,
    "exact_prefix_inverse_checked": N,
    "denominator_checks": denominator_checks,
    "first_coefficients": [str(x) for x in bcoef[1:13]],
    "binary_control_projected_dirichlet_coefficients": {str(k): str(v) for k, v in dtoy.items()},
    "binary_bad_root_exact_interval": [str(lo), str(hi)],
    "arb_bits": ctx.prec,
    "beta_half_upper_expression": str(beta_upper),
    "J_upper_expression": str(J_upper),
    "D_upper_expression": str(D_upper),
    "rigorous_conclusions": ["J_beta < 0.096125", "D_infinity < 0.175"],
}
target = Path(__file__).with_name("verified_push.json")
target.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps({"all_checks_passed": True, "exact_cells": N,
                  "J_upper": str(J_upper), "D_upper": str(D_upper),
                  "output": str(target)}, indent=2))

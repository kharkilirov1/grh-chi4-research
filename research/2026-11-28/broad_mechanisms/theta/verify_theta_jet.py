#!/usr/bin/env python3
"""Elementary interval audit of beta-theta potential and second Turan kernel.

This is not a GRH certificate.  It verifies two local obstructions to specific
sufficient criteria, with a rigorous bound for the entire omitted theta tail.
The analytic derivations are in THETA_TURAN_AUDIT.md.
"""

from fractions import Fraction
from math import factorial
from pathlib import Path
import json
import mpmath
from mpmath import iv


iv.dps = 70
alpha = Fraction(3, 2)
polynomials = [[Fraction(1)]]
for j in range(8):
    old = polynomials[-1]
    new = [Fraction(0) for _ in range(len(old) + 1)]
    for k, a in enumerate(old):
        new[k] += (alpha + 2 * k) * a
        new[k + 1] -= 2 * a
    polynomials.append(new)


def polynomial_value(coefs, x):
    result = iv.mpf(0)
    for c in reversed(coefs):
        result = result * x + iv.mpf(c.numerator) / c.denominator
    return result


# On |z|=r, Re(exp(2z)) >= exp(-2r)cos(2r).
# Cauchy's derivative bound therefore bounds the n-th theta summand.
r = iv.mpf(1) / 8
c = iv.exp(-2 * r) * iv.cos(2 * r)
d = iv.pi * c / 4
first_omitted = 13
ratio = (iv.mpf(first_omitted + 2) / first_omitted
         * iv.exp(-4 * d * (first_omitted + 1)))
base_tail = (2 * iv.exp(iv.mpf(3) * r / 2) * first_omitted
             * iv.exp(-d * first_omitted**2) / (1 - ratio))

derivatives = []
tail_bounds = []
for j, coefs in enumerate(polynomials):
    finite_sum = iv.mpf(0)
    for n in range(1, first_omitted, 2):
        a = iv.pi * n * n / 4
        finite_sum += (2 * n * (-1)**((n - 1) // 2)
                       * iv.exp(-a) * polynomial_value(coefs, a))
    tail = factorial(j) * r**(-j) * base_tail
    derivatives.append(finite_sum + iv.mpf([-1, 1]) * tail)
    tail_bounds.append(tail)

K0 = derivatives[0]
A, B, C, E = [derivatives[2 * j] / factorial(2 * j) / K0
              for j in range(1, 5)]
v2 = -A
v4 = -B + A**2 / 2
v6 = -C + A * B - A**3 / 3
v8 = -E + A * C + B**2 / 2 - A**2 * B + A**4 / 4

# s(x)=K(sqrt(x)); its derivatives at 0 use even derivatives of K.
s = [factorial(j) * derivatives[2 * j] / factorial(2 * j)
     for j in range(5)]
D0 = s[1]**2 - s[0] * s[2]
D1 = s[1] * s[2] - s[0] * s[3]
D2 = s[2]**2 - s[0] * s[4]
second_level_curvature = D2 / D0 - (D1 / D0)**2

# K_k(u)=exp(ku/2)eta(i exp(2u))^k, up to positive constants.
# beta corresponds to k=3.  The sign of (log D_k)''(0) changes at k_star.
W2, W3, W4 = 2 * v4, 6 * v6, 24 * v8
log_W2_curvature = W4 / W2 - (W3 / W2)**2
k_star = 3 * log_W2_curvature / (2 * W2)

checks = {
    "tail_ratio_below_1e-13": bool(ratio < iv.mpf("1e-13")),
    "all_derivative_tail_bounds_below_1e-29": all(bool(t < iv.mpf("1e-29")) for t in tail_bounds),
    "quartic_model_quadratic_coefficient_positive": bool(v2 > 0),
    "quartic_model_quartic_coefficient_positive": bool(v4 > 0),
    "exact_potential_u6_coefficient_below_minus_1_50": bool(v6 < iv.mpf("-1.50")),
    "second_level_kernel_positive_at_zero": bool(D0 > 3),
    "second_level_log_curvature_above_9": bool(second_level_curvature > 9),
    "k_star_above_6_49": bool(k_star > iv.mpf("6.49")),
    "k_star_below_6_50": bool(k_star < iv.mpf("6.50")),
}
if not all(checks.values()):
    raise ArithmeticError(checks)

result = {
    "status": "verified_elementary_interval_bounds",
    "scope": "Two sufficient-criterion obstructions, not a counterexample to GRH or to coefficient Turan inequalities",
    "mpmath_version": mpmath.__version__,
    "interval_decimal_precision": iv.dps,
    "theta_terms_used": list(range(1, first_omitted, 2)),
    "tail_bound_formula": "2 exp(3r/2) j! r^(-j) N exp(-d N^2)/(1-q), r=1/8, N=13, d=pi exp(-2r)cos(2r)/4, q=(N+2)/N exp(-4d(N+1))",
    "checks": checks,
    "bounds": {
        "K0": str(K0),
        "potential_u2": str(v2),
        "potential_u4": str(v4),
        "potential_u6": str(v6),
        "potential_u8": str(v8),
        "D0": str(D0),
        "second_level_log_curvature_at_zero": str(second_level_curvature),
        "eta_power_local_threshold_k_star": str(k_star),
        "largest_derivative_tail_bound": str(tail_bounds[-1]),
        "tail_ratio": str(ratio),
    },
}
out = Path(__file__).with_name("theta_jet_intervals.json")
out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps(result, indent=2))

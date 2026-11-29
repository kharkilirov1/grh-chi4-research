#!/usr/bin/env python3
"""Independent interval check of E_3-E_arch > 1/4 for h=K'/K.

Only mpmath is required. The analytic reduction, the definition of the
energies, and the infinite-tail bounds are proved in NEGATIVE_THREE_PROOF.md.
This script evaluates only finite elementary expressions with mpmath.iv.
It does not calculate zeros, assume GRH, or run a window certificate.

Usage: python verify_negative_three.py [--output negative_three_bounds.json]
"""

import argparse
import json
from pathlib import Path

import mpmath
from mpmath import iv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path,
        default=Path(__file__).with_name("negative_three_bounds.json"),
    )
    args = parser.parse_args()
    iv.dps = 60
    pi, one = iv.pi, iv.mpf(1)

    def cosh(x):
        return (iv.exp(x) + iv.exp(-x)) / 2

    # Bounds on the eta product and its logarithmic derivative for x >= 1.
    q = iv.exp(-2 * pi)
    G_lower = one - 3 * q / (one - q)
    S_upper = 12 * pi * q / (one - q)**3

    # A universal upper bound on the central part of each negative edge,
    # replacing Lambda(n) by log(n), including non-prime integers harmlessly.
    def U(n):
        return (8 * pi**2 * iv.ln(n) * n**2 * iv.sqrt(n)
                * iv.exp(-pi * n / 2 + 4 / (pi * n)))

    # U(n+1)/U(n) is bounded by ratio_U for every n >= 20.
    ratio_U = ((one + one / (20 * iv.ln(20)))
               * (iv.mpf(21) / 20)**iv.mpf("2.5") * iv.exp(-pi / 2))
    central_upper = sum((U(n) for n in range(7, 21)), iv.mpf(0))
    central_upper += U(21) / (one - iv.mpf(".24"))

    # For the two exterior parts use x^(5/2) <= x^3 and a deliberately
    # generous elementary gamma-tail bound, V(n). Its ratio is < 1e-4.
    V7 = 64 * pi * 7 * iv.ln(7) * 50 * iv.exp(-pi * 50 / 4)
    ratio_V = ((iv.mpf(8) / 7) * (one + one / (7 * iv.ln(7)))
               * (iv.mpf(65) / 50) * iv.exp(-15 * pi / 4))
    exterior_upper = V7 / (one - iv.mpf(".0001"))
    other_negative_upper = central_upper + exterior_upper

    # Lower Riemann bound for the positive n=5 edge. On v in [0,.5],
    # both |u| and |u+log(5)| are positive; eta-product factors exceed .99
    # and each logarithmic-derivative correction is below .072.
    step = iv.mpf(".05")
    E5_lower = (8 * 5 * iv.ln(5) * iv.mpf(".99")**2 * step
                * sum((
                    iv.exp(-pi * 5 / 2 * cosh(2 * (j + 1) * step))
                    * (pi * 5 * cosh(2 * j * step) - iv.mpf("3.144"))**2
                    for j in range(10)
                ), iv.mpf(0)))
    difference_lower = E5_lower - other_negative_upper

    checks = {
        "eta_product_above_.99": bool(G_lower > iv.mpf(".99")),
        "score_correction_below_.072": bool(S_upper < iv.mpf(".072")),
        "central_ratio_below_.24": bool(ratio_U < iv.mpf(".24")),
        "exterior_ratio_below_.0001": bool(ratio_V < iv.mpf(".0001")),
        "E5_lower_above_.83": bool(E5_lower > iv.mpf(".83")),
        "other_negative_upper_below_.58": bool(other_negative_upper < iv.mpf(".58")),
        "difference_above_quarter": bool(difference_lower > iv.mpf(".25")),
    }
    if not all(checks.values()):
        raise ArithmeticError("An elementary interval bound was not certified")

    result = {
        "status": "verified_elementary_interval_bounds",
        "interpretation": "Under the analytic identities proved in NEGATIVE_THREE_PROOF.md, E3-Earch>1/4 for h=K'/K; this is not a GRH proof.",
        "mpmath_version": mpmath.__version__,
        "interval_decimal_precision": 60,
        "bounds": {
            "G_lower": str(G_lower), "S_upper": str(S_upper),
            "ratio_U": str(ratio_U), "ratio_V": str(ratio_V),
            "E5_lower": str(E5_lower),
            "other_negative_upper": str(other_negative_upper),
            "difference_lower": str(difference_lower),
        },
        "checks": checks,
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Independent audit of coherent frequencies and the geometric strengthening.

Requires python-flint.  All fresh small-kernel calculations use Arb.  CSV
diagnostics are explicitly imported, not certified by the interval calculations.

Usage:
    python check_second_geometry.py --csv /path/to/witness_norms_10000.csv
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from decimal import Decimal
from functools import lru_cache
from pathlib import Path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
ctx.prec = 256
PI = arb.pi()


def interval(x):
    assert x.is_finite(), "A nonfinite interval is not a certificate."
    return {"arb": str(x), "lower_rational": str(x.lower().fmpq()),
            "upper_rational": str(x.upper().fmpq())}


def midpoint_float(x):
    return float(x.mid())


def chi4(n):
    return (0, 1, 0, -1)[n % 4]


def mobius(n):
    out, p = 1, 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            out = -out
            if n % p == 0:
                return 0
        p += 1
    return -out if n > 1 else out


def arithmetic_sign(n):
    return mobius(n)*chi4(n)


def middle_s4(p, q):
    r = p % (4*q)
    return arb(1)/2 if r in (q, 3*q) else arb(int(q < r < 3*q))


@lru_cache(maxsize=None)
def cot_part(p, q):
    return sum((chi4(j)*middle_s4(p*j, q)*(PI*j/(4*q)).cot()
                for j in range(1, 2*q, 2)), arb(0))


@lru_cache(maxsize=None)
def kernel_cot(m, n):
    g = math.gcd(m, n)
    a, b = m//g, n//g
    return PI*(cot_part(a, b)+cot_part(b, a))/(4*g*a*b)


@lru_cache(maxsize=None)
def kernel_digamma(m, n):
    """Direct period sum; no cotangent reciprocity is used here."""
    g = math.gcd(m, n)
    a, b = m//g, n//g
    period = 4*a*b
    return sum((((arb(j+1)/period).digamma()-(arb(j)/period).digamma())
                for j in range(1, period)
                if (j//a) % 4 in (1, 2) and (j//b) % 4 in (1, 2)), arb(0))/(g*period)


def pairing_f_with(D, n, kernel):
    T = arb(D).log()
    return sum((arithmetic_sign(m)*(1-arb(m).log()/T)*kernel(m, n)
                for m in range(1, D) if arithmetic_sign(m)), arb(0))


def jump_at(n, kernel):
    return arithmetic_sign(n)/arb(n).log()*(2*pairing_f_with(n, n, kernel)-PI/(4*n))


def norm_of(weights):
    return sum((v*w*kernel_cot(m, n)
                for m, v in weights.items() for n, w in weights.items()), arb(0))


def mean_of(weights):
    return sum((w*PI/(4*n) for n, w in weights.items()), arb(0))


def balance_at(D_text):
    D = arb(D_text)
    T = D.log()
    upper = int(Decimal(D_text))
    ns = [n for n in range(1, upper+1) if arithmetic_sign(n)]
    U = {n: arithmetic_sign(n)*(T-arb(n).log()) for n in ns}
    direct = norm_of(U)-T*mean_of(U)

    smooth = arb(0)
    H = {}
    for i, n in enumerate(ns):
        H[n] = arb(arithmetic_sign(n))
        left = arb(n).log()
        right = arb(ns[i+1]).log() if i+1 < len(ns) else T
        delta_left, delta_right = T-left, T-right
        smooth += (delta_left*delta_left-delta_right*delta_right)*(norm_of(H)-mean_of(H))

    jumps = sum((arithmetic_sign(n)*arb(n).log()*(T-arb(n).log())*
                 (2*pairing_f_with(n, n, kernel_cot)-PI/(4*n))
                 for n in ns if n > 1), arb(0))
    residual = direct-smooth-jumps
    assert residual.is_finite() and residual.contains(0)
    return {"D": D_text, "direct_Q_star": interval(direct),
            "smooth_part": interval(smooth), "jump_part": interval(jumps),
            "residual_contains_zero": True, "residual": interval(residual)}


def locate_csv(argument):
    if argument:
        return Path(argument).resolve()
    suffix = Path("continuation/2026-11-29_multiview_audit/witness_norms_10000.csv")
    candidates = [HERE.parent/"2026-11-29_multiview_audit"/"witness_norms_10000.csv",
                  HERE.parent/"variance_scale_publication"/suffix,
                  HERE.parent/"multiview_publication"/suffix]
    for p in candidates:
        if p.is_file():
            return p
    raise FileNotFoundError("Pass --csv /path/to/witness_norms_10000.csv")


def inspect_csv(path):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    by_D = {int(row["D"]): row for row in rows}
    assert len(by_D) == len(rows)
    assert set(range(2, 10001)) <= set(by_D)
    summaries = []
    for lower, upper in ((2, 200), (4, 200), (2, 10000), (4, 10000)):
        selected = [(D, Decimal(by_D[D]["J"])-Decimal(by_D[D]["A"]))
                    for D in range(lower, upper+1)]
        positive = [(D, str(v)) for D, v in selected if v > 0]
        lo, hi = min(selected, key=lambda t: t[1]), max(selected, key=lambda t: t[1])
        summaries.append({"D_from": lower, "D_through": upper,
                          "number_rows": len(selected), "positive_J_minus_A": positive,
                          "minimum": {"D": lo[0], "J_minus_A": str(lo[1])},
                          "maximum": {"D": hi[0], "J_minus_A": str(hi[1])}})
    for D, expected in ((10, "0.869560226998409"), (100, "0.932880094221796")):
        assert abs(Decimal(by_D[D]["J"])-Decimal(expected)) < Decimal("1e-12")
    selected_rows = [{"D": D, "A": by_D[D]["A"], "J": by_D[D]["J"],
                      "J_minus_A": str(Decimal(by_D[D]["J"])-Decimal(by_D[D]["A"]))}
                     for D in (2, 3, 4, 5, 10, 11, 100, 200, 1000, 10000)]
    return {"scope": "Imported finite numerical diagnostics; not Arb-certified J values.",
            "source_csv_name": path.name,
            "source_csv_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "rows": len(rows), "range_summaries": summaries,
            "selected_rows": selected_rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv")
    parser.add_argument("--output", default=str(HERE/"second_geometry_checks.json"))
    args = parser.parse_args()
    expected = HERE/"GEOMETRY_EXPECTATIONS.md"
    assert expected.is_file(), "Write expectations before performing checks."

    K13 = kernel_digamma(1, 3)
    closed_K13 = PI*(2-arb(3).sqrt())/12
    assert K13.overlaps(closed_K13)
    w5 = 1-arb(3).log()/arb(5).log()
    threshold = 2*arb(3).sqrt()-3
    assert 0 < w5 < threshold

    jump_cot = jump_at(11, kernel_cot)
    jump_digamma = jump_at(11, kernel_digamma)
    lower, upper = arb(6938)/1000000, arb(6939)/1000000
    assert jump_cot.overlaps(jump_digamma)
    assert lower < jump_digamma < upper
    assert lower < jump_cot < upper
    pair_checks = []
    for m in (1, 3, 5, 7):
        cot = kernel_cot(m, 11)
        dig = kernel_digamma(m, 11)
        assert cot.overlaps(dig)
        pair_checks.append({"m": m, "n": 11, "cotangent": interval(cot),
                            "direct_digamma": interval(dig), "overlap": True})

    p_rows = []
    for D in (8, 9, 10, 11, 32, 100, 400):
        T = arb(D).log()
        band = [k for k in range((3*D+1)//2, 2*D+1) if k % 2]
        assert len(band) == (D+2)//4
        assert 8*len(band) >= D
        energy = 8/(PI**2*T**2)*sum(((arb(k)/D).log()**2/k**2 for k in band), arb(0))
        assert energy < 1/(D*T**2)
        p_rows.append({"D": D, "odd_count": len(band), "period_energy": interval(energy),
                       "period_energy_times_D_logD_squared": interval(energy*D*T**2)})
    generic_period_constant = 8*arb(2).log()**2/PI**2
    assert generic_period_constant < 1
    coherent_lower_constant = PI**2*(arb(3)/2).log()**2/4096

    balance = [balance_at(D) for D in ("7.5", "10", "11", "20", "30")]
    report = {"scope": "Text audit; the user's original ZIP and Fraction certificate were not available.",
              "precision_bits": ctx.prec,
              "expectations_sha256": hashlib.sha256(expected.read_bytes()).hexdigest(),
              "K_1_3": {"digamma": interval(K13), "closed_form": interval(closed_K13)},
              "D_real_3_through_5": {"w_at_5": interval(w5), "threshold": interval(threshold),
                                      "strict_gap_at_5": interval(threshold-w5)},
              "jump_at_11": {"cotangent": interval(jump_cot), "direct_digamma": interval(jump_digamma),
                             "strict_rational_claim": "6938/1000000 < jump < 6939/1000000",
                             "claim_certified_by_both_routes": True,
                             "kernel_pair_checks": pair_checks},
              "coherent_frequency_example": {"generic_period_upper_constant": interval(generic_period_constant),
                                               "local_energy_lower_constant": interval(coherent_lower_constant),
                                               "finite_normalization_checks": p_rows},
              "balance_identity_checks": balance,
              "stored_witness_diagnostics": inspect_csv(locate_csv(args.csv))}
    Path(args.output).write_text(json.dumps(report, indent=2)+"\n")
    print("Jump at n=11:", jump_digamma)
    print("Claimed strict rational interval: CERTIFIED by two kernel routes")
    print("Finite balance checks:", len(balance), "passed")
    for row in report["stored_witness_diagnostics"]["range_summaries"]:
        print("CSV", row["D_from"], "..", row["D_through"],
              "positive gaps:", len(row["positive_J_minus_A"]), "max:", row["maximum"])
    print("Wrote", Path(args.output).resolve())


if __name__ == "__main__":
    main()

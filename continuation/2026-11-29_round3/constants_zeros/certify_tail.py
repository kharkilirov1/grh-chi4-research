#!/usr/bin/env python3
"""Explicit unconditional zero-sum tails using BMOR and Rademacher bounds.

BMOR Corollary 1.2 bounds the count of all zeros of beta with both signs of
the ordinate and with multiplicity. BMOR Lemma 5.6 gives the L12 bound.
The resulting enclosures are rigorous but intentionally make no precision claim
that the displayed widths do not support.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json

from flint import arb, ctx, fmpq

from certify_constants import encode_interval

HERE = Path(__file__).resolve().parent
SOURCE_URL = "https://personal.math.ubc.ca/~bennett/BeMaObRe-MathComp-2021.pdf"


def decode_interval(obj):
    a, b = fmpq(obj["lower_rational"]), fmpq(obj["upper_rational"])
    return arb((a + b) / 2, (b - a) / 2)


def moment_bound(T, nT, p, a, b):
    """Upper bound for sum_{|Im rho|>T} |Im rho|^(-p), p>1."""
    return (-nT * T ** (-p)
        + p / arb.pi() * T ** (1 - p)
          * (((2 * T / arb.pi()).log() - 1) / (p - 1) + 1 / (p - 1) ** 2)
        + T ** (-p) * (a * (4 * T).log() + b + a / p))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--height", type=int, default=300)
    ap.add_argument("--bits", type=int, default=256)
    args = ap.parse_args()
    ctx.prec = args.bits
    root = HERE / ("zeros_T" + str(args.height))
    receipt_path = root / "receipt.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    assert receipt["status"] == "PASSED"
    assert receipt["all_zeros_in_height_range_simple_and_critical"]
    assert receipt["height"] == args.height >= 1
    for name, expected_hash in receipt["files_sha256"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == expected_hash
    T, nT = arb(args.height), receipt["both_signs_zero_count"]
    head = decode_interval(receipt["finite_sum_B1H"])
    options = [("0.247", "6.894"), ("0.298", "4.358")]
    results = {}
    for mode in ["all_nontrivial_zeros", "critical_line_zeros_only"]:
        rows, best = [], None
        for eta_n in range(1, 51):
            eta = arb(eta_n) / 100
            critical = mode == "critical_line_zeros_only"
            alpha = ((arb(1) / 2 if critical else arb(1)) + eta) / 2
            p = 2 - alpha
            base = 6 / arb.pi() * (1 + (arb(9) / 4 if critical else 4) / T ** 2).sqrt()
            C = (1 + eta).zeta() * base ** alpha
            for a, b in options:
                M = moment_bound(T, nT, p, arb(a), arb(b))
                assert M > 0
                R = C * M
                row = {"eta": str(fmpq(eta_n, 100)), "alpha": encode_interval(alpha),
                       "p": encode_interval(p), "zero_count_error": {"a": a, "b": b},
                       "L_bound_C": encode_interval(C), "tail_abs_bound": encode_interval(R)}
                rows.append(row)
                # Selection affects efficiency only. Every candidate bound is valid;
                # compare exact rational outward upper endpoints to avoid any float decision.
                if best is None or R.upper().fmpq() < best[0]:
                    best = (R.upper().fmpq(), row)
        radius = best[0]
        enclosure = head + arb(0, radius)
        results[mode] = {"best_bound": best[1], "B1H_enclosure": encode_interval(enclosure),
                         "candidate_count": len(rows), "candidate_bounds": rows}
        print(mode, "tail <=", arb(radius), "full enclosure", enclosure, flush=True)
    # On the verified finite range every zero has Re=1/2. For all remaining
    # zeros, S_abs-B_log = 1/2 sum (2 Re rho-1)^2/(|rho|^2 |1-rho|^2)
    # is bounded above by 1/2 sum |Im rho|^-4.
    corrections = [moment_bound(T, nT, arb(4), arb(a), arb(b)) / 2 for a, b in options]
    correction_upper = min(x.upper().fmpq() for x in corrections)
    B_log = arb.const_euler() + 6 * arb(2).log() + 5 * arb.pi().log() - 8 * (arb(1) / 4).lgamma()
    B_abs = B_log + arb(correction_upper / 2, correction_upper / 2)
    constants_path = HERE / "CONSTANTS_INTERVAL_CERTIFICATE.json"
    constants = json.loads(constants_path.read_text(encoding="utf-8"))
    kappa = decode_interval(constants["kappa_pi_squared_over_4_times_CF"])
    output = {
        "status": "PASSED", "assertion_status": "вычислено — строгие широкие интервалы",
        "grh_proved": False, "global_GRH_assumed": False,
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "height": args.height, "bits": args.bits, "nT": nT,
        "finite_B1H_head": encode_interval(head), "tails": results,
        "B11_positive_sum_minus_B_log_upper": encode_interval(arb(correction_upper)),
        "B11_positive_sum_all_zeros_enclosure": encode_interval(B_abs),
        "kappa_times_B11_positive_sum_enclosure": encode_interval(kappa * B_abs),
        "target_equality_certified": False,
        "comparison_resolution": "Neither enclosure distinguishes the heuristic 0.1701 from kappa*B_log near 0.16972. No equality, inequality between them, or projection asymptotic is established.",
        "zero_count_bound_source": {"url": SOURCE_URL, "theorem": "Corollary 1.2, p.1456 (PDF p.2)",
            "formula": "N(t,chi4) <= (t/pi)*log(2*t/(pi*e)) + a*log(4*t)+b; (a,b)=(.247,6.894) or(.298,4.358); t>=5/7; both signs, multiplicity."},
        "L_value_bound_source": {"url": SOURCE_URL, "theorem": "Lemma 5.6, equation(5.3), p.1469 (PDF p.15)",
            "formula": "|L(s,chi12)| <= zeta(1+eta)*[(12/(2*pi))*|s+1|]^((1+eta-Re(s))/2), 0<eta<=1/2, -eta<=Re(s)<=1+eta."},
        "tail_proof": "Stieltjes integration: sum_{|gamma|>T}|gamma|^(-p) = -N(T)*T^(-p) + p*integral_T^infinity N(t)*t^(-p-1)dt; replace N by BMOR bound and integrate log and power terms exactly. For the critical-only sum use Ncrit(T)=N(T) from the finite certificate and Ncrit(t)<=N(t).",
        "input_sha256": {str(receipt_path.relative_to(HERE)): hashlib.sha256(receipt_path.read_bytes()).hexdigest(),
                         constants_path.name: hashlib.sha256(constants_path.read_bytes()).hexdigest()},
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (HERE / "B1H_TAIL_CERTIFICATE.json").write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("B11 abs - B_log <=", arb(correction_upper), "B11abs", B_abs, flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Combine certified finite zeros with the analytic sum and an off-line tail.

No global GRH premise. The narrow result concerns all nontrivial zeros counted
with multiplicity, not the critical-only Burnol subsum.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
from flint import arb, ctx
from certify_constants import encode_interval
from certify_tail import decode_interval, moment_bound

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--height", type=int, default=3000)
    ap.add_argument("--bits", type=int, default=256)
    args = ap.parse_args()
    ctx.prec = args.bits
    receipt_path = HERE / ("zeros_T" + str(args.height)) / "receipt.json"
    signed_path = HERE / "SIGNED_SUM_CERTIFICATE.json"
    constants_path = HERE / "CONSTANTS_INTERVAL_CERTIFICATE.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    signed = json.loads(signed_path.read_text(encoding="utf-8"))
    constants = json.loads(constants_path.read_text(encoding="utf-8"))
    assert receipt["status"] == signed["status"] == constants["status"] == "PASSED"
    assert receipt["all_zeros_in_height_range_simple_and_critical"]
    for name, expected in receipt["files_sha256"].items():
        assert hashlib.sha256((receipt_path.parent / name).read_bytes()).hexdigest() == expected
    T, nT = arb(args.height), receipt["both_signs_zero_count"]
    options = [("0.247", "6.894"), ("0.298", "4.358")]
    best, rows = None, []
    for en in range(1, 51):
        eta = arb(en) / 100
        alpha = (1 + eta) / 2
        p = 3 - alpha
        C = (1 + eta).zeta() * (6 / arb.pi() * (1 + 4 / T ** 2).sqrt()) ** alpha
        for a, b in options:
            M = moment_bound(T, nT, p, arb(a), arb(b))
            assert M > 0
            R = C * M
            row = {"eta_numerator_over_100": en, "zero_count_a": a, "zero_count_b": b,
                   "p": encode_interval(p), "C": encode_interval(C), "tail_abs_bound": encode_interval(R)}
            rows.append(row)
            if best is None or R.upper().fmpq() < best[0]:
                best = (R.upper().fmpq(), row)
    S_an = decode_interval(signed["S_an"])
    B_all = S_an + arb(0, best[0])
    finite_head = decode_interval(receipt["finite_sum_B1H"])
    actual_signed_tail = S_an - finite_head + arb(0, best[0])
    B_log = decode_interval(constants["B_log"])
    kappa = decode_interval(constants["kappa_pi_squared_over_4_times_CF"])
    D = min((moment_bound(T, nT, arb(4), arb(a), arb(b)) / 2).upper().fmpq()
            for a, b in options)
    B11_abs = B_log + arb(D / 2, D / 2)
    target_log, target_abs = kappa * B_log, kappa * B11_abs
    margin_log = B_all.lower().fmpq() - target_log.upper().fmpq()
    margin_abs = B_all.lower().fmpq() - target_abs.upper().fmpq()
    separated = margin_log > 0 and margin_abs > 0
    out = {
        "status": "PASSED", "grh_proved": False, "global_GRH_assumed": False,
        "assertion_status": "доказано + вычислено — строгий интервальный вывод",
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "bits": args.bits, "height": args.height, "count_both_signs": nT,
        "definition": "B1H_all=sum_rho m_rho*conjugate(L(rho,chi12))/abs(rho)^2 over ALL nontrivial beta zeros.",
        "S_an": encode_interval(S_an), "best_tail": best[1], "candidate_bounds": rows,
        "finite_head_B1H_up_to_T": encode_interval(finite_head),
        "actual_signed_tail_B1H_beyond_T": encode_interval(actual_signed_tail),
        "actual_signed_tail_definition": "R_T=sum_{|Imrho|>T} m_rho*conjugate(L12(rho))/abs(rho)^2; bounded as S_an-H_T plus the off-line comparison error, NOT by assuming that L12 averages to 1.",
        "B1H_all": encode_interval(B_all), "B11_positive_all": encode_interval(B11_abs),
        "B11_positive_minus_B_log_upper": encode_interval(arb(D)),
        "kappa_times_B_log": encode_interval(target_log),
        "kappa_times_B11_positive_all": encode_interval(target_abs),
        "B1H_all_over_B11_positive_all": encode_interval(B_all / B11_abs),
        "strictly_greater_than_both_kappa_targets": separated,
        "lower_margin_vs_kappa_B_log_rational": str(margin_log),
        "lower_margin_vs_kappa_B11_positive_rational": str(margin_abs),
        "lower_margin_vs_kappa_B11_positive": encode_interval(arb(margin_abs)),
        "critical_only_sum": "UNRESOLVED at this precision; the off-line comparison does not transfer to a sum that discards off-line zeros.",
        "proof": "All zeros up to T are independently proved critical. Conjugation and 1/abs(rho)^2-1/[rho(1-rho)]=(1-2Re(rho))/[abs(rho)^2(1-rho)] give |B1H_all-S_an|<=sum_{|Imrho|>T}|L12(rho)|/|Imrho|^3. BMOR/Rademacher and exact Stieltjes integration bound this tail. No assumption is made about zeros above T.",
        "input_sha256": {str(p.relative_to(HERE)): hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in [receipt_path, signed_path, constants_path]},
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    path = HERE / ("B1H_SIGNED_CERTIFICATE_T" + str(args.height) + ".json")
    path.write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for key in ["B1H_all", "finite_head_B1H_up_to_T", "actual_signed_tail_B1H_beyond_T", "kappa_times_B_log", "kappa_times_B11_positive_all", "lower_margin_vs_kappa_B11_positive"]:
        print(key, out[key]["lower"], out[key]["upper"], flush=True)
    print("STRICT_SEPARATION", separated, flush=True)


if __name__ == "__main__":
    main()

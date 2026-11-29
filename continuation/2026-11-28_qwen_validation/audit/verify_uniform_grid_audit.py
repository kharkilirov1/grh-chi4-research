"""Reproducible arithmetic checks for the supplied uniform-grid note.

No zero search or large matrix solve is performed.  The input files are read-only.
All decimal computations are diagnostics, not interval certificates.
"""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp


AUDIT = Path(__file__).resolve().parent
INPUT = (
    AUDIT.parent
    / "inputs/antigravity/research/2026-11-29/spectral_and_blaschke_sync"
)
SOURCE = INPUT / "UNIFORM_GRID_DISCRETIZATION.md"
EXPECTED_SHA256 = "65b7bef2fca28966b2aaaac6334b04d7e681541f12cfa907c92b5380b1712ca2"


def dec(x: mp.mpf, digits: int = 60) -> str:
    return mp.nstr(x, digits)


def main() -> None:
    source_sha = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    assert source_sha == EXPECTED_SHA256
    table_path = INPUT / "high_k13_results.json"
    table = json.loads(table_path.read_text(encoding="utf-8"))

    constant_runs = []
    for dps in (50, 80, 100):
        with mp.workdps(dps):
            b11_gamma = (
                mp.euler + 6 * mp.log(2) + 5 * mp.log(mp.pi)
                - 8 * mp.loggamma(mp.mpf(1) / 4)
            )
            beta_prime_direct = mp.dirichlet(1, [0, 1, 0, -1], 1)
            b11_direct = 2 * (
                mp.log(2) - mp.log(mp.pi) / 2 - mp.euler / 2
                + 4 * beta_prime_direct / mp.pi
            )
            beta_prime_diff = mp.diff(
                lambda s: mp.dirichlet(s, [0, 1, 0, -1]), mp.mpf(1)
            )
            b11_diff = 2 * (
                mp.log(2) - mp.log(mp.pi) / 2 - mp.euler / 2
                + 4 * beta_prime_diff / mp.pi
            )
            constant_runs.append({
                "dps": dps,
                "gamma_formula": dec(b11_gamma, min(dps - 8, 75)),
                "dirichlet_derivative_argument": dec(b11_direct, min(dps - 8, 75)),
                "absolute_difference_two_stable_routes": dec(abs(b11_gamma - b11_direct)),
                "mp_diff_of_dirichlet_at_one_diagnostic": dec(b11_diff, 40),
            })
            assert abs(b11_gamma - b11_direct) < mp.mpf(10) ** (-(dps - 8))

    with mp.workdps(90):
        b11 = (
            mp.euler + 6 * mp.log(2) + 5 * mp.log(mp.pi)
            - 8 * mp.loggamma(mp.mpf(1) / 4)
        )
        b11_printed = mp.mpf("0.1555679799014641268151677")
        t1_literal = mp.mpf("6.0209489046976")
        phase = 2 * t1_literal * mp.log(2)
        phase_mod = phase - 2 * mp.pi
        values = [mp.mpf(str(row["k_plus_1_gamma_k"])) for row in table["steps"]]
        last = table["levels"][-1]
        relative_gap = 100 * (
            b11 - mp.mpf(str(last["lnN_delta"]))
        ) / b11
        numeric = {
            "B11_formula": "EulerGamma + 6*log(2) + 5*log(pi) - 8*logGamma(1/4)",
            "B11_evaluated": dec(b11),
            "B11_printed_in_supplied_json": str(b11_printed),
            "printed_minus_evaluated": dec(b11_printed - b11),
            "relative_error_printed": dec(b11_printed / b11 - 1),
            "literal_t1": str(t1_literal),
            "phase_2_t1_log2": dec(phase),
            "phase_mod_2pi": dec(phase_mod),
            "phase_mod_degrees": dec(phase_mod * 180 / mp.pi),
            "dyadic_period_steps": dec(2 * mp.pi / phase_mod),
            "first_pair_share_using_corrected_B11": dec(2 / (mp.mpf("0.25") + t1_literal**2) / b11),
            "first_pair_share_using_supplied_B11": dec(2 / (mp.mpf("0.25") + t1_literal**2) / b11_printed),
            "mean_k10_to_k12": dec(sum(values[10:13]) / 3),
            "mean_k7_to_k12": dec(sum(values[7:13]) / 6),
            "step_12_share_percent_from_supplied_table": dec(100 * mp.mpf(str(table["steps"][12]["share_of_step"]))),
            "level_13_logN_delta_from_supplied_table": str(last["lnN_delta"]),
            "level_13_relative_gap_B11_percent": dec(relative_gap),
            "level_13_cos2_from_supplied_table": str(last["cos2_q_r"]),
            "interior_local_minimum_indices_in_supplied_table": [
                i for i in range(1, len(values) - 1)
                if values[i] < values[i - 1] and values[i] < values[i + 1]
            ],
            "interior_local_maximum_indices_in_supplied_table": [
                i for i in range(1, len(values) - 1)
                if values[i] > values[i - 1] and values[i] > values[i + 1]
            ],
            "k12_local_maximum_limitation": "Right neighbor gamma_13 is absent; only a terminal maximum in the supplied finite table is observed.",
        }

    delta = [Fraction(1), Fraction(9, 10), Fraction(9, 10), Fraction(9, 10)]
    gains = [Fraction(1, 10), Fraction(0), Fraction(0)]
    c = Fraction(1, 9)
    gamma = [gains[j] / delta[j] for j in range(3)]
    assert sum(gains) >= c * delta[2]
    assert sum(gamma) < c
    counterexample = {
        "K": 0,
        "delta": [str(x) for x in delta],
        "g": [str(x) for x in gains],
        "gamma": [str(x) for x in gamma],
        "c": str(c),
        "claimed_premise_lhs": str(sum(gains)),
        "claimed_premise_rhs": str(c * delta[2]),
        "claimed_conclusion_lhs": str(sum(gamma)),
        "claimed_conclusion_rhs": str(c),
        "premise_true": True,
        "conclusion_false": True,
        "hilbert_realization": "R^2, u=sqrt(1/10)e1+sqrt(9/10)e2, v=e1, V0={0}, V1=V2=V3=span(e1)",
    }

    result = {
        "schema": "uniform-grid-numeric-audit/v1",
        "source": str(SOURCE),
        "source_sha256": source_sha,
        "source_sha256_matches": True,
        "table_source": str(table_path),
        "table_sha256": hashlib.sha256(table_path.read_bytes()).hexdigest(),
        "status": "вычислено",
        "interval_certificate": False,
        "zero_search_performed": False,
        "large_matrix_recomputation_performed": False,
        "phase_scope": "High precision evaluation conditional on the printed decimal t1; not a certified enclosure of the first zero.",
        "mpmath_version": mp.__version__,
        "constant_precision_runs": constant_runs,
        "numeric_values": numeric,
        "exact_rational_counterexample": counterexample,
    }
    output = AUDIT / "UNIFORM_GRID_NUMERIC_CHECKS.json"
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "source_sha256_matches": True,
        "B11": numeric["B11_evaluated"],
        "constant_routes_agree_at_50_80_100_dps": True,
        "phase": numeric["phase_2_t1_log2"],
        "first_pair_share": numeric["first_pair_share_using_corrected_B11"],
        "exact_counterexample_verified": True,
        "output": str(output),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

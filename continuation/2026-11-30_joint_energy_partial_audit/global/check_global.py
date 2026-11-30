#!/usr/bin/env python3
"""Reproduce the exact finite A/B/C controls in GLOBAL_REVIEW_RU.md.

Standard library only. No floating arithmetic or numerical logarithms.
The auxiliary rational h and p arrays test algebraic identities, not TARGET.
"""
from __future__ import annotations

from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import hashlib
import json

ROOT = Path(__file__).resolve().parent
T0_VALUES = (F(1, 3), F(10), F(31, 3))
H_VALUES = (F(1, 2), F(2, 3), F(3, 4))
K_VALUES = (1, 2, 3, 5)


def require(condition: bool, label: str) -> None:
    if not condition:
        raise AssertionError(label)


def rational(value: F) -> dict[str, str]:
    return {"numerator": str(value.numerator),
            "denominator": str(value.denominator)}


def check_a() -> tuple[int, dict]:
    count = 0
    example = None
    for t0 in T0_VALUES:
        for h in H_VALUES:
            for n_end in range(1, 81):
                tn = t0 + n_end * h
                numerator = sum(
                    (t0 + (n + 1) * h for n in range(n_end)), F()
                )
                lhs = numerator / tn**2
                upper = 1 / (2 * h) + 1 / (2 * tn)
                correction = t0 * (t0 + h) / (2 * h * tn**2)
                rhs = upper - correction
                require(lhs == rhs, "A1: exact accumulation identity")
                require(correction > 0, "A1: initial correction sign")
                require(lhs <= upper, "A1: constant upper budget")
                count += 1
                if (t0, h, n_end) == (F(10), F(2, 3), 80):
                    example = {
                        "T0": rational(t0), "h": rational(h), "N": n_end,
                        "TN": rational(tn), "lhs": rational(lhs),
                        "upper": rational(upper),
                        "subtracted_correction": rational(correction),
                    }
    require(example is not None, "A1: selected certificate exists")
    return count, example


def check_b() -> tuple[int, dict]:
    p = [
        F((-1)**m * (m*m + 3*m), m + 1) + F(7*m + 2, 5)
        for m in range(43)
    ]
    count = 0
    example = None
    for n_end in range(2, 41):
        for start in range(n_end - 1):
            lhs = sum(
                (
                    F(n_end - 1 - m) * (p[m + 2] - 2*p[m + 1] + p[m])
                    for m in range(start, n_end - 1)
                ), F()
            )
            rhs = (
                p[n_end] - p[start]
                - (n_end - start) * (p[start + 1] - p[start])
            )
            require(lhs == rhs, "B2: weighted second-difference tail")
            count += 1
            if (start, n_end) == (7, 40):
                example = {
                    "M": start, "N": n_end, "lhs": rational(lhs),
                    "rhs": rational(rhs),
                    "pN_minus_pM": rational(p[n_end] - p[start]),
                    "initial_first_difference": rational(
                        p[start + 1] - p[start]
                    ),
                    "initial_difference_multiplier": n_end - start,
                }
    require(example is not None, "B2: selected certificate exists")
    return count, example


def check_c() -> tuple[int, int, list[dict]]:
    pair_count = 0
    boundary_count = 0
    examples = []
    for k in K_VALUES:
        for n_end in range(2, 101):
            b = isqrt((n_end - 1) // k) + 1
            require(k*b*b >= n_end, "C: upper root boundary")
            require(k*(b - 1)**2 < n_end, "C: lower root boundary")
            boundary_count += 1
            block_pairs = 0
            for n in range(b, n_end - 1):
                for m in range(n + 1, n_end - 1):
                    require(m < k*(n + 1)**2, "C: pair stays in near sector")
                    block_pairs += 1
                    pair_count += 1
            block_size = max(0, n_end - 1 - b)
            require(
                block_pairs == block_size * (block_size - 1) // 2,
                "C: complete triangular block cardinality",
            )
            if n_end == 100:
                examples.append({
                    "K": k, "N": n_end, "block_start": b,
                    "block_end": n_end - 2, "block_size": block_size,
                    "pair_count": block_pairs,
                })
    return pair_count, boundary_count, examples


def main() -> None:
    expectations = ROOT / "GLOBAL_EXPECTATIONS.md"
    require(expectations.is_file(), "pre-run expectations file is required")
    a_count, a_example = check_a()
    b_count, b_example = check_b()
    c_count, c_boundaries, c_examples = check_c()
    counts = {
        "A1_exact_identity": a_count,
        "B2_weighted_tail": b_count,
        "C_large_inner_block_pairs": c_count,
    }
    result = {
        "status": "PASSED_FINITE_CONTROLS",
        "script_sha256": hashlib.sha256(
            Path(__file__).read_bytes()
        ).hexdigest(),
        "expectations_sha256": hashlib.sha256(
            expectations.read_bytes()
        ).hexdigest(),
        "exact_counts": counts,
        "additional_exact_counts": {
            "C_root_boundary_and_block_cardinality_cases": c_boundaries,
        },
        "arithmetic": "Python integers and fractions.Fraction only",
        "parameters": {
            "A_T0": [rational(x) for x in T0_VALUES],
            "A_h": [rational(x) for x in H_VALUES],
            "A_N_inclusive": [1, 80],
            "B_N_inclusive": [2, 40],
            "B_M_range": "0 <= M <= N-2",
            "B_p_definition": "(-1)^m*(m^2+3m)/(m+1)+(7m+2)/5",
            "B_p_m_inclusive": [0, 42],
            "C_K": list(K_VALUES), "C_N_inclusive": [2, 100],
        },
        "selected_exact_certificates": {
            "A1": a_example, "B2": b_example, "C": c_examples,
        },
        "floating_arithmetic_used": False,
        "all_D_analytical_theorems_machine_verified": False,
        "infinite_bounded_subsequence_proved": False,
        "new_lean_theorems_verified": False,
        "original_arithmetic_coefficients_tested": False,
        "original_user_archive_executed": False,
        "original_user_archive_verified": False,
        "scope": (
            "Exact finite algebraic and combinatorial checks of accumulation, "
            "weighted telescoping, and retained index-block geometry. "
            "No arithmetic correlation estimate or TARGET proof."
        ),
    }
    (ROOT / "global_checks.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({
        "status": result["status"], "exact_counts": counts,
        "additional_exact_counts": result["additional_exact_counts"],
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()

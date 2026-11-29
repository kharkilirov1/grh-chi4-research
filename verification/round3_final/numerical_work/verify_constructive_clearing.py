"""Exact optimal clearing for the first N cells of E_step G_(2/3).

No zeros or GRH input.  This proves/tests the finite lattice interface only.
"""
from fractions import Fraction
from functools import reduce
from math import gcd, lcm, log
from pathlib import Path
import json
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form


def cell(m):
    if m % 6 == 1:
        return Fraction(m, 2*m+1)
    if m % 6 == 4:
        return Fraction(m+1, 2*m+1)
    return Fraction(int(m % 6 in (2, 3)))


def clearing(n):
    c = [cell(m) for m in range(1, n+1)]
    den = [v.denominator for v in c]
    q = lcm(*den)
    p = sp.Matrix([int(q*v) for v in c])
    # q Z^n + Z p = H Z^n; dual of (1/q)H Z^n is q H^{-T} Z^n.
    h = hermite_normal_form((q*sp.eye(n)).row_join(p))
    dual_columns = q*h.inv().T
    assert all(v.q == 1 for v in dual_columns)
    dual_columns = sp.Matrix(n, n, [int(v) for v in dual_columns])
    # A reduced row-Hermite basis of the dual lattice.
    lam = hermite_normal_form(dual_columns).T
    cvec = sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in c])
    cleaned = lam*cvec
    assert all(v.q == 1 for v in cleaned)
    assert abs(lam.det()) == q
    assert all(den[i] % int(lam[i,i]) == 0 for i in range(n))
    assert all(0 <= lam[i,j] < lam[j,j] for i in range(n) for j in range(i))
    maxentry = max(abs(int(v)) for v in lam)
    assert maxentry <= max(den) <= 2*n+1
    weights = [sp.Rational(1, m*(m+1)) for m in range(1, n+1)]
    weighted_frob2 = sum(weights[i]/weights[j]*lam[i,j]**2
                         for i in range(n) for j in range(n))
    assert weighted_frob2 <= sum(v*v for v in lam)
    inv = lam.inv()
    inv_frob2 = sum(v*v for v in inv)
    un = 2*((n-1)//3)+1
    q_formula = 3*lcm(*range(1, un+1, 2))
    assert q == q_formula
    result = {
        "N": n, "D_N": str(q), "det_Lambda": str(lam.det()),
        "max_absolute_entry": maxentry,
        "norm2_upper_from_frobenius": str(sp.sqrt(sum(v*v for v in lam))),
        "general_norm2_upper": n*(2*n+1),
        "weighted_frobenius_squared": str(weighted_frob2),
        "inverse_frobenius_diagnostic": float(sp.sqrt(inv_frob2)),
        "log_determinant": log(q), "log_determinant_per_cell": log(q)/n,
        "scalar_clearing_log_determinant": n*log(q),
        "whole_refined_grid_minimal_determinant": str(sp.prod(den)),
        "whole_refined_grid_log_determinant": sum(log(v) for v in den),
        "whole_refined_grid_corrector_norm": max(den),
        "all_assertions_passed": True,
    }
    if n <= 9:
        result["cell_vector"] = [str(v) for v in c]
        result["Lambda"] = [[int(lam[i,j]) for j in range(n)] for i in range(n)]
        result["cleaned_vector"] = [int(v) for v in cleaned]
    return result


if __name__ == "__main__":
    results = {"arithmetic": "exact SymPy rational and integer",
               "scope": "finite prefix of one actual projected chi4 generator",
               "cases": [clearing(n) for n in (3, 6, 9, 18, 36, 60)]}
    target = Path(__file__).with_name("constructive_clearing_results.json")
    target.write_text(json.dumps(results, indent=2)+"\n")
    for case in results["cases"]:
        print({k:case[k] for k in ("N", "D_N", "max_absolute_entry", "log_determinant_per_cell")})

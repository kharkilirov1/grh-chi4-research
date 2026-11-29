"""Small kernel checks and diagonal-only sums; never builds a full Gram matrix.

Stored J/Q values are floating diagnostics. Only the fresh diagonal sums and
individual kernel evaluations use Arb; subtracting a diagonal from stored J
does not certify the resulting off-diagonal value.
"""
from pathlib import Path
from functools import lru_cache
import csv
import hashlib
import json
import math

import mpmath as mp
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCE_CSV = HERE.parent / "2026-11-29_multiview_audit" / "witness_norms_10000.csv"
EXPECTED_NOTE = HERE / "K_DIAGONAL_EXPECTATIONS.md"
SELECTED = (10, 30, 100, 300, 1000, 3000, 10000)
ctx.prec = 224
mp.mp.dps = 60
PI = arb.pi()


def interval(x):
    return {"arb": str(x), "lower_rational": str(x.lower().fmpq()),
            "upper_rational": str(x.upper().fmpq())}


def chi4(n):
    return (0, 1, 0, -1)[n % 4]


def middle_s4(p, q):
    r = p % (4*q)
    return arb(1)/2 if r in (q, 3*q) else arb(int(q < r < 3*q))


@lru_cache(maxsize=None)
def cot_part(p, q):
    return sum((chi4(j)*middle_s4(p*j, q)*(PI*j/(4*q)).cot()
                for j in range(1, 2*q, 2)), arb(0))


def kernel_cot(m, n):
    g = math.gcd(m, n)
    a, b = m//g, n//g
    return PI*(cot_part(a, b)+cot_part(b, a))/(4*g*a*b)


def kernel_digamma(m, n):
    g = math.gcd(m, n)
    a, b = m//g, n//g
    T = 4*a*b
    return sum((((arb(j+1)/T).digamma()-(arb(j)/T).digamma())
                for j in range(1, T)
                if (j//a) % 4 in (1, 2) and (j//b) % 4 in (1, 2)), arb(0))/(g*T)


def main():
    with SOURCE_CSV.open() as f:
        imported = {int(r["D"]): r for r in csv.DictReader(f) if int(r["D"]) in SELECTED}
    assert set(imported) == set(SELECTED)

    limit = max(SELECTED)
    squarefree = [True]*(limit+1)
    squarefree[0] = False
    for r in range(2, math.isqrt(limit)+1):
        for n in range(r*r, limit+1, r*r):
            squarefree[n] = False
    ns = [n for n in range(1, limit+1, 2) if squarefree[n]]
    logs = {n: arb(n).log() for n in ns}

    constant = (mp.euler+mp.log(2)/3-2*mp.diff(mp.zeta, 2)/mp.zeta(2))/mp.pi
    rows = []
    for D in SELECTED:
        L = arb(D).log()
        diagonal = PI/4*sum(((1-logs[n]/L)**2/n for n in ns if n < D), arb(0))
        leading = L/(3*PI)
        assert diagonal > leading
        row = imported[D]
        J = mp.mpf(row["J"])
        A = mp.mpf(row["A"])
        Q = mp.mpf(row["Q"])
        assert abs(Q-(1-2*A+J)) < mp.mpf("1e-15")
        diag_mid = (mp.mpf(str(diagonal.lower().fmpq()))+
                    mp.mpf(str(diagonal.upper().fmpq())))/2
        rows.append({"D": D, "diagonal_arb": interval(diagonal),
                     "diagonal_approx": float(diag_mid), "leading_log_over_3pi": float(mp.log(D)/(3*mp.pi)),
                     "constant_predicted": mp.nstr(constant, 30),
                     "diagonal_minus_leading": float(diag_mid-mp.log(D)/(3*mp.pi)),
                     "diagonal_minus_leading_and_constant": float(diag_mid-mp.log(D)/(3*mp.pi)-constant),
                     "stored_J": row["J"], "stored_Q": row["Q"],
                     "signed_ordered_offdiagonal_diagnostic": float(J-diag_mid)})

    tiny_kernel_checks = []
    for m, n in ((1, 1), (1, 2), (2, 3), (3, 5), (6, 10), (5, 7), (5, 5)):
        direct = kernel_digamma(m, n)
        cot = kernel_cot(m, n)
        assert direct.overlaps(cot)
        if m == n:
            assert direct.overlaps(PI/(4*m))
        tiny_kernel_checks.append({"m": m, "n": n,
                                   "digamma": interval(direct),
                                   "cotangent": interval(cot),
                                   "intervals_overlap": True})

    report = {"scope": "Diagonal-only Arb sums and seven individual kernel checks; no full Gram matrix recomputed. Off-diagonals inherit uncertified stored J.",
              "expected_formulas_note_sha256": hashlib.sha256(EXPECTED_NOTE.read_bytes()).hexdigest(),
              "source_csv_sha256": hashlib.sha256(SOURCE_CSV.read_bytes()).hexdigest(),
              "bits": ctx.prec, "rows": rows, "individual_kernel_checks": tiny_kernel_checks}
    (HERE / "kernel_diagonal_checks.json").write_text(json.dumps(report, indent=2)+"\n")
    print("constant =", mp.nstr(constant, 24))
    print("D,diagonal,stored_J,ordered_offdiag,stored_Q,diagonal_minus_leading")
    for r in rows:
        print(f"{r['D']},{r['diagonal_approx']:.12f},{float(r['stored_J']):.12f},"
              f"{r['signed_ordered_offdiagonal_diagnostic']:.12f},{float(r['stored_Q']):.12f},"
              f"{r['diagonal_minus_leading']:.12f}")
    print("All seven individual kernel comparisons overlap.")


if __name__ == "__main__":
    main()

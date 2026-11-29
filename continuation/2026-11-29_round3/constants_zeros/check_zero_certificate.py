#!/usr/bin/env python3
"""Re-evaluate the stored contour and root brackets without the search routine.

This is an independent certificate-consistency pass using the same Arb backend,
not a claim of an independently implemented special-function library.
"""
from pathlib import Path
import argparse
import hashlib
import json
import time
from flint import arb, acb, ctx, dirichlet_char, fmpq

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--height", type=int, default=300)
    ap.add_argument("--bits", type=int, default=160)
    args = ap.parse_args()
    ctx.prec = args.bits
    start = time.monotonic()
    root = HERE / ("zeros_T" + str(args.height))
    contour = json.loads((root / "contour_certificate.json").read_text())
    zeros = json.loads((root / "zero_intervals.json").read_text())
    receipt = json.loads((root / "receipt.json").read_text())
    for name, h in receipt["files_sha256"].items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == h
    c3, c4, c12 = dirichlet_char(3, 2), dirichlet_char(4, 3), dirichlet_char(12, 11)
    for n in range(12):
        assert c12(n) == c4(n) * c3(n)

    def beta(z):
        if z.real < 0:
            return ((acb(1) / 2 - z) * (arb(4) / arb.pi()).log()
                    + (1 - z / 2).lgamma() - ((z + 1) / 2).lgamma()).exp() * c4.l(1 - z)
        return c4.l(z)

    def zpoint(a):
        return acb(arb(a[0]), arb(a[1]))

    previous = (fmpq(3, 2), fmpq(0))
    T = fmpq(args.height)
    total = arb(0)
    right_total, top_total = arb(0), arb(0)
    minimum_modulus = None
    actual_segments = 0

    def verify_segment(a, b, depth=0):
        nonlocal minimum_modulus, actual_segments
        if depth > 20:
            raise AssertionError("Independent contour refinement exhausted")
        zbox = acb(arb((a[0] + b[0]) / 2, abs(a[0] - b[0]) / 2),
                   arb((a[1] + b[1]) / 2, abs(a[1] - b[1]) / 2))
        W = beta(zbox)
        if W.is_finite() and W.abs_lower() > 0:
            ratio = beta(zpoint(b)) / beta(zpoint(a))
            if ratio.real > 0:
                bound = W.abs_lower().fmpq()
                minimum_modulus = bound if minimum_modulus is None else min(minimum_modulus, bound)
                actual_segments += 1
                return ratio.arg()
        # Arb's algorithm selection may change with precision; interval widths
        # need not decrease monotonically. Subdivision proves this segment anew.
        m = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        return verify_segment(a, m, depth + 1) + verify_segment(m, b, depth + 1)

    for row in contour["segments"]:
        a, b = tuple(map(fmpq, row["a"])), tuple(map(fmpq, row["b"]))
        assert a == previous and a != b
        if a[0] == b[0] == fmpq(3, 2):
            assert 0 <= a[1] < b[1] <= T
        elif a[1] == b[1] == T:
            assert fmpq(-1, 2) <= b[0] < a[0] <= fmpq(3, 2)
        elif a[0] == b[0] == fmpq(-1, 2):
            assert 0 <= b[1] < a[1] <= T
        else:
            raise AssertionError("Segment leaves the three oriented rectangle sides")
        increment = verify_segment(a, b)
        total += increment
        if a[0] == b[0] == fmpq(3, 2):
            right_total += increment
        elif a[1] == b[1] == T:
            top_total += increment
        previous = b
    mirrored = contour.get("mirrored_left_via_functional_equation", False)
    z = acb(arb(-1) / 2, arb(T))
    E_top = ((acb(1) / 2 - z) * (arb(4) / arb.pi()).log()
             + (1 - z / 2).lgamma() - ((z + 1) / 2).lgamma())
    shortcut_winding = (2 * right_total + top_total - E_top.imag) / (2 * arb.pi())
    if mirrored:
        assert previous == (fmpq(-1, 2), T)
        winding = shortcut_winding
    else:
        assert previous == (fmpq(-1, 2), fmpq(0))
        winding = total / (2 * arb.pi())
    N = winding.unique_fmpz()
    assert N is not None and int(N) == len(zeros) == receipt["positive_zero_count"]
    assert shortcut_winding.unique_fmpz() == N
    previous_t = fmpq(0)
    S = arb(0)
    for row in zeros:
        a, b = map(fmpq, row["bracket"])
        assert previous_t < a < b < T
        Za, Zb = c4.hardy_z(arb(a)), c4.hardy_z(arb(b))
        assert Za.imag.contains(0) and Zb.imag.contains(0)
        assert ((Za.real > 0 and Zb.real < 0) or (Za.real < 0 and Zb.real > 0))
        t = arb((a + b) / 2, (b - a) / 2)
        S += 2 * c12.l(acb(arb(1) / 2, t)).real / (arb(1) / 4 + t * t)
        previous_t = b
    stored = receipt["finite_sum_B1H"]
    lo, hi = fmpq(stored["lower_rational"]), fmpq(stored["upper_rational"])
    assert S.overlaps(arb((lo + hi) / 2, (hi - lo) / 2))
    output = {"status": "PASSED", "grh_proved": False, "height": args.height,
        "bits": args.bits, "contour_segments": len(contour["segments"]),
        "independent_contour_segments_after_refinement": actual_segments,
        "mirrored_left_via_functional_equation": mirrored,
        "positive_zero_count": int(N), "winding": str(winding),
        "functional_equation_shortcut_winding": str(shortcut_winding),
        "direct_and_shortcut_crosscheck_applicable": not mirrored,
        "direct_and_shortcut_count_agree": True if not mirrored else None,
        "minimum_image_modulus_lower_rational": str(minimum_modulus),
        "finite_B1H_recomputed": str(S),
        "scope": "Stored segments tile the certified oriented rectangle sides; each image excludes zero; the left side, if omitted, is transferred by the functional equation with analytic log-Gamma; winding gives count; all stored disjoint rational brackets have opposite Hardy-Z signs. Same Arb backend, separate verification code.",
        "analytic_bottom_edge_premise": "beta(s)>0 for real -1<s<infinity, proved in the accompanying report by paired series and the functional equation.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "elapsed_seconds": time.monotonic() - start}
    (root / "independent_check.json").write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

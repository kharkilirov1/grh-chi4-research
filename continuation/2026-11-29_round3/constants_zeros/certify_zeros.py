#!/usr/bin/env python3
"""Rigorous local enumeration of beta zeros by an Acb contour winding number.

Every contour subsegment is mapped into a convex Acb rectangle excluding zero.
The principal endpoint argument increments therefore give the genuine continuous
change of argument. Hardy-Z sign changes are then compared to this total count.
The code does not use global GRH, a known zero list, or principal arg at one point.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import time

import flint
from flint import arb, acb, ctx, dirichlet_char, fmpq

HERE = Path(__file__).resolve().parent


def qstr(q):
    return str(q)


def ball(a, b):
    return arb((a + b) / 2, abs(b - a) / 2)


def exact_complex(z):
    return acb(arb(z[0]), arb(z[1]))


def box(a, b):
    return acb(ball(a[0], b[0]), ball(a[1], b[1]))


def real_interval(x):
    return {"lower_rational": str(x.lower().fmpq()),
            "upper_rational": str(x.upper().fmpq()), "arb": str(x)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--height", type=int, default=300)
    ap.add_argument("--bits", type=int, default=128)
    ap.add_argument("--grid-denominator", type=int, default=8)
    ap.add_argument("--root-bits", type=int, default=80)
    args = ap.parse_args()
    ctx.prec = args.bits
    c4, c12 = dirichlet_char(4, 3), dirichlet_char(12, 11)
    assert c4.is_primitive() and c4.conductor() == 4 and c4.parity() == 1
    assert c12.is_primitive() and c12.conductor() == 12 and c12.parity() == 0
    T = fmpq(args.height)
    run = HERE / ("zeros_T" + str(args.height))
    run.mkdir(exist_ok=True)
    start = time.monotonic()
    point_cache, segment_rows = {}, []
    evaluations = {"points": 0, "boxes": 0, "hardy": 0}

    def beta(s):
        # The functional equation evaluates the left edge through Re(s)>1,
        # avoiding severe interval cancellation of Hurwitz-zeta terms there.
        if s.real < 0:
            exponent = ((acb(1) / 2 - s) * (arb(4) / arb.pi()).log()
                        + (1 - s / 2).lgamma() - ((s + 1) / 2).lgamma())
            return exponent.exp() * c4.l(1 - s)
        return c4.l(s)

    def at(z):
        key = (str(z[0]), str(z[1]))
        if key not in point_cache:
            point_cache[key] = beta(exact_complex(z))
            evaluations["points"] += 1
        return point_cache[key]

    def segment(a, b, depth=0):
        if depth > 40:
            raise RuntimeError("Contour subdivision limit reached")
        # Very broad high-imaginary-input balls can trigger costly generic
        # Hurwitz evaluation before an enclosure is returned. Subdivide first;
        # this changes no mathematical criterion and bounds resource use.
        if abs(a[0] - b[0]) > fmpq(1, 32) or abs(a[1] - b[1]) > fmpq(1, 2):
            m = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
            return segment(a, m, depth + 1) + segment(m, b, depth + 1)
        W = beta(box(a, b))
        evaluations["boxes"] += 1
        if W.is_finite() and W.abs_lower() > 0:
            ratio = at(b) / at(a)
            if ratio.real > 0:
                increment = ratio.arg()
                segment_rows.append({
                    "a": [str(a[0]), str(a[1])], "b": [str(b[0]), str(b[1])],
                    "image_abs_lower": str(W.abs_lower().fmpq()),
                    "endpoint_ratio_real_lower": str(ratio.real.lower().fmpq()),
                    "argument_increment": real_interval(increment),
                })
                return increment
        m = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        return segment(a, m, depth + 1) + segment(m, b, depth + 1)

    vertices = [(fmpq(-1, 2), fmpq(0)), (fmpq(3, 2), fmpq(0)),
                (fmpq(3, 2), T), (fmpq(-1, 2), T), (fmpq(-1, 2), fmpq(0))]
    angular_parts = []
    # The bottom side is strictly positive real, hence contributes zero.
    # For s>0 this follows from the paired alternating beta series. For
    # -1<s<=0 it follows from Lambda(s)=Lambda(1-s) and positive gamma factors.
    # Avoid evaluating a generic Hurwitz-zeta ball straddling the removable
    # singularity at s=1: generic Acb L evaluation does not cancel that pole.
    for j in range(1, 3):
        angular_parts.append(segment(vertices[j], vertices[j + 1]))
        print("contour edge", j + 1, "segments", len(segment_rows), "seconds", time.monotonic() - start, flush=True)
    # beta(s)=exp(E(s))*beta(1-s). On the left edge (traversed downwards),
    # beta(1-s) is the conjugate of the right-edge curve in reverse order.
    # E is an analytic logarithm here and is real at the bottom endpoint.
    # Hence left argument change = right change - Im(E(-1/2+iT)).
    left_top = acb(arb(-1) / 2, arb(T))
    E_top = ((acb(1) / 2 - left_top) * (arb(4) / arb.pi()).log()
             + (1 - left_top / 2).lgamma() - ((left_top + 1) / 2).lgamma())
    winding = (2 * angular_parts[0] + angular_parts[1] - E_top.imag) / (2 * arb.pi())
    count = winding.unique_fmpz()
    if count is None or count < 0:
        raise RuntimeError("Winding enclosure does not isolate a nonnegative integer: " + str(winding))
    count = int(count)
    contour_path = run / "contour_certificate.json"
    contour_path.write_text(json.dumps({"height": args.height, "winding": real_interval(winding),
        "mirrored_left_via_functional_equation": True,
        "right_argument_change": real_interval(angular_parts[0]),
        "top_argument_change": real_interval(angular_parts[1]),
        "left_top_gamma_log_imag": real_interval(E_top.imag),
        "count_positive_zeros_including_multiplicity": count, "segments": segment_rows}, indent=2) + "\n", encoding="utf-8")
    print("contour count", count, "winding", winding, flush=True)

    def sign(t):
        z = c4.hardy_z(arb(t))
        evaluations["hardy"] += 1
        if not z.imag.contains(0):
            raise RuntimeError("Hardy Z reality check failed")
        if z.real > 0:
            return 1
        if z.real < 0:
            return -1
        raise RuntimeError("Indeterminate Hardy Z sign at rational sample " + str(t))

    grid = args.grid_denominator
    while True:
        brackets = []
        a, sa = fmpq(0), sign(fmpq(0))
        for n in range(1, args.height * grid + 1):
            b = fmpq(n, grid)
            sb = sign(b)
            if sa != sb:
                brackets.append([a, b, sa, sb])
            a, sa = b, sb
        print("grid denominator", grid, "sign changes", len(brackets), flush=True)
        if len(brackets) == count:
            break
        if len(brackets) > count or grid >= 1024:
            raise RuntimeError("Sign-change count fails to match argument principle")
        grid *= 2

    roots, S11, S1H, SHH = [], arb(0), arb(0), arb(0)
    target_width = fmpq(1, 2 ** args.root_bits)
    for j, (a, b, sa, sb) in enumerate(brackets, 1):
        original_a, original_b = a, b
        while b - a > target_width:
            m = (a + b) / 2
            sm = sign(m)
            if sm == sa:
                a, sa = m, sm
            else:
                b, sb = m, sm
        t = ball(a, b)
        L = c12.l(acb(arb(1) / 2, t))
        weight = 1 / (arb(1) / 4 + t * t)
        S11 += 2 * weight
        S1H += 2 * L.real * weight
        SHH += 2 * (L.real ** 2 + L.imag ** 2) * weight
        roots.append({"number": j, "initial_bracket": [str(original_a), str(original_b)],
            "bracket": [str(a), str(b)], "left_sign": sa, "right_sign": sb,
            "multiplicity": 1, "zero_is_on_critical_line": True,
            "t": real_interval(t), "L12_real": real_interval(L.real), "L12_imag": real_interval(L.imag)})
        if j % 25 == 0:
            print("refined", j, "of", count, "seconds", time.monotonic() - start, flush=True)
    zeros_path = run / "zero_intervals.json"
    zeros_path.write_text(json.dumps(roots, indent=2) + "\n", encoding="utf-8")
    receipt = {
        "status": "PASSED", "assertion_status": "вычислено — строгая конечная интервальная проверка",
        "grh_proved": False, "global_GRH_assumed": False,
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "python_flint": flint.__version__, "bits": args.bits,
        "height": args.height, "positive_zero_count": count, "both_signs_zero_count": 2 * count,
        "all_zeros_in_height_range_simple_and_critical": True,
        "enumeration_method": "Argument principle on [-1/2,3/2] x [0,T]; bottom edge is strictly positive real analytically; right and top edges use convex nonzero image rectangles and certified argument increments; left edge is transferred by the functional equation to the conjugate right edge plus the exact analytic log-Gamma increment. Equality with disjoint Hardy-Z sign changes proves completeness and simplicity.",
        "no_real_nontrivial_zeros_reason": "For real s>0, beta(s)=sum_{n>=0}[(4n+1)^(-s)-(4n+3)^(-s)]>0.",
        "winding": real_interval(winding), "grid_denominator": grid,
        "root_bracket_width_max": str(target_width),
        "finite_sum_B11_abs": real_interval(S11), "finite_sum_B1H": real_interval(S1H),
        "finite_sum_BHH": real_interval(SHH),
        "infinite_tail_included": False,
        "files_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in [contour_path, zeros_path]},
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "evaluation_counts": evaluations, "elapsed_seconds": time.monotonic() - start,
    }
    (run / "receipt.json").write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("PASSED", count, "positive zeros; finite B1H", S1H, "seconds", time.monotonic() - start, flush=True)


if __name__ == "__main__":
    main()

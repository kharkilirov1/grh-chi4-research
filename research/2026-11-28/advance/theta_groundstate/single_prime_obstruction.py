"""Rigorous scalar certificate for the single-p=3 arch-only obstruction.

Run from the workspace root:
  PYTHONPATH=advance_2026_11_28/deps python \
    advance_2026_11_28/theta_groundstate/single_prime_obstruction.py

The analytic reductions, which must also be checked, are in
GROUND_STATE_IDENTITY.md, section 5. No quadrature is used here. All
transcendental evaluations use Arb ball arithmetic via python-flint.

This certifies E_3(h)-A(h)>0.15 for h=K'/K, in the exact normalization
specified in that document. It does not certify a negative Weil form:
the omitted positive prime energies restore Q(K')=0 exactly.
"""

from flint import arb, ctx


def certificate(bits=180):
    ctx.prec = bits
    pi = arb.pi()
    alpha = pi / 4
    five = arb(5)
    seven = arb(7)
    eight = arb(8)
    d = arb(1) / 5

    # Product and score estimates on |u+log(5)/2| <= 1/5.
    xmin = five * (-2 * d).exp()
    q = (-2 * pi * xmin).exp()
    product_lower = 1 - q / (1 - q)
    score_correction_upper = 12 * pi * xmin * q / (1 - q) ** 3
    score_difference_lower = 2 * alpha * (2 * five) - 3 - 2 * score_correction_upper
    weighted_e5_lower = (
        five.log() / five.sqrt()
        * (2 * d)
        * 4 * five ** (arb(3) / 2)
        * (-2 * alpha * five * (2 * d).cosh()).exp()
        * product_lower ** 6
        * score_difference_lower ** 2
    )

    # Inner-center contribution, summed over ALL integers n>=7.
    kappa = pi / 4 - arb(1) / 7
    constant = 2 * pi ** (arb(5) / 2) / kappa.sqrt()
    b7 = constant * seven ** (arb(5) / 2) * seven.log() * (-pi * seven / 2).exp()
    ratio = (eight / seven) ** (arb(5) / 2) * (eight.log() / seven.log()) * (-pi / 2).exp()
    inside_tail_upper = b7 / (1 - ratio)

    # Outer-center contribution, also over all integers n>=7.
    B7 = alpha * (seven ** 2 + 1)
    outer7 = (
        16 * alpha ** 2 * seven * seven.log() * (seven ** 2 + 1) ** 2
        * (-B7).exp() / (B7 - arb(5) / 2)
    )
    outer_ratio = (eight / seven) ** 5 * (eight.log() / seven.log()) * (-15 * alpha).exp()
    outside_tail_upper = outer7 / (1 - outer_ratio)
    margin = weighted_e5_lower - inside_tail_upper - outside_tail_upper

    # Strict ball comparisons fail closed if precision is insufficient.
    guards = {
        "xmin_gt_one": xmin > 1,
        "positive_product_lower": product_lower > 0,
        "positive_score_lower": score_difference_lower > 0,
        "positive_kappa": kappa > 0,
        "inside_ratio_between_zero_and_one": ratio > 0 and ratio < 1,
        "outside_ratio_between_zero_and_one": outer_ratio > 0 and outer_ratio < 1,
        "positive_outer_denominator": B7 - arb(5) / 2 > 0,
        "margin_gt_015": margin > arb(15) / 100,
    }
    for key, value in {
        "bits": bits,
        "xmin": xmin,
        "weighted_E5_lower": weighted_e5_lower,
        "inside_ratio": ratio,
        "all_integer_inside_tail_upper": inside_tail_upper,
        "outside_ratio": outer_ratio,
        "all_integer_outside_tail_upper": outside_tail_upper,
        "E3_minus_arch_lower": margin,
    }.items():
        print(key, value.str(22) if isinstance(value, arb) else value)
    for key, value in guards.items():
        print(key, value)
    if not all(guards.values()):
        raise RuntimeError("UNDECIDED: scalar certificate failed")
    print("PASS: E3(K'/K) - A(K'/K) > 0.15")


if __name__ == "__main__":
    certificate()

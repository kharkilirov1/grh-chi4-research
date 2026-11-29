#!/usr/bin/env python3
"""Exact rational checks supporting the separately proved boundary estimate."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import hashlib
import json

BASE = Path(__file__).resolve().parent


def lower_exp(x, degree):
    return sum((x**k/F(factorial(k)) for k in range(degree+1)), F(0))


def upper_exp(x, last_exact_degree):
    first_tail = x**(last_exact_degree+1)/F(factorial(last_exact_degree+1))
    ratio_bound = x/F(last_exact_degree+2)
    assert 0 < ratio_bound < 1
    return lower_exp(x, last_exact_degree)+first_tail/(1-ratio_bound)


records = []


def record(name, left, relation, right, interpretation):
    if relation == "<":
        passed = left < right
    elif relation == ">":
        passed = left > right
    elif relation == "=":
        passed = left == right
    else:
        raise ValueError(relation)
    assert passed, (name, left, relation, right)
    records.append({
        "name": name, "left_exact": str(left), "relation": relation,
        "right_exact": str(right), "passed": passed,
        "interpretation": interpretation
    })


record("exp2_upper_below_10", upper_exp(F(2), 7), "<", F(10),
       "The geometric bound for the positive Taylor tail proves log(10)>2.")
record("exp12_over_5_lower_above_10", lower_exp(F(12, 5), 5), ">", F(10),
       "This proves log(10)<12/5 and repairs the omitted delta endpoint input.")
record("exp9_over_8_lower_above_3", lower_exp(F(9, 8), 4), ">", F(3),
       "This proves log(3)<9/8.")
record("exp10_lower_above_20000", lower_exp(F(10), 14), ">", F(20000),
       "Positive Taylor terms suffice; no rounding of exp(10) is used.")

arctan_lower = sum((F((-1)**k, 2*k+1) for k in range(8)), F(0))
record("pi_lower_integral_polynomial_above_3", 4*arctan_lower, ">", F(3),
       "1/(1+x^2) exceeds its eight-term alternating polynomial on (0,1).")
quotient = [F(4), F(0), F(-4), F(0), F(5), F(-4), F(1)]
product = [F(0)]*9
for k, coefficient in enumerate(quotient):
    product[k] += coefficient
    product[k+2] += coefficient
product[0] -= 4
assert product == [F(0), F(0), F(0), F(0), F(1), F(-4), F(6), F(-4), F(1)]
quotient_integral = sum((coefficient/F(k+1) for k, coefficient in enumerate(quotient)), F(0))
record("pi_upper_integral_identity_rational_part", quotient_integral, "=", F(22, 7),
       "Integral x^4(1-x)^4/(1+x^2) dx on (0,1) is 22/7-pi and is positive.")
record("pi_squared_upper_below_10", F(22, 7)**2, "<", F(10),
       "The previous positive-integral identity proves pi<22/7.")

record("C_shift_majorant_below_5", F(4, 3)+F(32, 9), "<", F(5),
       "Uses pi>3 in 4/pi+32/pi^2.")
record("harmonic_prime_strict_upper_endpoint", 2+8*F(9, 8)/(3*3), "=", F(3),
       "The actual B0 is strictly smaller because log(3)<9/8 and pi>3.")
v_functional_upper = F(4, 3)*(3*(1+F(22, 7)**2/4)+F(512, 63))
record("V_boundary_functional_below_25", v_functional_upper, "<", F(25),
       "Majorizes (4/pi)[B0(1+pi^2/4)+512/(21pi)].")
record("V_functional_displayed_fraction", v_functional_upper, "=", F(228872, 9261),
       "Checks the fraction displayed in the supplied proof.")

record("delta10_squared_below_1_over_4096", F(12, 5)/10000, "<", F(1, 4096),
       "Uses log(10)<12/5; monotonicity then gives delta(T)<1/64 for T>=10.")
record("u10_squared_below_1_over_16", F(10)*F(12, 5)/(4*100), "<", F(1, 16),
       "Uses pi^2<10 and log(10)<12/5, so u(10)<1/4.")
v_squared_upper = F(24*100, 20000)+F(10, 4)*F(1, 20000)*F(2, 100)
record("v10_squared_below_one_quarter", v_squared_upper, "<", F(1, 4),
       "Uses 1<sqrt(log(10))<2 and exp(10)>20000.")
record("normalized_boundary_norm_below_16", 15+F(1, 4)+F(1, 2), "<", F(16),
       "Combines the three monotone component bounds.")
record("normalized_boundary_square_below_256", (15+F(1, 4)+F(1, 2))**2, "<", F(256),
       "This is arithmetic supporting the paper theorem, not a formal proof of all analytic steps.")

report = {
    "status": "PASSED_EXACT_RATIONAL_CONSTANTS",
    "scope": "Exact rational endpoint arithmetic for the separate analytic boundary-square proof.",
    "original_user_zip_verified": False,
    "full_joint_energy_bounded_subsequence_proved": False,
    "analytic_infinite_range_machine_verified": False,
    "expectations_sha256": hashlib.sha256((BASE/"EXPECTATIONS.md").read_bytes()).hexdigest(),
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "polynomial_identity_verified": True,
    "certificates": records
}
output = BASE/"boundary_constants.json"
output.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
print(json.dumps({"status": report["status"], "certificates": len(records),
                  "output": output.name}))

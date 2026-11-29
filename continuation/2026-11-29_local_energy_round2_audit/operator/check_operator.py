"""Independent finite controls for the local-energy round-2 operator audit.

Exact checks use rational coefficients of formal logarithms of primes.
High-precision checks are diagnostics, not outward-rounded certificates.
No large simultaneous-approximation frequency is constructed here.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import mpmath as mp


mp.mp.dps = 80
MAX_N = 162755  # Larger than exp(12).
SPF = list(range(MAX_N + 1))
SPF[0] = 0
SPF[1] = 1
for p in range(2, int(MAX_N ** 0.5) + 1):
    if SPF[p] == p:
        for n in range(p * p, MAX_N + 1, p):
            if SPF[n] == n:
                SPF[n] = p

MU = [0] * (MAX_N + 1)
MU[1] = 1
for n in range(2, MAX_N + 1):
    p = SPF[n]
    rest = n // p
    MU[n] = 0 if rest % p == 0 else -MU[rest]


def chi(n: int) -> int:
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def factors(n: int) -> dict[int, int]:
    answer: dict[int, int] = {}
    while n > 1:
        p = SPF[n]
        answer[p] = answer.get(p, 0) + 1
        n //= p
    return answer


def add(form: dict[int, Fraction], p: int, value: Fraction) -> None:
    value += form.get(p, Fraction())
    if value:
        form[p] = value
    else:
        form.pop(p, None)


def add_log(form: dict[int, Fraction], value: Fraction,
            multiplier: Fraction = Fraction(1)) -> None:
    for p, exponent in factors(value.numerator).items():
        add(form, p, multiplier * exponent)
    for p, exponent in factors(value.denominator).items():
        add(form, p, -multiplier * exponent)


def evaluate(form: dict[int, Fraction]) -> mp.mpf:
    return mp.fsum(mp.mpf(q.numerator) / q.denominator * mp.log(p)
                   for p, q in form.items())


def mprational(q: Fraction) -> mp.mpf:
    return mp.mpf(q.numerator) / q.denominator


def shown(x: mp.mpf) -> str:
    return mp.nstr(x, 68)


def prime_powers(cutoff: int):
    for p in range(3, cutoff + 1, 2):
        if SPF[p] == p:
            n, exponent = p, 1
            while n <= cutoff:
                yield n, p, exponent
                n *= p
                exponent += 1


def arithmetic_convolutions() -> dict:
    for n in range(1, 10001):
        fs = factors(n)
        left, right, left_twisted, right_twisted = {}, {}, {}, {}
        for p, exponent in fs.items():
            add(left, p, Fraction(MU[n] * exponent))
            add(left_twisted, p, Fraction(MU[n] * chi(n) * exponent))
            m = 1
            for _ in range(exponent):
                m *= p
                d = n // m
                add(right, p, Fraction(-MU[d]))
                add(right_twisted, p, Fraction(-MU[d] * chi(d) * chi(m)))
        assert left == right, (n, left, right)
        assert left_twisted == right_twisted, (n, left_twisted, right_twisted)
    return {"plain_cases": 10000, "twisted_cases": 10000,
            "method": "Exact integer coefficients of formal log(prime)"}


def u_prefix(cutoff: int) -> list[Fraction]:
    values = [Fraction()]
    for n in range(1, cutoff + 1):
        values.append(values[-1] + Fraction(MU[n] * chi(n), n))
    return values


def integral_u_form(x: Fraction, values: list[Fraction]) -> dict[int, Fraction]:
    n = x.numerator // x.denominator
    result: dict[int, Fraction] = {}
    for k in range(1, n):
        add_log(result, Fraction(k + 1, k), values[k])
    add_log(result, x / n, values[n])
    return result


def q_form(cutoff: int) -> dict[int, Fraction]:
    result: dict[int, Fraction] = {}
    for n, p, _ in prime_powers(cutoff):
        add(result, p, Fraction(chi(n), n))
    return result


def finite_delay_checks() -> dict:
    values = u_prefix(256)
    samples = [Fraction(n) for n in range(1, 257)]
    samples += [Fraction(2 * n + 1, 2) for n in range(1, 65)]
    for x in samples:
        cutoff = x.numerator // x.denominator
        left: dict[int, Fraction] = {}
        add_log(left, x, values[cutoff])
        # Direct delay sum: coefficients at each prime power times U(x/m).
        for m, p, _ in prime_powers(cutoff):
            delayed_cutoff = x.numerator // (x.denominator * m)
            add(left, p, Fraction(chi(m), m) * values[delayed_cutoff])
        right = integral_u_form(x, values)
        assert left == right, (str(x), left, right)
    for n in range(1, 257):
        from_lambda: dict[int, Fraction] = {}
        for m in range(2, n + 1):
            fs = factors(m)
            if len(fs) == 1:
                p = next(iter(fs))
                add(from_lambda, p, Fraction(chi(m), m))
        assert from_lambda == q_form(n)
    return {"integer_node_cases": 256, "half_integer_cases": 64,
            "P_one_equals_Q_cases": 256,
            "method": "Independent exact finite delay and log-cell integral"}


def scalar_checks() -> list[dict]:
    samples = [Fraction(n) for n in [1, 2, 3, 5, 10, 11, 30, 100, 400, 1000, 10000]]
    samples += [Fraction(2 * n + 1, 2) for n in [1, 2, 3, 5, 10, 30, 100]]
    values = u_prefix(10000)
    L = 4 / mp.pi
    stronger_F = L + 2 * L * L
    B0 = 2 + 2 * L * mp.log(3) / 3
    answer = []
    for x in samples:
        cutoff = x.numerator // x.denominator
        logx = mp.log(mprational(x))
        u = mprational(values[cutoff])
        q = evaluate(q_form(cutoff))
        integral = evaluate(integral_u_form(x, values))
        direct = mp.fsum(mp.mpf(MU[n] * chi(n)) / n * mp.log(mprational(x) / n)
                        for n in range(1, cutoff + 1))
        residual = abs(integral - direct)
        F = integral - L * logx
        forcing = F - L * q
        assert residual < mp.mpf('1e-65')
        assert 0 <= u <= 2 * L
        assert abs(q) < B0 < 3
        assert abs(F) <= stronger_F < 5
        assert abs(forcing) < 9
        answer.append({"x": str(x), "U": shown(u), "Q": shown(q),
                       "F": shown(F), "linked_forcing": shown(forcing),
                       "integral_vs_direct_residual": shown(residual)})
    return answer


def profile_check(T: int) -> dict:
    tm = mp.mpf(T)
    cutoff = int(mp.floor(mp.exp(tm)))
    jumps = sorted(prime_powers(cutoff))
    previous = mp.mpf(0)
    ao = mp.mpf(0)
    even = mp.mpf(0)
    plus_integral = mp.mpf(0)
    minus_integral = mp.mpf(0)
    mult_integral = mp.mpf(0)
    max_mertens_error = mp.mpf(0)
    max_negative_residual = mp.mpf(0)

    def cell(endpoint):
        nonlocal previous, plus_integral, minus_integral, mult_integral
        nonlocal max_mertens_error, max_negative_residual
        length = endpoint - previous
        assert length >= 0
        plus_integral += ao * ao * length
        start_value = previous - ao + 2 * even
        minus_integral += length * (start_value * start_value
                                    + start_value * length + length * length / 3)
        mult_integral += length * (previous * previous
                                   + previous * length + length * length / 3)
        for s in [previous, endpoint]:
            max_mertens_error = max(max_mertens_error, abs(ao - s))
            max_negative_residual = max(max_negative_residual,
                                        abs(s - ao + 2 * even))
        previous = endpoint

    for n, p, exponent in jumps:
        cell(mp.log(n))
        weight = mp.log(p) / n
        ao += weight
        if exponent % 2 == 0:
            even += weight
    cell(tm)
    plus_test = mp.sqrt(plus_integral / tm)
    lower = mp.sqrt(max(tm - 3, 0) ** 3 / (3 * tm))
    minus_norm = mp.sqrt(minus_integral)
    mult_norm = tm * mp.sqrt(tm / 3)
    assert max_mertens_error <= 3
    assert max_negative_residual < 10
    assert plus_test >= lower
    assert plus_test <= T + 3
    assert minus_norm < 10 * mp.sqrt(tm)
    assert abs(mult_integral - tm ** 3 / 3) < mp.mpf('1e-65')
    if T >= 12:
        assert plus_test >= tm / (8 * mp.sqrt(2))
    return {"T": T, "cutoff": cutoff, "prime_power_jumps": len(jumps),
            "max_abs_Ao_minus_s": shown(max_mertens_error),
            "positive_profile_test_ratio": shown(plus_test),
            "improved_analytical_lower_bound": shown(lower),
            "negative_profile_residual_max": shown(max_negative_residual),
            "negative_profile_residual_L2": shown(minus_norm),
            "M_test_norm": shown(mult_norm),
            "M_to_negative_residual_ratio": shown(mult_norm / minus_norm),
            "normalization_residual": shown(abs(mult_integral - tm ** 3 / 3)),
            "actual_simultaneous_frequency_constructed": False}


def main() -> None:
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, default=here / 'operator_checks.json')
    args = parser.parse_args()
    result = {
        "status": "PASSED_FINITE_CONTROLS",
        "precision_dps": 80,
        "diagnostics_are_interval_certificates": False,
        "all_T_operator_theorems_machine_verified": False,
        "target_bounded_subsequence_proved": False,
        "new_lean_theorems": False,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "expectations_sha256": hashlib.sha256((here / 'EXPECTATIONS.md').read_bytes()).hexdigest(),
        "convolution_checks": arithmetic_convolutions(),
        "delay_checks": finite_delay_checks(),
        "scalar_checks": scalar_checks(),
        "ideal_profile_checks": [profile_check(T) for T in [4, 6, 8, 10, 12]],
        "exact_constant_checks": {
            "F_constant_44_over_9_less_than_5": Fraction(44, 9) < 5,
            "linked_constant_80_over_9_less_than_9": Fraction(80, 9) < 9,
            "negative_constant_28_over_3_less_than_10": Fraction(28, 3) < 10,
        },
        "tolerance": "1e-65",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({"status": result['status'], "output": str(args.output),
                      "exact_convolution_cases": 20000,
                      "exact_delay_cases": 320, "scalar_cases": len(result['scalar_checks']),
                      "ideal_profiles": len(result['ideal_profile_checks'])}, ensure_ascii=False))


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Independent finite controls; see EXPECTATIONS.md for frozen predictions."""
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path
import hashlib
import json

import mpmath as mp

mp.mp.dps = 80
HERE = Path(__file__).resolve().parent
TOL = mp.mpf("1e-60")
beta = mp.pi / 4
rho = 3 * (1 - beta)


def chi(n):
    return 0 if n % 2 == 0 else 1 if n % 4 == 1 else -1


@lru_cache(None)
def mu(n):
    sign = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            sign = -sign
            if n % p == 0:
                return 0
        p += 1
    return -sign if n > 1 else sign


def S(u):
    return int(int(mp.floor(u)) % 4 in (1, 2))


def wave(q):
    if isinstance(q, Fraction):
        k = q.numerator // q.denominator
    else:
        k = int(mp.floor(q))
    return 1 - 2 * int(k % 4 in (1, 2))


def mpr(q):
    return mp.mpf(q.numerator)/q.denominator if isinstance(q, Fraction) else mp.mpf(q)


def coeffs(D):
    D = mp.mpf(D)
    T = mp.log(D)
    return {n: mu(n)*chi(n)*mp.log(D/n)/T
            for n in range(1, int(mp.floor(D))+1) if mu(n)*chi(n)}


@lru_cache(None)
def R(M):
    # Independent closed form for the alternating odd tail.
    ell = M if M % 2 else M+1
    return chi(ell) * (mp.digamma(mp.mpf(ell+2)/4)-mp.digamma(mp.mpf(ell)/4))/4


def K_old(c, j):
    return mp.fsum(c[n]/n * R((j+n-1)//n) for n in c)


def K_convolution(D, j):
    T = mp.log(D)
    c = coeffs(D)
    q = beta * mp.fsum(c[n]/n for n in c)
    acc = mp.mpf(0)
    for k in range(1, j):
        b = mp.fsum(mu(n)*mp.log(mp.mpf(D)/n)/T
                     for n in range(1, min(D, k)+1) if k % n == 0)
        acc += chi(k)*b/k
    return q-acc


def full_J_period(c):
    support = [n for n, value in c.items() if value]
    P = 4*lcm(*support)
    result = mp.mpf(0)
    for j in range(1, P):
        value = mp.fsum(c[n] * int((j//n) % 4 in (1, 2)) for n in support)
        if value:
            result += value*value * (
                mp.digamma(mp.mpf(j+1)/P)-mp.digamma(mp.mpf(j)/P))/P
    return result


@lru_cache(None)
def gram(m, n):
    P = 4*lcm(m, n)
    return mp.fsum((mp.digamma(mp.mpf(j+1)/P)-mp.digamma(mp.mpf(j)/P))/P
                   for j in range(1, P)
                   if (j//m) % 4 in (1, 2) and (j//n) % 4 in (1, 2))


def gram_norm(c):
    return mp.fsum(cm*cn*gram(m, n) for m, cm in c.items() for n, cn in c.items())


def sine_coefficient_cells(c, j):
    # t=2 phi/pi; compute directly from F on its rational wave cells.
    grid = sorted({Fraction(0), Fraction(4)} |
                  {Fraction(k, n) for n in c for k in range(1, 4*n, 2)})
    C = mp.fsum(c[n]/n for n in c)
    result = mp.mpf(0)
    for a, b in zip(grid[:-1], grid[1:]):
        mid = (a+b)/2
        F = mp.fsum(c[n]/n*wave(n*mid) for n in c)-C
        if abs(F) < mp.mpf("1e-75"):
            continue
        pa, pb = mp.pi*mpr(a)/2, mp.pi*mpr(b)/2
        integral = (pb-pa)/2
        integral += mp.fsum((mp.sin(k*pb)-mp.sin(k*pa))/k for k in range(1, j))
        result += F*integral/mp.pi
    return result


def s(x):
    return mp.nstr(x, 65)


def verify_close(a, b):
    err = abs(a-b)
    if err >= TOL:
        raise AssertionError("Independent routes disagree: "+s(err))
    return s(err)


report = {
    "status": "RUNNING",
    "precision_decimal_digits": 80,
    "tolerance": str(TOL),
    "scope": "Finite diagnostics; infinite formulas are proved in the companion text.",
    "original_user_zip_checked": False,
    "infinite_uniform_bound_proved": False,
    "expectations_sha256": hashlib.sha256((HERE/"EXPECTATIONS.md").read_bytes()).hexdigest(),
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "coordinate_identity": [],
    "half_integer_coefficients": [],
    "positive_tail_checks": [],
    "scale_average_checks": [],
    "diagonal_checks": [],
    "squarefree_count_checks": [],
    "integer_rounding_checks": [],
}

for D in (2, 3, 5, 11):
    c = coeffs(D)
    for j in (1, 2, 3, 4, 7, 12):
        old, new = K_old(c, j), K_convolution(D, j)
        report["coordinate_identity"].append({
            "D": D, "j": j, "old_B": s(old), "new_K": s(new),
            "absolute_difference": verify_close(old, new)})

for D in (2, 5, 11):
    c = coeffs(D)
    for j in (1, 2, 4, 7):
        cell, expected = sine_coefficient_cells(c, j), -4*K_old(c, j)/mp.pi
        report["half_integer_coefficients"].append({
            "D": D, "j": j, "cell_coefficient": s(cell),
            "expected_coefficient": s(expected),
            "absolute_difference": verify_close(cell, expected)})

for D in (2, 3, 5, 11):
    c = coeffs(D)
    J = full_J_period(c)
    LD = mp.fsum(abs(v) for v in c.values())
    for N in sorted({D, D*D, max(64, D*D)}):
        partial = mp.fsum(K_old(c, j)**2 for j in range(1, N+1))
        tail = J-partial
        sharp = rho*rho*LD*LD/(N-1)
        loose = rho*rho*(D-1+mp.log(D))**2/(4*mp.log(D)**2*(N-1))
        if tail < -TOL or tail > sharp+TOL or sharp > loose+TOL:
            raise AssertionError("Positive tail budget failed")
        report["positive_tail_checks"].append({
            "D": D, "N": N, "J_full_period": s(J), "partial_K_square_sum": s(partial),
            "remaining_energy": s(tail), "rho_LD_bound": s(sharp),
            "explicit_D_bound": s(loose), "passed": True})

for endpoint in (5, 11, 12):
    B = mp.log(endpoint)
    ns = [n for n in range(1, endpoint+1) if mu(n)*chi(n)]
    logs = {n: mp.log(n) for n in ns}
    cuts = sorted({mp.mpf(0), B} | {v for v in logs.values() if 0 < v < B})

    def integrand(T):
        c = {n: mu(n)*chi(n)*max(mp.mpf(0), T-logs[n]) for n in ns}
        return gram_norm(c)
    direct = 3/mp.power(B, 3)*mp.fsum(mp.quad(integrand, [a, b])
                                    for a, b in zip(cuts[:-1], cuts[1:]))
    pair = mp.mpf(0)
    diagonal = mp.mpf(0)
    for m in ns:
        for n in ns:
            ell = B-max(logs[m], logs[n])
            difference = abs(logs[m]-logs[n])
            contribution = (mu(m)*chi(m)*mu(n)*chi(n)*gram(m, n)*
                            (ell**3+mp.mpf("1.5")*difference*ell**2)/B**3)
            pair += contribution
            if m == n:
                diagonal += contribution
    report["scale_average_checks"].append({
        "endpoint_D": endpoint, "B": s(B), "direct_piecewise_integral": s(direct),
        "explicit_pair_formula": s(pair), "diagonal": s(diagonal),
        "off_diagonal": s(pair-diagonal), "absolute_difference": verify_close(direct, pair)})

for endpoint in (2, 5, 11, 100, 1000):
    B = mp.log(endpoint)
    diagonal = beta*mp.fsum(mp.mpf(mu(n)**2)/n*(1-mp.log(n)/B)**3
                            for n in range(1, endpoint+1, 2))
    main = B/(4*mp.pi)
    error = diagonal-main
    if abs(error) > 5*mp.pi/4:
        raise AssertionError("Diagonal error bound failed")
    report["diagonal_checks"].append({
        "endpoint_D": endpoint, "B": s(B), "diagonal": s(diagonal),
        "main_B_over_4pi": s(main), "error": s(error), "bound_5pi_over_4": s(5*mp.pi/4),
        "passed": True})

for x in (1, 2, 3, 5, 10, 100, 1000, 10000):
    count = sum(mu(n)**2 for n in range(1, x+1, 2))
    main = 4*x/mp.pi**2
    error = count-main
    bound = mp.mpf("1.5")*mp.sqrt(x)
    if abs(error) > bound:
        raise AssertionError("Squarefree count bound failed")
    report["squarefree_count_checks"].append({
        "x": x, "odd_squarefree_count": count, "error": s(error),
        "bound": s(bound), "passed": True})

for Dtext in ("2.9", "5.5", "11.75"):
    D = mp.mpf(Dtext)
    n = int(mp.floor(D))
    left, right = coeffs(D), coeffs(n)
    diff = {k: left.get(k, mp.mpf(0))-right.get(k, mp.mpf(0))
            for k in set(left)|set(right)}
    square = gram_norm(diff)
    bound = mp.pi/(4*n*mp.log(n)**2)
    if square < -TOL or square > bound:
        raise AssertionError("Integer rounding bound failed")
    report["integer_rounding_checks"].append({
        "D": Dtext, "floor_D": n, "squared_norm": s(square),
        "squared_bound": s(bound), "passed": True})

report["all_window_checks"] = []
for D, X in ((5, Fraction(1)), (11, Fraction(3, 2)), (30, Fraction(5, 4))):
    T = mp.log(D)
    c = coeffs(D)
    grid = sorted({X, Fraction(D)} | {
        Fraction(n, m) for n in c for m in range(1, int(Fraction(n)/X)+1, 2)
        if X < Fraction(n, m) < D})
    direct = mp.mpf(0)
    regrouped = mp.mpf(0)
    max_point_error = mp.mpf(0)
    for left, right in zip(grid[:-1], grid[1:]):
        u = (left+right)/2
        direct_value = mp.fsum(c[n]/n * int((Fraction(n)/u).numerator //
                                            (Fraction(n)/u).denominator % 4 in (1, 2))
                               for n in c)
        regrouped_value = mp.mpf(0)
        for m in range(1, int(Fraction(D)/u)+1):
            if chi(m):
                W = mp.fsum(mu(n)*chi(n)*mp.log(mp.mpf(D)/n)/n
                            for n in c if n > m*u)
                regrouped_value += chi(m)*W/T
        max_point_error = max(max_point_error, abs(direct_value-regrouped_value))
        direct += mpr(right-left)*direct_value**2
        regrouped += mpr(right-left)*regrouped_value**2
    verify_close(direct, regrouped)
    if max_point_error >= TOL:
        raise AssertionError("All-window regrouping failed on a jump cell")
    report["all_window_checks"].append({
        "D": D, "X_exact": str(X), "jump_intervals": len(grid)-1,
        "direct_window_energy": s(direct), "regrouped_window_energy": s(regrouped),
        "absolute_difference": s(abs(direct-regrouped)),
        "maximum_pointwise_difference": s(max_point_error)})
report["rho"] = s(rho)
report["status"] = "PASSED_FINITE_CONTROLS"
(HERE/"discrete_average_checks.json").write_text(json.dumps(report, indent=2)+"\n",encoding="utf-8")
print(json.dumps({"status": report["status"],
                  "coordinate_pairs":len(report["coordinate_identity"]),
                  "sine_coefficients":len(report["half_integer_coefficients"]),
                  "tail_checks":len(report["positive_tail_checks"]),
                  "scale_averages":len(report["scale_average_checks"])},indent=2))

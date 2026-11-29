#!/usr/bin/env python3
"""Independent exact-cell and high-precision checks. Read EXPECTATIONS.md first."""
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
import json

import mpmath as mp

mp.mp.dps = 80
ROOT = Path(__file__).resolve().parent
TOL = mp.mpf("1e-60")


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def mu(n):
    parity = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            parity = -parity
            if n % p == 0:
                return 0
            while n % p == 0:
                n //= p
        p += 1
    return -parity if n > 1 else parity


def S(q):
    k = q.numerator // q.denominator if isinstance(q, Fraction) else int(mp.floor(q))
    return int(k % 4 in (1, 2))


def wave(q):
    return 1 - 2 * S(q)


def mpr(q):
    return mp.mpf(q.numerator) / q.denominator if isinstance(q, Fraction) else mp.mpf(q)


def coeffs(D):
    return {n: mp.mpf(mu(n) * chi(n)) * mp.log(mp.mpf(D) / n) / mp.log(D)
            for n in range(1, D) if mu(n) * chi(n)}


def integer_wave_cells(ns):
    return sorted({Fraction(0), Fraction(4)} | {
        Fraction(k, n) for n in ns for k in range(1, 4 * n, 2)})


def wave_gram_cells(m, n):
    grid = integer_wave_cells((m, n))
    return sum((b-a) * wave((a+b)*m/2) * wave((a+b)*n/2)
               for a, b in zip(grid[:-1], grid[1:])) / 4


def weighted_period(grid, values, period):
    result = mp.mpf(0)
    for a, b, value in zip(grid[:-1], grid[1:], values):
        if value == 0:
            continue
        if a == 0:
            raise AssertionError("Nonzero integrand at weighted origin")
        result += value * (mp.digamma(mpr(b)/period) - mp.digamma(mpr(a)/period)) / period
    return result


def original_data(c):
    P = 4 * lcm(*c)
    vals = [mp.fsum(c[n] * S(Fraction(2*j+1, 2*n)) for n in c)
            for j in range(P)]
    return P, vals


def original_J(c):
    P, vals = original_data(c)
    return weighted_period(list(range(P+1)), [v*v for v in vals], P)


def swapped_J(c):
    grid = integer_wave_cells(c)
    vals = [mp.fsum(c[n]/n * S((a+b)*n/2) for n in c)
            for a, b in zip(grid[:-1], grid[1:])]
    return weighted_period(grid, [v*v for v in vals], 4)


def periodic_A_cells(c):
    grid = integer_wave_cells(c)
    vals = [mp.fsum(c[n]/n * wave((a+b)*n/2) for n in c)
            for a, b in zip(grid[:-1], grid[1:])]
    return mp.fsum(mpr(b-a)*v*v/4 for a, b, v in zip(grid[:-1], grid[1:], vals))


def periodic_A_gcd(c):
    return mp.fsum(c[m]*c[n]*chi(m*n)*gcd(m,n)**2/(m*m*n*n)
                   for m in c for n in c)


def R(M):
    n = M if M % 2 else M + 1
    return chi(n) * (mp.digamma(mp.mpf(n+2)/4)-mp.digamma(mp.mpf(n)/4))/4


def periodic_tail(P, vals, r):
    """Integral_r^infinity F(y)/y^2 dy, with integer r and unit-cell F."""
    terms = []
    for j, value in enumerate(vals):
        first_period = max(0, (r-j+P-1)//P)
        a = mp.mpf(first_period) + mp.mpf(j)/P
        b = mp.mpf(first_period) + mp.mpf(j+1)/P
        assert a > 0
        terms.append(value*(mp.digamma(b)-mp.digamma(a))/P)
    return mp.fsum(terms)


def fmt(x):
    return mp.nstr(x, 45)


checks = {"precision_digits": 80, "tolerance": "1e-60"}
gram = []
for m in (1, 3, 5, 7, 9, 11):
    for n in (1, 3, 5, 7, 9, 11):
        observed = wave_gram_cells(m, n)
        predicted = Fraction(chi(m*n)*gcd(m,n)**2, m*n)
        assert observed == predicted
        gram.append({"m": m, "n": n, "value": str(observed), "exact_equal": True})
checks["periodic_gram_exact"] = gram

norms = []
for D in (2, 3, 5, 10):
    c = coeffs(D)
    a, b = original_J(c), swapped_J(c)
    error = abs(a-b)
    assert error < TOL
    norms.append({"D": D, "original_J": fmt(a), "swapped_J": fmt(b), "abs_error": fmt(error)})
checks["dilation_norm"] = norms

means = []
for D in (10, 30, 100):
    c = coeffs(D)
    a, b = periodic_A_cells(c), periodic_A_gcd(c)
    error = abs(a-b)
    assert error < TOL
    means.append({"D": D, "cells": fmt(a), "gcd_form": fmt(b), "abs_error": fmt(error)})
checks["periodic_A_mean"] = means

c = coeffs(10)
P, values = original_data(c)
center = mp.fsum(c.values())/2
centered = [v-center for v in values]
remainders = []
for r in (2, 5, 11, 25):
    b = mp.fsum(c[n]/n*R((r+n-1)//n) for n in c)
    integral = periodic_tail(P, centered, r)
    rhs = -centered[(r-1) % P]/r + integral
    error = abs(b-rhs)
    assert error < TOL
    remainders.append({"D": 10, "r": r, "B": fmt(b), "centered_tail_integral": fmt(integral),
                       "exact_remainder_rhs": fmt(rhs), "abs_error": fmt(error)})
checks["exact_remainder"] = remainders
checks["status"] = "all preregistered finite checks passed"
(ROOT/"duality_checks.json").write_text(json.dumps(checks, indent=2)+"\n")
print(checks["status"])
print("36 exact rational Gram identities; 4 full norms; 3 mean squares; 4 remainder identities")
print("D=10 J:", norms[-1]["original_J"])
print("Largest high-precision discrepancy:", fmt(max(mp.mpf(row["abs_error"])
      for group in (norms, means, remainders) for row in group)))

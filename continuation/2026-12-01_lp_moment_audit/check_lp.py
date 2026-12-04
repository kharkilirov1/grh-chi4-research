#!/usr/bin/env python3
"""Exact certificate for the four-moment LP on primes in [1024, 2048).

The alleged rounded remainder is only a search hint for the fractional
basis. Acceptance checks primal feasibility and a dual upper bound on all
independently enumerated primes, without a numerical LP solver.
"""

from fractions import Fraction
from itertools import accumulate, combinations
from math import isqrt

LOW, HIGH, RANK = 1024, 2048, 4
HINT = (1033, 1499, 1511, 1523, 1531, 1543, 1559, 2027, 2039)


def sign(p):
    return 1 if p % 4 == 1 else -1


def primes():
    trial = tuple(n for n in range(LOW, HIGH)
                  if all(n % d for d in range(2, isqrt(n) + 1)))
    marked = [False] * HIGH
    for p in range(2, isqrt(HIGH - 1) + 1):
        if not marked[p]:
            for n in range(p * p, HIGH, p):
                marked[n] = True
    sieve = tuple(n for n in range(LOW, HIGH) if not marked[n])
    assert trial == sieve
    return trial


def solve(matrix, rhs):
    n = len(rhs)
    rows = [[Fraction(a) for a in row] + [Fraction(b)]
            for row, b in zip(matrix, rhs)]
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        pivot = rows[i][i]
        rows[i] = [value / pivot for value in rows[i]]
        for j in range(n):
            if j != i:
                multiplier = rows[j][i]
                rows[j] = [a - multiplier * b for a, b in zip(rows[j], rows[i])]
    return tuple(row[-1] for row in rows)


def moments(weights):
    return tuple(sum(sign(p) * a * p**j for p, a in weights.items())
                 for j in range(RANK))


def signed_value(poly, p):
    value = Fraction(0)
    for coefficient in reversed(poly):
        value = value * p + coefficient
    return sign(p) * value


def candidates(all_primes):
    for basis in combinations(HINT, RANK):
        poly = solve([[p**j for j in range(RANK)] for p in basis],
                     [sign(p) for p in basis])
        values = {p: signed_value(poly, p) for p in all_primes}
        # Strict reduced costs off the basis certify the forced 0/1 values.
        if tuple(p for p in all_primes if values[p] == 1) != basis:
            continue
        rounded = {p: Fraction(int(values[p] < 1)) for p in all_primes}
        if tuple(p for p in all_primes if not rounded[p]) != HINT:
            continue
        rounding_moments = moments(rounded)
        fractional = solve([[sign(p) * p**j for p in basis]
                            for j in range(RANK)],
                           [-m for m in rounding_moments])
        if not all(0 < a < 1 for a in fractional):
            continue
        primal = rounded | dict(zip(basis, fractional))
        yield basis, poly, values, primal, rounding_moments


def main():
    all_primes = primes()
    assert len(all_primes) == 137 and set(HINT) <= set(all_primes)
    ((basis, poly, values, primal, rounding_moments),) = tuple(candidates(all_primes))
    zeros = tuple(p for p in all_primes if primal[p] == 0)
    remainder = tuple(p for p in all_primes if primal[p] < 1)
    assert remainder == HINT
    assert all(0 <= a <= 1 for a in primal.values())
    assert moments(primal) == (0,) * RANK
    # Any feasible a has sum(a) = sum(a_i*(1-v_i)), where v_i = sign(p_i)*Q(p_i).
    # Coordinatewise maximization in [0,1] gives the explicit dual bound.
    primal_value = sum(primal.values())
    dual_value = sum(max(0, 1 - v) for v in values.values())
    dual_loss = sum(min(1, v) for v in values.values())
    assert primal_value == dual_value == Fraction(568171844, 4350809)
    assert dual_loss == 137 - dual_value == Fraction(27888989, 4350809)
    assert sum(a == 1 for a in primal.values()) == 128
    assert rounding_moments == (2, 3496, 6091394, 10680431704)
    margin = min(abs(1 - v) for p, v in values.items() if p not in basis)
    assert margin == Fraction(62560, 30455663)
    # A still box-feasible perturbation must fail moment equality.
    perturbed = primal | {basis[0]: primal[basis[0]] + Fraction(1, 100)}
    assert all(0 <= a <= 1 for a in perturbed.values())
    assert moments(perturbed) != (0,) * RANK
    signs = tuple(map(sign, remainder))
    print("prime count:", len(all_primes), "signed total:", sum(map(sign, all_primes)),
          "prefix discrepancy:", max(map(abs, accumulate(map(sign, all_primes)))))
    print("fractional basis:", tuple((p, str(primal[p])) for p in basis))
    print("Q coefficients [1,x,x^2,x^3]:", tuple(map(str, poly)))
    print("primal optimum:", primal_value, "dual upper bound:", dual_value,
          "dual loss:", dual_loss)
    print("strict reduced-cost margin:", margin)
    print("zeros:", zeros)
    print("rounded group size:", len(all_primes) - len(remainder),
          "remainder:", remainder, "signs:", signs)
    print("rounded group moments:", rounding_moments)
    print("exact certificate accepted; perturbed primal rejected")


if __name__ == "__main__":
    main()

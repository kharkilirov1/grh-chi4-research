"""Exact full-circle energies of masks with identical polynomials on a rational grid.

Python 3 and NumPy. No floating-point Fourier sums are used. At each degree,
the signed coefficients live in int64; the exact unsigned binomial bound is
checked first. Final squared energies use Python integers.
"""
from collections import Counter
from itertools import combinations
from math import comb, gcd, isqrt, prod

import numpy as np


def primes_in_window(start, length):
    end = start + length
    sieve = bytearray([1]) * (end + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(end) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes(1 + (end - p * p) // p)
    return [p for p in range(start + 1, end + 1) if sieve[p]]


def sign(p):
    return 1 if p % 4 == 1 else -1


def opposite_erasures(primes, modulus):
    power_two = modulus & -modulus
    hidden = 4 * power_two
    plus, minus = set(), set()
    for r in range(1, modulus):
        if r % power_two != 1 or gcd(r, modulus) != 1:
            continue
        first = [p for p in primes if p % modulus == r]
        second = [p for p in primes if p % modulus == (-r) % modulus]
        high_plus = [p for p in first if p * p % hidden == 1]
        high_minus = [p for p in second if p * p % hidden != 1]
        low_plus = [p for p in first if p * p % hidden != 1]
        low_minus = [p for p in second if p * p % hidden == 1]
        k = min(map(len, (high_plus, high_minus, low_plus, low_minus)))
        plus.update(high_plus[:k] + high_minus[:k])
        minus.update(low_plus[:k] + low_minus[:k])
    for direction, erased in ((1, plus), (-1, minus)):
        for p in erased:
            assert p * p % hidden == (1 if sign(p) == direction else 1 + hidden // 2)
    assert set.isdisjoint(plus, minus)
    return plus, minus, hidden


def factors(primes, modulus):
    return Counter((sign(p), p * p % modulus) for p in primes)


def energies(primes, degree):
    # Subtract the first square and divide by 24. At each fixed degree this
    # labels precisely the same layers with the same signed coefficients.
    offset = primes[0] ** 2
    labels = [(p * p - offset) // 24 for p in primes]
    assert all((p * p - offset) % 24 == 0 for p in primes)
    assert max(comb(len(primes), k) for k in range(degree + 1)) < 2 ** 63
    span = labels[-1]
    coeff = [np.zeros(1 + k * span, dtype=np.int64) for k in range(degree + 1)]
    coeff[0][0] = 1
    previous = 0
    for index, (p, label) in enumerate(zip(primes, labels)):
        for k in range(min(degree, index + 1), 0, -1):
            length = 1 + (k - 1) * previous
            destination = coeff[k][label:label + length]
            if sign(p) == 1:
                destination += coeff[k-1][:length]
            else:
                destination -= coeff[k-1][:length]
        previous = label
    at_three = Counter()
    for subset in combinations(primes, 3):
        at_three[(sum(p * p for p in subset) - 3 * offset) // 24] += prod(sign(p) for p in subset)
    assert sum(int(x) ** 2 for x in coeff[3]) == sum(x * x for x in at_three.values())
    return sum(int(x) ** 2 for x in coeff[degree])


def main():
    primes = primes_in_window(1024, 780)
    assert len(primes) == 107
    controls = {
        20: ([1031,1051,1061,1069,1091,1097,1103,1117,1151,1163,1187,1201,1217,
              1223,1259,1277,1283,1301,1307,1367,1399,1409,1429,1433,1447,1451,
              1453,1499,1553,1559,1601,1607,1609,1613,1619,1621,1657,1663,1667,
              1693,1699,1721,1733,1789], [4075910845188061,1570686562733,144737126231263]),
        60: ([1031,1039,1049,1061,1091,1097,1103,1109,1123,1129,1153,1163,1171,
              1201,1213,1223,1259,1291,1319,1321,1327,1361,1427,1433,1447,1453,
              1459,1489,1559,1571,1579,1597,1607,1609,1657,1697,1721,1723,1733,
              1741,1777,1787], [616706471031994,2209213532808,32586945390718]),
    }
    for modulus, (neutral, expected) in controls.items():
        plus, minus, hidden = opposite_erasures(primes, modulus)
        assert set(neutral) <= set(primes) and len(set(neutral)) == len(neutral)
        assert factors(plus, modulus) == factors(neutral, modulus) == factors(minus, modulus)
        assert all(sum(sign(p) for p in group if p*p % modulus == s) == 0
                   for group in (plus, minus, neutral) for s in range(modulus))
        values = [energies([p for p in primes if p not in drop], 12)
                  for drop in (plus, set(neutral), minus)]
        assert values == expected
        print("M, hidden denominator, number removed =",modulus,hidden,len(plus))
        print("all observed factors and the signed residue-count vectors agree")
        print("Q_12(+), Q_12(neutral), Q_12(-) =",*values)
        print("floor full-circle energy ratio =",values[0]//values[1])
    print("All exact comparisons passed.")


if __name__ == "__main__":
    main()

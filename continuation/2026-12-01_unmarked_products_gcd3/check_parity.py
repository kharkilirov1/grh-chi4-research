"""Exact finite controls for the four joint parity contrasts (not an asymptotic test)."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod

PRIMES = (5, 7, 11, 13, 17, 19, 23, 29)
MARKED = {5, 7, 13, 19}  # 13 and 19 stay a pair even across the cutoff
Y = 13
SELECTED = MARKED | {p for p in PRIMES if p <= Y}
U = set(PRIMES) - SELECTED
SIGNS = tuple(product((-1, 1), repeat=2))
MODES = tuple(product(range(2), repeat=2))


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def arithmetic(n):
    q, mu, sy, parity = n, 1, 1, 1
    for p in PRIMES:
        if q % p == 0:
            q //= p
            mu = -mu
            if p in U:
                parity = -parity
            else:
                sy *= p
            if q % p == 0:
                raise ValueError("not squarefree")
    assert q == 1
    return mu * chi(n), sy, parity


def cutoff(s):
    # A non-multiplicative rational weight of the true joint selected product.
    return F(1, 1 + s)


def direct():
    nn = [prod(sub) for k in range(1 + len(PRIMES))
          for sub in combinations(PRIMES, k)]
    records = {m: arithmetic(m) for m in nn}
    sectors = dict.fromkeys(SIGNS, F(0))
    nlegal = 0
    for m in nn:
        for n in nn:
            if gcd(3*m, 3*n) != 3:
                continue
            a, sm, e = records[m]
            b, sn, f = records[n]
            sectors[e, f] -= F(a*b, 3*m*n*n) * cutoff(sm*sn)
            nlegal += 1
    values = {(i, j): sum(a**i * b**j * v for (a, b), v in sectors.items())
              for i, j in MODES}
    return sectors, values, nlegal


def euler(i, j, *, allow_both=False, omit_twist=False, split_pair=False):
    table = {1: F(1)}
    selected = SELECTED - ({19} if split_pair else set())
    for p in PRIMES:
        nxt = defaultdict(F)
        is_u = p not in selected
        ex = -1 if is_u and i and not omit_twist else 1
        ey = -1 if is_u and j and not omit_twist else 1
        x, y = F(-chi(p)*ex, p), F(-chi(p)*ey, p*p)
        tag = 1 if is_u else p
        for s, v in table.items():
            nxt[s] += v
            nxt[s*tag] += v * (x+y)
            if allow_both:
                nxt[s*tag] += v*x*y
        table = dict(nxt)
    return -sum(weight*cutoff(s) for s, weight in table.items()) / 3


def main():
    sectors, values, n = direct()
    assert n == 3**len(PRIMES) and all(sectors.values())
    for i, j in MODES:
        assert values[i, j] == euler(i, j)
    for a, b in SIGNS:
        assert 4*sectors[a, b] == sum(a**i * b**j * values[i, j] for i, j in MODES)
    assert all(values[i, j] != euler(i, j, allow_both=True) for i, j in MODES)
    assert all(values[i, j] != euler(i, j, omit_twist=True)
               for i, j in MODES if (i, j) != (0, 0))
    assert any(values[mode] != euler(*mode, split_pair=True) for mode in MODES)
    print(f"exact gcd-3 states={n}; four Euler contrasts and four inverse Walsh masses agree")
    print("negative controls rejected: illegal joint occupancy, untwisted signs, broken marked pair")
    print("PASS: finite arithmetic only")


if __name__ == "__main__":
    main()

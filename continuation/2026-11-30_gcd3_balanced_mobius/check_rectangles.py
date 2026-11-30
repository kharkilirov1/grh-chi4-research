"""Finite tests of the arithmetic packing in FOUR_CORNERS_RU.md (not of an infinite estimate)."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod
import json


@lru_cache(None)
def factors(n):
    v, primes, square = n, [], False
    p = 2
    while p * p <= v:
        if v % p == 0:
            primes.append(p)
            v //= p
            if v % p == 0:
                square = True
                while v % p == 0:
                    v //= p
        p += 1
    if v > 1:
        primes.append(v)
    return tuple(primes), square


def M(n):
    primes, square = factors(n)
    if n % 2 == 0 or square:
        return 0
    return (-1 if len(primes) % 2 else 1) * (1 if n % 4 == 1 else -1)


def f(n):
    return M(n) if gcd(n, 6) == 1 else 0


@lru_cache(None)
def clusters(begin, length, P):
    by = defaultdict(lambda: {1: [], -1: []})
    for n in range(begin, begin + length):
        sign = f(n)
        if sign:
            tag = prod(p for p in factors(n)[0] if p <= P)
            by[tag][sign].append(n)
    return tuple(pair for sides in by.values() for pair in zip(sides[1], sides[-1]))


def admissible(pair):
    m, n = pair
    return gcd(3*m, 3*n) == 3 and M(3*m)*M(3*n) != 0


def candidate(m0, n0, h, P, gate=True):
    result = []
    for rows, cols in product(clusters(m0, h, P), clusters(n0, h, P)):
        edges = tuple(product(rows, cols))
        if not gate or all(gcd(m, n) == 1 for m, n in edges):
            result.append((rows, cols))
    return result


def test():
    # Predictions: exact rank-one mixed differences, zero for every additive weight,
    # nonempty residual and a detected corruption if the gcd gate/one corner is dropped.
    edges_total = rect_total = eligible_total = invalid_relax = lost_corners = wins = nonzero = 0
    for h, js, ks in ((9, range(6,13), range(7,14)), (21, range(17,24), range(15,22))):
        for j, k in product(js, ks):
            m0, n0 = j*h+1, k*h+1
            all_e = set(product(range(m0, m0+h), range(n0, n0+h)))
            eligible = {edge for edge in all_e if admissible(edge)}
            data = [candidate(m0, n0, h, P) for P in range(3, h+1)]
            winners = max(data, key=len)  # Python returns first maximizer
            wins += int(len(winners) > len(data[0]))
            covered = set()
            for (a, b), (c, d) in winners:
                group = list(product((a,b), (c,d)))
                assert all(z in eligible and z not in covered for z in group)
                covered.update(group)
                # Direct oracle never uses the +/- order assumed by the mixed-difference route.
                direct = -sum(M(3*m)*M(3*n)*F(1, (m+1)*(n+2)) for m, n in group)
                diff = -(F(1,a+1)-F(1,b+1))*(F(1,c+2)-F(1,d+2))
                assert direct == diff != 0
                additive = [-M(3*m)*M(3*n)*(m*m+7*n) for m, n in group]
                assert sum(additive) == 0
                lost_corners += int(sum(additive[:-1]) != 0)
                nonzero += int(direct != 0)
            def weight(z):
                m, n = z
                return -M(3*m)*M(3*n)*(m*m+7*n+m*n)
            plain = sum(map(weight, eligible))
            assert plain == sum(map(weight, eligible-covered)) + sum(map(weight, covered))
            for rows, cols in candidate(m0, n0, h, 3, gate=False):
                invalid_relax += sum(not admissible(z) for z in product(rows, cols))
            edges_total += len(covered)
            rect_total += len(winners)
            eligible_total += len(eligible)
    assert M(3) == 1 and all(M(3*m) == f(m) for m in range(1,900))
    assert edges_total == 4*rect_total and 0 < edges_total < eligible_total
    assert nonzero == lost_corners == rect_total and min(invalid_relax, wins) > 0
    return {"status":"PASSED", "finite_tiles":98, "eligible_edges":eligible_total,
            "covered_edges":edges_total, "rectangles":rect_total,
            "nonzero_exact_mixed_differences":nonzero, "discard_one_corner_detected":lost_corners,
            "omitted_gcd_gate_invalid_corners":invalid_relax, "nondefault_cutoff_improves_tiles":wins,
            "scope":"true coefficients/gcd; rational kernel controls only; no infinite quantifier"}


if __name__ == "__main__":
    print(json.dumps(test(), sort_keys=True))

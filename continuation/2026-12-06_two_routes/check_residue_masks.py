"""Exact congruence checks for the classification of quadratic prime-block masks."""

from collections import defaultdict
from math import gcd


def units(modulus):
    return [r for r in range(modulus) if gcd(r, modulus) == 1]


def chi4(r):
    return (0, 1, 0, -1)[r % 4]


def prime_powers(n):
    powers = []
    p = 2
    while p * p <= n:
        v = 1
        while not n % p:
            n //= p
            v *= p
        if v > 1:
            powers.append(v)
        p += 1
    if n > 1:
        powers.append(n)
    return powers


def congruence_orbits(d):
    roots = [r for r in units(d) if all(r % p in {1, p-1} for p in prime_powers(d))]
    return {tuple(sorted({x * r % d for r in roots})) for x in units(d)}


def lifted_fibers(d):
    fibers = defaultdict(list)
    for x in units(2 * d):
        fibers[x * x % (2 * d)].append(x % d)
    return tuple(fibers.values())


cases = 0
for d in range(4, 129, 4):
    orbits = congruence_orbits(d)
    fibers = lifted_fibers(d)
    assert {tuple(sorted(set(v))) for v in fibers} == orbits
    for v in fibers:
        assert len({v.count(r) for r in v}) == 1
    residues = units(d)
    if len(residues) > 12:
        continue
    for mask in range(1 << len(residues)):
        f = {r: chi4(r) * ((mask >> j) & 1) for j, r in enumerate(residues)}
        orbit_zero = all(sum(f[r] for r in orbit) == 0 for orbit in orbits)
        twice_zero = all(sum(f[r] for r in v) == 0 for v in fibers)
        assert orbit_zero == twice_zero
        cases += 1

positive = {1, 7}
assert {-r % 12 for r in positive} != positive
assert all(sum(chi4(r) for r in o if r in positive) == 0 for o in congruence_orbits(12))
negative = {1, 3}
assert sum(map(chi4, negative)) == 0
assert any(sum(chi4(r) for r in o if r in negative) != 0 for o in congruence_orbits(8))
print(f"PASS: {cases} masks, 32 moduli; balanced examples on 8 and 12 distinguished.")

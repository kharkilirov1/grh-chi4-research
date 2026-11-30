"""Exact finite tests of (L), the two masks, and the capped joint statistic.

The weights used to exercise the two switches are rational ramps on products.
This is not a numerical check of the actual Gevrey kernel or an asymptotic bound.
"""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import gcd, prod


PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31)
MATCHED = {5, 7}
Y, D = 11, 23
A = MATCHED | {p for p in PRIMES if p <= Y}
N = prod(PRIMES)
OLD, NEW = 16, 200


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def mobius(n):
    sign = 1
    # Inputs here have no prime factors outside 3 and PRIMES.
    for p in (3,) + PRIMES:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            sign = -sign
    assert n == 1
    return sign


def scaled_switch(z, edge):
    return min(edge, max(0, z - edge))


def euler(w, v, *, cap=True, allow_common=False):
    result = 1
    for p in PRIMES:
        mark = p**w if p in A else (min(p, D) if cap else p) ** v
        val = p**3 - chi(p) * (p + 1) * mark
        # Deliberately wrong local term used only as a negative control.
        if allow_common:
            val += mark**2
        result *= val
    return result


def main():
    coeff = Counter()
    layers = Counter()
    signs = set()
    state_count = split_twins = cap_twins = 0
    for row in product(range(3), repeat=len(PRIMES)):
        m = prod(p for p, g in zip(PRIMES, row) if g == 1)
        n = prod(p for p, g in zip(PRIMES, row) if g == 2)
        g = m * n
        assert gcd(3 * m, 3 * n) == 3
        true_m = mobius(3 * m) * chi(3 * m)
        true_n = mobius(3 * n) * chi(3 * n)
        # All denominators divide N^3. No floating arithmetic.
        mult = true_m * true_n * (N**3 // (m**2 * n**3))
        assert (N**3) % (m**2 * n**3) == 0
        a = prod(p for p in A if g % p == 0)
        us = tuple(p for p in PRIMES if p not in A and g % p == 0)
        cr = prod(min(D, p) for p in us if m % p == 0)
        cw = prod(min(D, p) for p in us if n % p == 0)
        ucap = prod(min(D, p) for p in us)
        assert cr * cw == ucap
        for w, v in ((0, 0), (1, 0), (0, 1), (1, 1)):
            coeff[w, v] += mult * a**w * ucap**v
        old = scaled_switch(a, OLD)
        new = scaled_switch(ucap, NEW)
        layers["whole"] -= mult * OLD * NEW
        layers["old_large"] -= mult * old * NEW
        layers["old_remainder"] -= mult * (OLD - old) * NEW
        layers["joint_large"] -= mult * (OLD - old) * new
        layers["joint_remainder"] -= mult * (OLD - old) * (NEW - new)
        if old != OLD:
            bad = max(scaled_switch(cr, NEW), scaled_switch(cw, NEW))
            split_twins += new != bad
            cap_twins += new != scaled_switch(prod(us), NEW)
            if new == NEW and cr < NEW and cw < NEW:
                signs.add(true_m * true_n)
        state_count += 1

    for (w, v), t in coeff.items():
        assert t == euler(w, v)
    assert coeff[1, 1] != euler(1, 1, cap=False)
    assert coeff[1, 1] != euler(1, 1, allow_common=True)
    assert layers["whole"] == layers["old_large"] + layers["old_remainder"]
    assert layers["old_remainder"] == layers["joint_large"] + layers["joint_remainder"]
    assert all(layers.values()) and signs == {-1, 1}
    assert split_twins > 0 and cap_twins > 0
    print("true squarefree/gcd states:", state_count, "integer Euler equalities:", len(coeff))
    print("incorrect individual switch:", split_twins, "incorrect uncapped switch:", cap_twins)
    print("signs with both individual scores below threshold and joint fully on:", sorted(signs))
    print("digest of exact four-transform numerator:", sha256(str(coeff[1, 1]).encode()).hexdigest()[:16])
    print("PASS: finite algebra and negative controls only")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite algebra only. No test of an asymptotic or GRH."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import comb, gcd, isqrt, prod


def primes_through(limit):
    sieve = bytearray(b"\1") * (limit + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            count = (limit - p * p) // p + 1
            sieve[p * p::p] = b"\0" * count
    return [p for p in range(2, limit + 1) if sieve[p]]


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def dyad_pairs(P, primes):
    h = isqrt(isqrt(P))
    best = None
    for offset in range(h):
        start = P + (offset - P) % h
        candidates = []
        groups = {}
        for p in primes:
            if not start < p <= 2 * P:
                continue
            m = start + (p - 1 - start) // h * h
            if m + h <= 2 * P:
                plus, minus = groups.setdefault(m, ([], []))
                (plus if chi(p) == 1 else minus).append(p)
        for m in sorted(groups):
            plus, minus = groups[m]
            candidates.extend(zip(plus, minus))
        if best is None or len(candidates) > len(best):
            best = candidates
    assert best is not None
    endpoints = {p for pair in best for p in pair}
    assert len(endpoints) == 2 * len(best)
    assert all(P < p <= 2 * P and P < q <= 2 * P and
               chi(p) == 1 and chi(q) == -1 and abs(p - q) <= h
               for p, q in best)
    return best


def signed_inclusion(g, degree):
    return sum((-1) ** (j - 1) * comb(g, j)
               for j in range(1, min(g, degree) + 1))


def newton(xs):
    out = [F(1)]
    powers = [None] + [sum((x ** i for x in xs), F(0))
                       for i in range(1, len(xs) + 1)]
    for j in range(1, len(xs) + 1):
        out.append(sum((-1) ** (i - 1) * out[j - i] * powers[i]
                       for i in range(1, j + 1)) / j)
    return out


def signed_squarefrees(primes):
    # All numbers have precisely one factor 3. Return M(n) from mu and n mod 4.
    out = []
    for degree in range(len(primes) + 1):
        for factors in combinations(primes, degree):
            n = 3 * prod(factors)
            out.append((n, (-1) ** (degree + 1) * chi(n)))
    return out


def run():
    primes = primes_through(8192)
    pairs = []
    for k in range(8, 13):
        P = 2 ** k
        block = dyad_pairs(P, primes)
        assert block
        pairs.extend(block)
    assert len({p for pair in pairs for p in pair}) == 2 * len(pairs)
    print("pairing: 5 dyads, %d disjoint opposite-character pairs" % len(pairs))

    chosen = sorted(pairs, key=min)[:2]
    marked = sorted(p for pair in chosen for p in pair)
    # Isolate one endpoint by a threshold, as in the boundary estimate.
    cut = max(chosen[0])
    split = [(p, q) for p, q in chosen if (p >= cut) != (q >= cut)]
    assert len(split) == 1 and len([p for p in marked if p >= cut]) == 3

    base = sorted([5, 7, 11] + marked)
    ab = signed_squarefrees(base)
    s, t = 2, 3
    x = {p: F(chi(p), p ** s) for p in base}
    y = {p: F(chi(p), p ** t) for p in base}
    D = F(1, 3 ** (s + t)) * prod(1 - x[p] - y[p] for p in base)
    # Negative controls: this illegal product allows p | gcd(a,b).
    illegal = F(1, 3 ** (s + t)) * prod((1 - x[p]) * (1 - y[p])
                                         for p in base)
    exact = [(a, b, F(-ma * mb, a ** s * b ** t))
             for a, ma in ab for b, mb in ab if gcd(a, b) == 3]
    assert len(exact) == 3 ** len(base)
    totals = sum((z for a, b, z in exact), F(0))
    assert totals == -D and totals != -illegal

    for active in (marked, [p for p in marked if p >= cut]):
        rs = [-(x[p] + y[p]) / (1 - x[p] - y[p]) for p in active]
        direct = sum((z for a, b, z in exact
                      if any((a * b) % p == 0 for p in active)), F(0))
        es = newton(rs)
        enum_es = [sum((prod(c) for c in combinations(rs, j)), F(0))
                   for j in range(len(rs) + 1)]
        assert es == enum_es
        finite_union = sum((-1) ** (j - 1) * es[j]
                           for j in range(1, len(es)))
        complement = 1 - prod(1 - r for r in rs)
        assert direct == -D * finite_union == -D * complement
        wrong_R = newton([-r for r in rs])
        wrong_union = sum((-1) ** (j - 1) * wrong_R[j]
                          for j in range(1, len(wrong_R)))
        assert direct != D * finite_union and direct != -D * wrong_union
        assert direct != -D * es[1]
        digest = sha256(str(direct).encode("ascii")).hexdigest()[:16]
        print("Euler: |S|=%d, %d exact-gcd states, rational digest=%s"
              % (len(active), len(exact), digest))

    # Cut ab/9 strictly below the product of the three smallest marked primes.
    # Every monomial on this support has at most two distinct marked divisors.
    cap = prod(marked[:3]) - 1
    capped = [(sum((a * b) % p == 0 for p in marked), z)
              for a, b, z in exact if a * b // 9 <= cap]
    assert max(g for g, z in capped) == 2
    direct = sum((z for g, z in capped if g > 0), F(0))
    two = sum((signed_inclusion(g, 2) * z for g, z in capped), F(0))
    one = sum((signed_inclusion(g, 1) * z for g, z in capped), F(0))
    assert direct == two and direct != one
    assert any(sum((a * b) % p == 0 for p in marked) == 3
               for a, b, _ in exact)
    assert signed_inclusion(3, 2) == 0 != int(3 > 0)
    print("degree cutoff: %d supported states, J=2 exact; g=3 outside fails"
          % len(capped))
    print("nulls rejected: illegal gcd, outer sign, local sign, linear-only union")
    print("PASS: finite algebra only")


if __name__ == "__main__":
    run()


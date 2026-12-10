"""Exact checks in cyclotomic integer rings and signed subsets of actual primes."""
from itertools import combinations
from math import gcd, isqrt
from collections import defaultdict


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def char4(p):
    return 1 if p % 4 == 1 else -1


def mult(a, b, q):
    c = [0] * q
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[(i + j) % q] += x * y
    return c


def autom(a, u, q):
    out = [0] * q
    for t, c in enumerate(a):
        out[t * u % q] = c
    return out


def minor(rows, cols, q):
    # Leibniz expansion accumulated by the set of columns already used.
    polys = {0: [1] + [0] * (q - 1)}
    for row in rows:
        nxt = {}
        for mask, poly in polys.items():
            for k, col in enumerate(cols):
                if mask & (1 << k):
                    continue
                sign = (-1) ** ((mask >> (k + 1)).bit_count())
                c = nxt.setdefault(mask | (1 << k), [0] * q)
                shift = row * col % q
                for j, coeff in enumerate(poly):
                    c[(j + shift) % q] += sign * coeff
        polys = nxt
    return next(iter(polys.values()))


def check_minors(q):
    cols = sorted({r * r % q for r in range(1, q)})
    h = len(cols)
    nonsquare = next(r for r in range(1, q) if r not in cols)
    tested = 0
    for rows in combinations(range(q), h):
        det = minor(rows, cols, q)
        squared = mult(det, autom(det, -1, q), q)
        norm2 = mult(squared, autom(squared, nonsquare, q), q)
        # 1+z+...+z^{q-1}=0. The conjugate-pair product is rational.
        assert len(set(norm2[1:])) == 1
        z = norm2[0] - norm2[-1]
        assert z > 0 and z % (q ** (h - 1)) == 0 and z % (q**h) != 0
        if q % 4 == 3:
            assert len(set(squared[1:])) == 1
        tested += 1
    return tested


def check_characters():
    mod = 576
    units = [x for x in range(mod) if gcd(x, mod) == 1]
    for r in units:
        for s in units:
            assert ((r * r - 1) * (s * s - 1)) % mod == 0
    assert len({tuple(j * (r*r-1) % mod for r in units) for j in range(24)}) == 24
    # Exact independent finite classification at every denominator through 900:
    # gcd of the products is the square of the gcd of the individual offsets.
    for q in range(1, 901):
        g = q
        for n in range(1, q):
            if gcd(n, q) == 1:
                g = gcd(g, n*n - 1)
        assert ((g*g) % q == 0) == (576 % q == 0)
    return len(units)


def check_layers():
    primes = [p for p in range(101, 251) if prime(p)]
    degree = 4
    baseline = defaultdict(int)
    twisted = defaultdict(lambda: defaultdict(int))
    for a in combinations(primes, degree):
        s = sum(p*p for p in a)
        sign = 1
        for p in a:
            sign *= char4(p)
        baseline[s] += sign
        exponent = sum((p*p-1)//24 for p in a) % 24
        twisted[s][exponent] += sign
    assert set(baseline) == set(twisted)
    for s, counts in twisted.items():
        assert counts == {((s-degree)//24) % 24: baseline[s]}
    return len(primes), len(baseline), sum(v*v for v in baseline.values())


if __name__ == "__main__":
    print("Units used in exact multiplicativity and 24-character tests:", check_characters())
    print("All denominators 1..900 classified.")
    for q in (3, 5, 7, 11, 13):
        print(f"q={q}, all {check_minors(q)} square-column minors certified")
    n, s, energy = check_layers()
    print(f"Full signed layers, all 24 characters: primes={n}, layers={s}, energy={energy}")

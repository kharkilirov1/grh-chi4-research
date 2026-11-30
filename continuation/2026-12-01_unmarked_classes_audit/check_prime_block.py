"""Exact finite controls for PP's diagonal, orientations and cross term.

Frozen predictions: the direct distinct-prime sum equals the three-term Hilbert
identity; the increasing triangle equals minus the bridge square plus HALF the
diagonal. A far-left prime leaves the full pairing unchanged while changing each
of the two Hilbert terms. Omitting or flipping the diagonal/cross must fail.
True chi_4(p)/sqrt(p); the profile locations and the pulse are finite fixtures.
This does not examine zeros or test an infinite estimate.
"""

from fractions import Fraction as F
from hashlib import sha256
from math import gcd


def add(a, b, scale=1):
    result = a.copy()
    for d, x in b.items():
        result[d] = result.get(d, F()) + scale*x
        if not result[d]:
            del result[d]
    return result


def product(a, b):
    out = {}
    for d, x in a.items():
        for e, y in b.items():
            g = gcd(d, e)
            out = add(out, {d*e//(g*g): x*y*g})
    return out


def chi(p):
    return (0, 1, 0, -1)[p % 4]


def is_prime(p):
    return p >= 2 and all(p % k for k in range(2, p) if k*k <= p)


def dot(v, w):
    out = {}
    for t in v.keys() & w.keys():
        out = add(out, product(v[t], w[t]))
    return out


def run(loc, profile, pulse):
    primes = sorted(loc)
    assert all(is_prime(p) and p >= 5 for p in primes)
    u = {p: profile(loc[p]) for p in primes}
    assert sorted(u.values()) == [u[p] for p in primes]
    basis = {p: {p: F(chi(p), p)} for p in primes}
    norm_h = sum(v*v for v in pulse.values())

    def gram(p, q):
        shift = loc[q] - loc[p]
        return sum(v * pulse.get(t-shift, 0) for t, v in pulse.items())

    def vectors(mult):
        v = {}
        for p in primes:
            for t, x in pulse.items():
                k = loc[p] + t
                v[k] = add(v.get(k, {}), basis[p], x*mult(p))
        return v

    # Route 1: ordered sums. Off diagonal sqrt(pq) has no square part.
    full, lower, upper, count = {}, {}, {}, 0
    for p in primes:
        for q in primes:
            if gcd(3*p, 3*q) != 3:
                continue
            count += 1
            coef = -F(chi(p)*chi(q), 3*p*q)*u[p]*(1-u[q])*gram(p, q)
            term = {p*q: coef}
            full = add(full, term)
            if p < q:
                lower = add(lower, term)
            else:
                upper = add(upper, term)
    # Route 2: Hilbert products and a positive diagonal, with sqrt(p)^2=p.
    total = vectors(lambda p: F(1))
    low = vectors(lambda p: 1-u[p])
    norm, cross = dot(low, low), dot(total, low)
    diagonal = {1: norm_h * sum(u[p]*(1-u[p])/p for p in primes)}
    assert diagonal[1] > 0
    exact = add(add(add({}, norm), cross, -1), diagonal)
    assert full == add({}, exact, F(1, 3))
    # Evaluate the true bridge Gram by integrating squared centered sums over z.
    cuts = sorted({F(0), F(1), *u.values()})
    Q = {}
    for z0, z1 in zip(cuts, cuts[1:]):
        z = (z0 + z1)/2
        vec = vectors(lambda p: int(z <= u[p])-u[p])
        Q = add(Q, dot(vec, vec), z1-z0)
    literal_lower = add(add({}, diagonal, F(1, 6)), Q, -F(1, 6))
    assert lower == literal_lower and full == add(lower, upper)
    assert full and norm and cross and lower != upper
    nulls = (
        add(full, diagonal, -F(1, 3)) != full,  # retaining forbidden p=q
        add(add({}, norm, F(1, 3)), cross, -F(1, 3)) != full,  # missing correction
        add(full, diagonal, -F(2, 3)) != full,  # wrong diagonal sign
        add(full, cross, F(2, 3)) != full,  # wrong T,U sign
        upper != literal_lower,  # bridge on the wrong orientation
        lower != add({}, Q, -F(1, 6)),  # missing half-diagonal for primes
    )
    assert all(nulls)
    digest = sha256(repr(sorted(full.items())).encode("ascii")).hexdigest()[:16]
    return full, norm, cross, (count, len(full), len(nulls), digest)


def main():
    # One marked admissible pair (29,31) has opposite chi and is absent. An
    # isolated 5 is deliberately removed again in the full-pairing cutoff guard.
    assert chi(29) + chi(31) == 0
    loc = {5: -30, 11: 0, 13: 1, 17: 2, 19: 3, 23: 4, 37: 5, 41: 6, 43: 7}
    for c, sq, pulse in ((6, False, {0: 3, 1: -2, 2: 1, 4: 4, 5: -1}),
                         (7, True, {0: 2, 1: 3, 2: -4, 3: 1, 5: 2})):
        def profile(t):
            x = min(F(1), max(F(0), F(t, c)))
            return x*x if sq else x
        a = run(loc, profile, pulse)
        b = run({p: x for p, x in loc.items() if p != 5}, profile, pulse)
        assert a[0] == b[0] and a[1] != b[1] and a[2] != b[2]
        assert add(a[1], b[1], -1) == add(a[2], b[2], -1)
        print("ordered distinct, radical terms, detected sign/diagonal/orientation controls, digest:", a[3])
    print("PASS: exact finite PP pairing, bridge and separated cutoff; no spectral asymptotic")


if __name__ == "__main__":
    main()

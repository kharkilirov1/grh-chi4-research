"""Exact arithmetic checks for the two-phase weight, local peaks, and slope."""
from fractions import Fraction
from math import gcd, isqrt, lcm
from functools import lru_cache
from collections import Counter
from sympy import Poly, cyclotomic_poly, symbols

X = symbols("x")


@lru_cache(maxsize=None)
def cyclo(n):
    return Poly(cyclotomic_poly(n, X), X)


def local_maximum(q, a):
    L, M = lcm(8, q), lcm(4, q)
    w = Counter()
    unsigned = Counter()
    for r in range(1, L + 1):
        if gcd(r, L) == 1:
            j = a*r*r*(M//q)
            unsigned[j % M] += 1
            if r % 8 in (3, 5):
                j += M//4
            w[j % M] += 1

    def exact_max(weight, factor):
        diff = Counter()
        for j, x in weight.items():
            for k, y in weight.items():
                diff[(j-k) % M] += factor*x*y
        diff[0] -= sum(weight.values())**2
        poly = Poly.from_dict({(j,): v for j, v in diff.items()}, gens=(X,))
        return poly.rem(cyclo(M)).is_zero

    return exact_max(w, 2), exact_max(unsigned, 1)


def sieve(n):
    flags = bytearray([1]) * (n + 1)
    flags[:2] = b"\x00\x00"
    for p in range(2, isqrt(n)+1):
        if flags[p]:
            flags[p*p:n+1:p] = bytes((n-p*p)//p + 1)
    return flags


def certified_derivatives(R, H):
    flags = sieve(R + H)
    ns, z, zz = [0, 0], [0, 0], [0, 0]
    for p in range(R+1, R+H+1):
        if flags[p]:
            i = int(p % 8 in (3, 5))
            d = p*p-R*R
            ns[i] += 1
            z[i] += d
            zz[i] += d*d
    z = [Fraction(i, R*H) for i in z]
    zz = [Fraction(i, (R*H)**2) for i in zz]
    n = sum(ns)
    u = Fraction(ns[0]-ns[1], n)
    v = (z[0]-z[1] - u*sum(z))/n
    n2 = sum(t*t for t in ns)
    slope = (ns[1]*z[0] - ns[0]*z[1]) / n2
    assert slope == v/(1+u*u)
    assert 2*n2 == n*n*(1+u*u)
    m1_real = (ns[0]*z[0] + ns[1]*z[1]) / n2
    m2_real = (ns[0]*zz[0] + ns[1]*zz[1]) / n2
    curvature = m1_real*m1_real - slope*slope - m2_real

    def box(t, precision=10**8):
        return (t*precision).__floor__(), (t*precision).__ceil__()

    return n, box(u), box(v), box(curvature)


if __name__ == "__main__":
    for r in range(1, 576, 2):
        if r % 3 == 0:
            continue
        k = next(k for k in range(16) if r % 64 in {pow(5, k, 64), -pow(5, k, 64) % 64})
        expected = 32 if r % 8 in (3, 5) else 0
        assert (8*k + r*r - 1) % 128 == expected
    tested = 0
    for q in range(1, 81):
        for a in range(q):
            if gcd(a, q) == 1:
                got_w, got_1 = local_maximum(q, a)
                assert got_w == (48 % q == 0)
                assert got_1 == (24 % q == 0)
                tested += 1
    print(f"Exact local-maximum equalities, all {tested} reduced fractions with q<=80.")
    for R, H in [(2**16, 2**14), (2**24, 2**21)]:
        n, u, v, cur = certified_derivatives(R, H)
        print(f"R={R}, H={H}, N={n}. Integer enclosures times 1e-8:")
        print(f"u={u}, v={v}, g''(0)/(2*pi)^2={cur}")

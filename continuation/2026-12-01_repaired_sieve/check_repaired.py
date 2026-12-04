"""Finite exact checks only: Dirichlet coefficients and the signed pair packet."""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod


def fall(x, u):
    return prod(x - j for j in range(u))


@lru_cache(None)
def factorizations(v, j):
    """Ordered factorizations into j non-units, via the last divisor."""
    if j == 0:
        return int(not any(v))
    if sum(v) < j:
        return 0
    return sum(factorizations(tuple(a - b for a, b in zip(v, w)), j - 1)
               for w in product(*(range(a + 1) for a in v)) if any(w))


def raw(v, n):
    # Signed q_N with chi factored out, directly from (1-Z)^j.
    return sum((-1)**j * factorizations(v, j) for j in range(n + 1))


def check_coefficients():
    low = high = 0
    for n in range(1, 8):
        for v in product(range(5), repeat=3):
            k = sum(v)
            mu = 0 if max(v) > 1 else (-1)**k
            if k <= n:
                # Toy cap >=3 and a nontrivial Xi operating only at powers >=3.
                cap = (3, 4, 5)
                h = sum(a >= 3 for a in v)
                xi = (1 - h)**2  # all singletons and empty set allowed
                assert raw(v, n) * all(a < r for a, r in zip(v, cap)) * xi == mu
                low += 1
            if k == n + 1:
                multinomial = factorial(k) // prod(factorial(a) for a in v)
                expected = (-1)**n * (multinomial - int(max(v) <= 1))
                assert raw(v, n) == expected
                high += 1
    # On the same first high layer, square at equality vs one exponent transfer.
    assert (raw((2, 2), 3), raw((1, 3), 3)) == (-6, -4)
    assert (5**2 * 7**2 % 4, 5 * 7**3 % 4) == (1, 3)
    # exp(-width) for log sites equals min(prime)/max(prime).
    def penalty(sites):
        return Fraction(min(sites), max(sites))
    a, b = {5, 13}, {7, 11}
    assert a.isdisjoint(b) and penalty(a | b) > penalty(a) * penalty(b)
    assert [sum((1 if p % 4 == 1 else -1)*p**j for p in a | b)
            for j in range(3)] == [0, 0, 24]
    # Null twin: cap R=1 deletes a genuine linear term.
    assert raw((1,), 3) == -1 and raw((1,), 3) * int(1 < 1) == 0
    return low, high


def check_packets():
    polys = evals = 0
    for u in range(1, 6):
        for k in range(4*u, 4*u + 20, 2):
            denom = fall(k // 2, u)**2
            weights = [Fraction(fall(j, u)*fall(k-j, u), denom) for j in range(k+1)]
            assert min(weights) == 0 and max(weights) == weights[k//2] == 1
            direct = [comb(k, j)*v for j, v in enumerate(weights)]
            c = Fraction(fall(k, 2*u), denom)
            power = k - 2*u
            expanded = [c * comb(power, j-u) if u <= j <= k-u else 0
                        for j in range(k+1)]
            assert c <= 4**u and direct == expanded
            polys += 1
            for z in (Fraction(-1), Fraction(-13, 11), Fraction(-5, 7)):
                assert sum(v*z**j for j, v in enumerate(direct)) == c*z**u*(1+z)**power
                evals += 1
            # Null twins at z=-1: removing the sign or using a hard cut is visible.
            assert sum(direct) > 0
            assert sum((-1)**j*comb(k, j) for j in range(u, k-u+1)) != 0
    return polys, evals


if __name__ == "__main__":
    low, high = check_coefficients()
    polys, evals = check_packets()
    print(f"low capped coefficients={low}; first-layer coefficients={high}: exact")
    print(f"pair polynomials={polys}; signed rational evaluations={evals}: exact")
    print("null twins rejected: cap=1, unsigned packet, hard cut, diagonal equality (6 != 4)")
    print("disjoint log supports: penalty(ab)=5/13 > penalty(a)*penalty(b)=35/143")

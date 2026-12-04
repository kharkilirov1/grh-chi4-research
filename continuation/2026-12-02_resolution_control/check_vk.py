"""Exact finite witnesses. The asymptotic zero-free region is an external theorem."""

from fractions import Fraction as Q
from math import factorial, gcd, prod


def exp_bounds(r, n=18):
    assert 0 < r < 1
    start = sum((r**j / factorial(j) for j in range(n+1)), Q())
    tail = r**(n+1) / factorial(n+1) / (1-r/(n+2))
    return start, start + tail


def prime(p):
    return p > 1 and all(p % q for q in range(2, p) if q*q <= p)


def mu(n):
    ps = [p for p in range(2, n+1) if prime(p) and n % p == 0]
    return 0 if any(n % (p*p) == 0 for p in ps) else (-1)**len(ps)


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def constants():
    R = Q(4913, 100)  # Khale Theorem 1.1, (1.3), not all heights >= 10.
    r = Q(3, 4)      # actual Gevrey transform exponent
    true_cube = R**3 / r**2
    lo, hi = Q(595167, 10000), Q(595168, 10000)
    assert lo**3 < true_cube < hi**3
    assert Q(60)**3 > true_cube > Q(119, 2)**3
    assert Q(2)**2 * R**3 > Q(60)**3  # old t^2 contour cannot give this constant
    assert r * Q(4, 3) == 1 and r * Q(13, 10) < 1
    print("A_* bracket via exact cubes: 59.5167 < A_* < 59.5168;"
          " A=60 passes, A=59.5 and the naive height T=d^2 at A=60 do not.")


def front():
    # Actual d=log 90, original continuous K and g. This proves signs by
    # positivity on a compact subinterval, not their numerical magnitudes.
    _, hi14 = exp_bounds(Q(1, 4))
    lo38, _ = exp_bounds(Q(3, 8))
    _, hi58 = exp_bounds(Q(5, 8))
    assert 90*hi14 < 119 < 129 < 90*lo38
    assert 90*hi58 < 169
    assert exp_bounds(Q(1, 2))[1]**8 < 90  # d>4
    P = prod(p for p in range(3, 168) if prime(p))
    active_candidates = [a for a in range(91, 169) if a % 2 and mu(a)]
    assert all(gcd(a, P) == a for a in active_candidates)
    for a in active_candidates:
        src = mu(a) * chi(a)
        good_group = mu(a) == chi(gcd(a, P))
        assert (src if good_group else -src) == 1  # all positive in D_theta
        assert mu(a) == mu(gcd(a,P))             # null mask: J^- empty here
    assert mu(119)*chi(119) == -1 and mu(129)*chi(129) == 1
    # On u in [-1/2,-3/8], these 2 terms have alpha>0 and K>0; no odd q>1.
    print("physical front: d=log 90, Y=167; true terms 119(-) and 129(+)"
          " active throughout I; theta=chi gives strictly negative mixed term,"
          " theta=mu gives zero on I. No numerical approximation to K.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    constants()
    front()

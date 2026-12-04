"""Exact, finite checks of total valuation vs exp-letter marking. No analytic test."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod


def d_coeffs(n):
    # D(x)=exp(-sum_{j>=2} x^j/j), differentiated as a formal series.
    d = [Q(1)]
    for i in range(1, n+1):
        d.append(-sum(d[:i-1], Q(0)) / i)
    return d


def multiply(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def poly_value(poly, z):
    return sum(c*z**i for i, c in enumerate(poly))


def unmarked(m, z):
    # [x^m] (1-x)exp((1-z)x), independently of record enumeration.
    return ((1-z)**m/Q(factorial(m))
            - ((1-z)**(m-1)/Q(factorial(m-1)) if m else 0))


def c(n, k):
    return 1 - sum((-1)**j*comb(n+1, j+1)*(-j)**k for j in range(n+1))


def run():
    cap = 7
    d = d_coeffs(cap)
    tested = interp = zeros = 0
    for m in product(range(cap+1), range(5), range(3)):
        poly = [Q(1)]
        for v in m:
            # k counts exponent from exp(-zx), v-k from D. True v is fixed.
            poly = multiply(poly, [d[v-k] * (-1)**k / factorial(k) for k in range(v+1)])
        for z in (Q(0), Q(1), Q(-1), Q(-3), Q(3, 2)):
            assert poly_value(poly, z) == prod(unmarked(v, z) for v in m)
            tested += 1
        if max(m) >= 2:
            assert poly_value(poly, 1) == 0
            zeros += 1
        for n in (1, 2, 3, 5):
            left = prod(unmarked(v, Q(1)) for v in m)
            left -= sum((-1)**j * comb(n+1, j+1) *
                        prod(unmarked(v, Q(-j)) for v in m) for j in range(n+1))
            assert left == sum(c(n, k)*a for k, a in enumerate(poly))
            interp += 1
    assert d[2] == Q(-1, 2) and d[2] + Q(1, 2) == 0
    assert c(5, 6)/Q(factorial(4)) == 30
    assert all(c(5, k) == 0 for k in range(6))
    # Null twin: count solely the exp-letters as the total valuation at z=1.
    assert Q(1, factorial(2)) != unmarked(2, Q(1))
    print(f"total-valuation coefficient evaluations={tested}; "
          f"interpolation equalities={interp}; squared classes identically zero at z=1: {zeros}")
    print("wrong marker rejected: 1/2 != 0; first excess layer (N=5, m=(4,1,1)): 30")


if __name__ == "__main__":
    run()

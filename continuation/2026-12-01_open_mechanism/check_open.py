"""Exact finite witnesses: arithmetic shifts and phased Parseval aliasing.

Neither toy verifies a zero-free region, Gevrey constants, or a limit.
"""
from fractions import Fraction as F
from functools import lru_cache


def chi(n):
    return (0, 1, 0, -1)[n % 4]


@lru_cache(None)
def divisors(n):
    return [d for d in range(1, n+1) if n % d == 0]


@lru_cache(None)
def mu(n):
    if n == 1:
        return 1
    return -sum(mu(d) for d in divisors(n) if d < n)


def u(x, n):
    return min(F(1), max(F(0), n/x - 1))


def kernel(n):
    return {1: 1, 2: 2, 5: -1}.get(n, 0)


@lru_cache(None)
def H(n):
    return sum(chi(a)*kernel(n//a) for a in divisors(n))


@lru_cache(None)
def J(x, n):
    # Coefficients are multiplied by sqrt(n); both logarithmic shifts become division.
    return kernel(n) - sum(mu(a)*chi(a)*(1-u(x, a))*H(n//a) for a in divisors(n))


def arithmetic():
    wrong = [0, 0]
    checked = nonzero = 0
    for x in map(F, ("2/3", "1", "13/2", "18")):
        for n in range(1, 151):
            source = u(x, 1)*H(n)
            check = sum(chi(a)*J(x/a, n//a) for a in divisors(n))
            assert check == source
            nonzero += check != 0
            wrong[0] += sum(chi(a)*J(x, n//a) for a in divisors(n)) != source
            wrong[1] += sum(chi(a)*J(x/a, n) for a in divisors(n)) != source
            checked += 1
    assert nonzero and min(wrong) > 0
    print(f"joint shifts: {checked} exact identities, {nonzero} nonzero sources; "
          f"single-shift mutants rejected: {wrong}")


# Gaussian rationals for a length-four exact Fourier oracle.
def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def power(a, n):
    out = (F(1), F(0))
    for _ in range(n):
        out = mul(out, a)
    return out


def norm2(a):
    return a[0]**2+a[1]**2


def poly(xs, z):
    v = (F(0), F(0))
    for x in xs[::-1]:
        v = add((x, 0), mul(v, z))
    return v


def sampling():
    changed = 0
    for xs in ([1, 3, -2, 4], [1, 3, -2, 4, 7, -1, 5, 2, -3]):
        for z in [(F(1), F(0)), (F(3, 5), F(4, 5))]:
            direct = sum(norm2(poly(xs, mul(z, power((0, 1), j)))) for j in range(4))/4
            grouped = sum(norm2(poly(xs[j::4], power(z, 4))) for j in range(4))
            assert direct == grouped and direct > 0
            if len(xs) == 4:
                assert direct == sum(x*x for x in xs)
            else:
                changed += direct != sum(x*x for x in xs)
    assert changed == 2
    print("phased Parseval: 4 exact comparisons; skipping alias cross terms "
          f"rejected on {changed} overlapping inputs/cosets")


if __name__ == "__main__":
    arithmetic()
    sampling()

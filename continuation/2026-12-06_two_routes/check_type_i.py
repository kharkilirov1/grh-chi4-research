"""Exact integer checks for the truncated Vaughan identity and localization."""

from collections import Counter
from itertools import combinations
from math import comb, gcd, isqrt, prod


def divisors(n):
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            yield d
            if d != n // d:
                yield n // d


def prime_factors(n):
    result = Counter()
    for d in range(2, isqrt(n) + 1):
        while n % d == 0:
            result[d] += 1
            n //= d
    if n > 1:
        result[n] += 1
    return result


def mobius(n):
    factors = prime_factors(n)
    return 0 if max(factors.values(), default=0) > 1 else (-1) ** len(factors)


def mangoldt(n):
    factors = prime_factors(n)
    return Counter({next(iter(factors)): 1}) if len(factors) == 1 else Counter()


def add(target, source, weight):
    for prime, exponent in source.items():
        target[prime] += exponent * weight


def vaughan_terms(n, m):
    small = mangoldt(n) if n <= m else Counter()
    large = Counter()
    for a in divisors(n):
        mu = mobius(a)
        if mu == 0:
            continue
        if a <= m:
            add(small, prime_factors(n // a), mu)
        for c in divisors(n // a):
            if a <= m and c <= m:
                add(small, mangoldt(c), -mu)
            if a > m and c > m:
                add(large, mangoldt(c), mu)
    return small, large


def check_vaughan():
    count = 0
    for m in (2, 5, 9):
        for n in range(1, 801):
            small, large = vaughan_terms(n, m)
            merged = small.copy()
            add(merged, large, 1)
            assert merged == mangoldt(n)
            factors = prime_factors(n)
            if len(factors) == 2 and all(v == 1 for v in factors.values()) and min(factors) > m:
                assert large == Counter({p: -1 for p in factors})
            if len(factors) == 1 and sum(factors.values()) == 1:
                assert large == Counter()
            count += 1
    return count


def check_stationary_completion():
    # The complex exponential at alpha=-1/(8r), in units of 1/(8r) turns.
    for r in range(9, 60):
        for odd in range(1, 2*r, 2):
            sign_phase = 0 if odd % 4 == 1 else 4*r
            lhs = -odd*odd + sign_phase
            rhs = -2*r + r*r - (odd-r)**2
            assert (lhs-rhs) % (8*r) == 0


def check_fourier_oddness():
    for q in range(1, 33):
        modulus = 4*q // gcd(4, q)
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            coeff = Counter()
            for odd in range(1, modulus, 2):
                coeff[(a*odd*odd) % q] += 1 if odd % 4 == 1 else -1
            assert not any(coeff.values())


def check_newton():
    # Cayley–Newton exact arithmetic on integer real signs.
    signs = [1]*17 + [-1]*2
    previous = [1]
    for degree in range(1, len(signs)+1):
        n_times = sum((-1)**(j-1)*sum(x**j for x in signs)*previous[degree-j]
                      for j in range(1, degree+1))
        assert n_times % degree == 0
        current = n_times // degree
        assert current == sum((-1)**h*comb(2,h)*comb(17,degree-h)
                              for h in range(3) if 0 <= degree-h <= 17)
        previous.append(current)


if __name__ == "__main__":
    count = check_vaughan()
    check_stationary_completion()
    check_fourier_oddness()
    check_newton()
    print(f"PASS: {count} exact Vaughan identities, semiprime signs, stationary phases, complete sums, Newton coefficients.")

"""Exact controls for the non-initial prime exception set in G9+. Not an asymptotic test."""
from fractions import Fraction
from math import gcd, prod
import json


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def filtered(N, primes):
    # sqrt(n) times the atom at log n; multiplication by p^-1/2 cancels exactly.
    values = [chi(n) for n in range(N + 1)]
    for p in primes:
        previous = values.copy()
        for n in range(p, N + 1, p):
            values[n] -= chi(p) * previous[n // p]
    return values[1:]


def main():
    # Frozen predictions: equivalence for the entire range, a non-initial
    # selected prime is removed and a skipped prime between endpoints survives.
    base = [3, 5, 7, 11, 13, 17, 19]
    extra = [37, 131, 257, 1031]
    N = 4096
    for p in base + extra:
        assert p > 1 and all(p % k for k in range(2, 1 + int(p**0.5)))
    for k in range(len(extra) + 1):
        primes = base + extra[:k]
        got = filtered(N, primes)
        oracle = [chi(n) if gcd(n, prod(primes)) == 1 else 0 for n in range(1, N+1)]
        assert got == oracle
    no_extra = filtered(N, base)
    got = filtered(N, base + extra)
    diff = sum(a != b for a, b in zip(no_extra, got))
    assert no_extra[131 - 1] == -1 and got[131 - 1] == 0
    assert got[127 - 1] == -1 and diff > 0  # replacing the set by its hull is wrong
    # The loss in the large-m exponent in the analytic proof is 128*kappa.
    margin = Fraction(1, 2) - 128 * Fraction(1, 2**12)
    assert margin == Fraction(15, 32) and margin / 2 > Fraction(1, 8)
    assert Fraction(1, 2) - 128 * Fraction(1, 128) < 0
    return {"status": "PASSED", "N": N, "gcd_oracle_comparisons": (1 + len(extra)) * N,
            "omit_thin_primes_mismatches": diff, "selected_131": got[130],
            "unselected_127": got[126], "rankin_margin": str(margin)}


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True))

"""Finite exact checks for the sharp cutoff, signed coefficients and resonances."""
from collections import Counter
from itertools import combinations
from math import comb, isqrt


def sieve(limit):
    prime = [False, False] + [True] * (limit - 1)
    for base in range(2, isqrt(limit) + 1):
        if prime[base]:
            for multiple in range(base * base, limit + 1, base):
                prime[multiple] = False
    return [n for n, indicator in enumerate(prime) if indicator]


def chi(p):
    return 1 if p % 4 == 1 else -1


def layer_residues(primes, degree, frequencies):
    layers = [Counter({0: 1})] + [Counter() for _ in range(degree)]
    for p in primes:
        for k in range(degree, 0, -1):
            for residue, value in layers[k - 1].items():
                layers[k][(residue + frequencies(p)) % 24] += chi(p) * value
    return layers


def check():
    primes = sieve(4000)
    balanced = []
    signs = set()
    for base in range(100, 2001):
        # (p-base)^5 <= base^4 gives exactly h=4/5, with no floating point.
        window = [p for p in primes if base < p <= 2 * base and (p - base) ** 5 <= base ** 4]
        imbalance = sum(map(chi, window))
        signs.add((imbalance > 0) - (imbalance < 0))
        if imbalance == 0:
            balanced.append((base, window))
    assert signs == {-1, 0, 1}
    assert len(balanced) >= 10

    identities = 0
    changed = 0
    for base, window in balanced:
        degree = min(8, len(window))
        expected = [
            0 if k % 2 else (-1) ** (k // 2) * comb(len(window) // 2, k // 2)
            for k in range(degree + 1)
        ]
        layers = layer_residues(window, degree, lambda p: p * p)
        control = layer_residues(window, degree, lambda p: p)
        for k in range(degree + 1):
            expected_vector = [expected[k] if s == k % 24 else 0 for s in range(24)]
            assert [layers[k][s] for s in range(24)] == expected_vector
            changed += [control[k][s] for s in range(24)] != expected_vector
            identities += 1
    first_base, first = balanced[0]
    for k in range(min(4, len(first)) + 1):
        exact = Counter()
        for subset in combinations(first, k):
            value = 1
            for p in subset:
                value *= chi(p)
            exact[sum(p * p for p in subset) % 24] += value
        check_layer = layer_residues(first, k, lambda p: p * p)[k]
        assert all(exact[s] == check_layer[s] for s in range(24))
    assert changed > 0
    print(f"Integer beginnings tested: 1901; balanced windows: {len(balanced)}.")
    print(f"Exact mod-24 signed coefficient vectors checked: {identities}.")
    print(f"Control p in place of p^2 changed {changed} vectors.")
    print(f"First example: R={first_base}, N={len(first)}, I={first}.")


if __name__ == "__main__":
    check()

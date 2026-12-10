"""Exact finite checks of the local Fourier spectrum and square-sum layers."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt, prod


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def two_adic_spectrum():
    """Return squared maxima for the even characters on units mod 64.

    Squares eliminate the sign variable. For each frequency reduce |sum|^2
    in Z[z]/(z^64+1), z a primitive 128th root, without floating point.
    """
    maxima = []
    for character in range(16):
        best = 0
        for frequency in range(128):
            phases = [(frequency * pow(25, k, 128) + 8 * character * k) % 128
                      for k in range(16)]
            differences = Counter((a-b) % 128 for a in phases for b in phases)
            coeff = [differences[i] - differences[i+64] for i in range(64)]
            assert not any(coeff[1:])
            best = max(best, coeff[0])
        maxima.append(Fraction(best, 256))
    return maxima


def local_counts():
    two = two_adic_spectrum()
    assert two == [Fraction(1, 2) if a % 2 else Fraction(1) for a in range(16)]
    # Evaluate the mod-9 factor via zeta_18 and its cyclotomic polynomial.
    # The six phases have a common unit factor and form a geometric progression.
    three = []
    for character in range(6):
        successes = []
        for a in range(9):
            exps = [(3 * character * k + 2 * a * pow(4, k, 9)) % 18 for k in range(6)]
            assert all((exps[k]-exps[0]) % 18 == ((3*character+6*a)*k) % 18
                       for k in range(6))
            successes.append(len(set(exps)) == 1)
        three.append(int(any(successes)))
    assert three == [1, 0, 1, 0, 1, 0]
    return Counter((not sign) * two[a] * three[j]
                   for sign in range(2) for a in range(16) for j in range(6))


def check_layers():
    modulus = 576
    primes = [p for p in range(257, 385) if is_prime(p)]
    degree = 7
    groups = defaultdict(Counter)
    for subset in combinations(primes, degree):
        key = sum(p*p for p in subset)
        residue = prod(subset) % modulus
        assert (residue*residue - (1 + key - degree)) % modulus == 0
        groups[key][residue] += 1
    kernel = sorted(r for r in range(modulus) if (r*r) % modulus == 1)
    assert len(kernel) == 8
    assert sum(map(lambda c: sum(c.values()), groups.values())) == comb(len(primes), degree)
    collisions = Counter()
    translated = list(range(24))
    for s, counts in groups.items():
        reference = next(iter(counts))
        assert all((r * pow(reference, -1, modulus)) % modulus in kernel for r in counts)
        # Every one of the 24 twists has phase determined by s and the degree.
        assert all((j * (r*r-1-s+degree)) % modulus == 0 for r in counts for j in translated)
        for r, nr in counts.items():
            for t, nt in counts.items():
                collisions[(r * pow(t, -1, modulus)) % modulus] += nr * nt
    total = sum(sum(c.values())**2 for c in groups.values())
    assert set(collisions) <= set(kernel) and sum(collisions.values()) == total
    signed = sum((1 if k % 4 == 1 else -1)*n for k, n in collisions.items())
    direct = sum(sum((1 if r % 4 == 1 else -1)*v for r, v in c.items())**2
                 for c in groups.values())
    assert signed == direct
    third_bit = sum((1 if k % 64 in (1, 63) else -1)*n for k,n in collisions.items())
    assert third_bit >= 0
    print('finite window (256,384], m=7, primes:', len(primes))
    print('subsets:', comb(len(primes), degree), 'occupied layers:', len(groups))
    print('roots of 1 mod 576:', kernel)
    print('pair counts by quotient:', [collisions[k] for k in kernel])
    print('unsigned energy:', total, 'chi4 energy:', signed, 'remaining binary component:', third_bit)


if __name__ == '__main__':
    maxima = local_counts()
    assert maxima == {Fraction(1): 24, Fraction(1, 2): 24, Fraction(0): 144}
    print('exact counts by squared Fourier maximum:', maxima)
    check_layers()
    print('PASS')

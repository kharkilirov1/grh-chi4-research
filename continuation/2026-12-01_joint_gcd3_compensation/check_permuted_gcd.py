"""Finite exact check of (A3)'s divisibility algebra, not of its contours."""
from collections import Counter
from itertools import product
from math import gcd, prod


def main():
    primes = (5, 7, 11, 13, 17, 19, 23)
    image = (23, 17, 5, 13, 7, 11, 19)  # four-cycle, transposition, fixed point
    phi = dict(zip(primes, image))
    inverse = {q: p for p, q in phi.items()}
    assert set(primes) == set(image) and phi != inverse
    chi = lambda p: 1 if p % 4 == 1 else -1
    # Three local weights at s1=1,s2=2 times common denominator p^2.
    terms = {p: (p*p, -chi(p)*p, -chi(p)) for p in primes}
    target = Counter()
    for choices in product(range(3), repeat=len(primes)):
        r_phi = prod(phi[p] for p, s in zip(primes, choices) if s == 1)
        w = prod(p for p, s in zip(primes, choices) if s == 2)
        target[gcd(r_phi, w)] += prod(terms[p][s] for p, s in zip(primes, choices))
    divisors = {prod(p for p, use in zip(primes, bits) if use):
                {p for p, use in zip(primes, bits) if use}
                for bits in product((0, 1), repeat=len(primes))}

    def inversion(preimage, reject_overlap):
        forced = {}
        for k, right in divisors.items():
            left = {preimage[p] for p in right}
            if reject_overlap and left & right:
                forced[k] = 0
                continue
            forced[k] = prod(terms[p][1] if p in left else
                             terms[p][2] if p in right else sum(terms[p])
                             for p in primes)
        return {g: sum((-1)**(len(divisors[k])-len(factors))*value
                       for k, value in forced.items() if k % g == 0)
                for g, factors in divisors.items()}

    correct = inversion(inverse, True)
    assert all(a == target[g] for g, a in correct.items())
    # A fixed point cannot divide gcd(phi(r),w) on disjoint supports.
    assert target[13] == 0 and target[5] != 0
    bad_orientation = inversion(phi, True)
    bad_overlap = inversion(inverse, False)
    counts = [sum(a != target[g] for g, a in mutant.items())
              for mutant in (bad_orientation, bad_overlap)]
    assert min(counts) > 0
    print(f"permuted gcd: {3**len(primes)} states, {len(correct)} exact "
          f"indicator coefficients, {sum(bool(a) for a in correct.values())} nonzero")
    print(f"rejected forward-for-inverse and overlap mutants: {counts}")


if __name__ == "__main__":
    main()

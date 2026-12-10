"""Exact finite checks for the moment and interval-cover arguments."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt


def divisors(n):
    return 2 * sum(n % i == 0 for i in range(1, isqrt(n) + 1)) - (isqrt(n) ** 2 == n)


def check_interval(start, width, weights):
    atoms = [(j, weight) for j, weight in enumerate(weights, start=0) if weight]
    counts = defaultdict(list)
    signed = Counter()
    for triple in product(atoms, repeat=3):
        a, b, c = [j for j, _ in triple]
        total = a + b + c
        squares = a * a + b * b + c * c
        s = 3 * start * start + 2 * start * total + squares
        counts[(s, total)].append((a, b, c))
        signed[s] += triple[0][1] * triple[1][1] * triple[2][1]
        norm = (a-b)**2 + (a-b)*(b-c) + (b-c)**2
        assert 3*squares - total**2 == 2*norm
    grouped = defaultdict(list)
    for (s, total), triples in counts.items():
        a, b, c = triples[0]
        norm = (a-b)**2 + (a-b)*(b-c) + (b-c)**2
        assert len(triples) <= (1 if not norm else 6 * divisors(norm))
        grouped[s].append(total)
    for totals in grouped.values():
        assert max(totals) - min(totals) <= 3 * (width-1)**2 // (2*start)
    mass = sum(value * value for value in signed.values())
    unsigned = Counter()
    for (s, _), triples in counts.items():
        unsigned[s] += len(triples)
    assert mass <= sum(v*v for v in unsigned.values())
    return len(counts), mass


def exponent_test():
    for k in range(1, 50):
        b = Fraction(k, 100)
        h = 1 - b/2
        target = Fraction(1,2) + b/4
        branch4 = lambda x: (2 + 2*h - 4*x)/(1+h)
        branch6 = lambda x: (1 + 5*h - 6*x)/(1+h)
        assert branch4(target) == (2-2*b)/(2-b/2)
        assert branch4(target) <= branch6(target)
        assert branch6(h) == b/(4-b) <= branch4(h)
        assert h + 2*(b/4) == 1
        moving6 = (1 + 5*h - 6*h)/(2-h)
        moving4 = (2 + 2*h - 4*target)/(2-h)
        assert moving6 == b/(2+b)
        assert (moving4 < 1) == (b > Fraction(2,5))


def check_dyadic():
    # Every integer interval has a disjoint cover by at most two cells per level.
    count = 0
    for n in [8, 16, 32, 64]:
        for lo in range(n):
            for hi in range(lo+1, n+1):
                parts = []
                def traverse(a, size):
                    if a >= hi or a+size <= lo:
                        return
                    if lo <= a and a+size <= hi:
                        parts.append((a, size))
                        return
                    traverse(a, size//2)
                    traverse(a+size//2, size//2)
                traverse(0,n)
                assert [j for a,size in parts for j in range(a,a+size)] == list(range(lo,hi))
                assert max(Counter(size for _,size in parts).values()) <= 2
                count += 1
    return count



def integer_root(n, d):
    lo, hi = 0, 1
    while hi**d <= n:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**d <= n:
            lo = mid
        else:
            hi = mid
    return lo


def check_moving_windows():
    count = 0
    for r in range(4000, 7000, 11):
        right = r + integer_root(r**4, 5)
        for d in range(-22, 23):
            v = r+d
            right2 = v + integer_root(v**4, 5)
            changed = abs(d) + abs(right-right2)
            assert changed <= 3*abs(d)+4
            drift = abs(Fraction(1, 8*r)-Fraction(1, 8*v))
            assert drift == Fraction(abs(d), 8*r*v)
            count += 1
    return count


if __name__ == "__main__":
    total_classes = 0
    for u, width in [(16, 18), (40, 20), (120, 16), (210, 22)]:
        dense = [(-1)**((u+j)//2) if (u+j) % 2 else 0 for j in range(width)]
        jagged = [(-1)**((u+j)%7) if (u+j)%5 else 0 for j in range(width)]
        for weights in [dense, jagged, [1]*width]:
            classes, mass = check_interval(u, width, weights)
            total_classes += classes
    exponent_test()
    print("Exact stationary-drift and endpoint comparisons:", check_moving_windows())
    print("Exact triple sum and Eisenstein norm classes:", total_classes)
    print("Exact dyadic covers:", check_dyadic())
    print("Spectrum identities on 49 rational parameter sets: PASSED")

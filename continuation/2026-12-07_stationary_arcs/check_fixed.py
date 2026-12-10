"""Exact finite checks for the fixed irrational frequency and paired prime masks."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import factorial, gcd, isqrt, prod

def primes_in_window(start, width):
    top = start + width
    sieve = bytearray([1]) * (top + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(top) + 1):
        if sieve[p]:
            length = (top - p*p) // p + 1
            sieve[p*p:top+1:p] = bytes(length)
    return [n for n in range(start + 1, top + 1) if sieve[n]]


def sign(p):
    return 1 if p % 4 == 1 else -1


def phase_bin(p, bins):
    return isqrt(2 * (bins * p*p)**2) % bins


def split_pairs(primes, modulus, budget_divisor):
    by_residue = defaultdict(list)
    for p in primes:
        assert gcd(p, modulus) == 1
        by_residue[p % modulus].append(p)
    reserved, retained = [], []
    for r in range(1, modulus, 4):
        plus, minus = by_residue[r], by_residue[-r % modulus]
        t = min(len(plus), len(minus)) // budget_divisor
        plus_marked = [p for p in plus if phase_bin(p, 32) < 7 or phase_bin(p, 32) >= 25][:t]
        minus_marked = [p for p in minus if 9 <= phase_bin(p, 32) < 23][:t]
        assert len(plus_marked) == len(minus_marked) == t
        reserved.extend(zip(plus_marked, minus_marked))
        plus_out, minus_out = set(plus_marked), set(minus_marked)
        retained.extend(zip((p for p in plus if p not in plus_out),
                            (p for p in minus if p not in minus_out)))
    return reserved, retained


def real_part_enclosure(primes, bins=512):
    # Archimedes, 223/71 < pi < 22/7. The signed cosine enclosure
    # includes replacement of pi, bin width and a Taylor remainder.
    pi_hi = Fraction(22, 7)
    pi_lo = Fraction(223, 71)
    counts = Counter()
    for p in primes:
        counts[phase_bin(p, bins)] += sign(p)
    midpoint_sum = Fraction(0)
    for j, signed_count in counts.items():
        t = Fraction(j, bins)
        if t > Fraction(1, 2):
            t -= 1
        x = 2 * pi_hi * t
        poly = sum((-1)**k * x**(2*k)/factorial(2*k) for k in range(9))
        midpoint_sum += signed_count * poly
    error_per_bin = pi_hi - pi_lo + 2*pi_hi/bins + pi_hi**18/factorial(18)
    error = error_per_bin * sum(abs(v) for v in counts.values())
    # Bin-width error is individual, not proportional to its net signed count.
    error += 2*pi_hi/bins * (len(primes) - sum(abs(v) for v in counts.values()))
    return midpoint_sum - error, midpoint_sum + error


def folded_coefficients(primes, degree, d):
    sums = Counter()
    for group in combinations(primes, degree):
        sums[sum(p*p for p in group) % d] += prod(sign(p) for p in group)
    return sums


def main():
    R, H, modulus = 1_000_000, 125_000, 24
    primes = primes_in_window(R, H)
    reserved, kept = split_pairs(primes, modulus, budget_divisor=11)
    mask = sorted(p for pair in kept for p in pair)
    assert all((p+q) % modulus == 0 and sign(p) == -sign(q) for p,q in kept)
    small_pairs = kept[::max(1, len(kept)//12)][:12]
    small_mask = sorted(p for pair in small_pairs for p in pair)
    for d in range(1, modulus+1):
        if modulus % d:
            continue
        for j in [1, 3]:
            assert all(v == 0 for v in folded_coefficients(small_mask, j, d).values())
        actual = folded_coefficients(small_mask, 2, d)
        predicted = Counter((2*p*p) % d for p,q in small_pairs)
        assert all(actual[r] == -predicted[r] for r in range(d))
    low, high = real_part_enclosure(mask)
    assert high < -100
    unpaired = len(primes) - 2*(len(reserved) + len(kept))
    print(f"R={R}, H={H}, modulus={modulus}, primes={len(primes)}, kept={len(mask)}")
    print(f"reserved_pairs={len(reserved)}, remaining_unpaired={unpaired}")
    print(f"certified real part at sqrt(2): [{low.numerator//low.denominator},"
          f" {-((-high.numerator)//high.denominator)}]")
    print("integer phase bins and coefficient identities at all divisors of 24: passed")


if __name__ == "__main__":
    main()

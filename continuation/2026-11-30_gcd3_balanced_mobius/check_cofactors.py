"""Exact finite checks of the cofactor identities; no asymptotic or GRH claim."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt, prod


def require(ok, message):
    if not ok:
        raise AssertionError(message)


@cache
def divisors(n):
    small = [j for j in range(1, isqrt(n) + 1) if n % j == 0]
    return tuple(small + [n // j for j in reversed(small) if j * j != n])


@cache
def mu(n):
    # Independent square-factor and divisor-parity oracle (positive n only).
    primes = [p for p in divisors(n) if p > 1 and len(divisors(p)) == 2]
    return 0 if any(n % (p * p) == 0 for p in primes) else (-1) ** len(primes)


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def mobchi(n):
    return mu(n) * chi(n)


def layer(a, b):
    g = gcd(a, b)
    # The omission of the second indicator is intentional ONLY in naive.
    exact = naive = 0
    for h in divisors(g):
        if gcd(h, 6) == 1:
            naive += mu(h) * (g % (3 * h) == 0)
            exact += mu(h) * (int(g % (3 * h) == 0) - int(g % (9 * h) == 0))
    return exact, naive


def local_specs(p, exponent):
    result = Counter()
    if exponent == 1:
        for bits in product((0, 1), repeat=3):
            if sum(bits):
                result[tuple(p**x for x in bits)] += (-1)**(sum(bits) + 1)
    else:
        require((p, exponent) == (3, 2), "unexpected squared prime")
        for vals in product(range(3), repeat=3):
            if sum(vals) < 2:
                continue
            choices = [
                [(p**t, 1), (p**(t + 1), -1)] if t < 2 else [(p**2, 1)]
                for t in vals
            ]
            for row in product(*choices):
                result[tuple(v for v, _ in row)] += prod(s for _, s in row)
    return {mask: coeff for mask, coeff in result.items() if coeff}


def mask_sum(specs, values):
    return sum(c for m, c in specs.items() if all(x % y == 0 for x, y in zip(values, m)))


def check_masks():
    count = 0
    axes = (1, 3, 5, 7, 9, 15, 21, 25, 27, 35, 45, 81)
    for k, factors in ((3, [(3, 1)]), (9, [(3, 2)]), (15, [(3, 1), (5, 1)]),
                       (45, [(3, 2), (5, 1)])):
        parts = [local_specs(p, e) for p, e in factors]
        for choices in product(*(p.keys() for p in parts)):
            require(prod(prod(z) for z in choices) % k == 0, "mask dropped a required power")
        for values in product(axes, repeat=3):
            val = prod(mask_sum(z, values) for z in parts)
            require(val == int(prod(values) % k == 0), "bad local mask")
            count += 1
    print(f"local_masks: k=3,9,15,45 triples_checked={count}")


def check_character():
    count, peak = 0, 0
    for ell in range(1, 32, 2):
        for lo in range(1, 65):
            acc = 0
            for hi in range(lo, 97):
                if hi % ell == 0:
                    acc += chi(hi)
                peak = max(peak, abs(acc))
                require(abs(acc) <= 1, "partial chi sum exceeds its bound")
                count += 1
    print(f"sharp_chi_intervals: checks={count} max_abs={peak}")


@cache
def split_s(n):
    # Test prime set {3}. The proof handles its specified growing set of primes.
    s = 1
    while n % 3 == 0:
        s *= 3
        n //= 3
    return s, n


@cache
def w(a, u):
    # Exact continuous rational cutoff for this FINITE symmetry test; no derivative test.
    sa, ra = split_s(a)
    if sa > 40:
        return Fraction(0)
    _, ru = split_s(u)
    t = Fraction(ru * ru, ra)
    c = Fraction(9, 10)
    left, right = max(0, t - c), max(0, 1 / t - c)
    return Fraction(left, left + right)


def coefficient_checks():
    Y, D, P = 160, 40, 3
    numbers = range(165, 501, 2)
    require(3**2 * P <= D and 500 * D * 10 < 9 * Y**2, "fixture lacks guard")
    table, low_count, nontrivial, one_weight_fail, lost_sign_fail = {}, 0, 0, 0, 0
    for a in numbers:
        total = short = 0
        kept = null1 = null2 = mutant_null = Fraction(0)
        for u in divisors(a):
            if u > Y or not mobchi(u):
                continue
            for v in divisors(a // u):
                if v > Y or not mobchi(v):
                    continue
                q = a // u // v
                term = mobchi(u) * mobchi(v) * chi(q)
                w1, w2 = w(a, u), w(a, v)
                for j, wj in ((u, w1), (v, w2)):
                    require(not wj or 1 < a // j <= Y, "incomplete divisor row")
                g = 1 - w1 - w2
                require(0 <= g <= 1, "weight out of [0,1]")
                total += term
                kept += term * g
                null1 += term * w1
                null2 += term * w2
                mutant_null += abs(mu(u)) * chi(u) * abs(mu(v)) * chi(v) * chi(q) * w1
                if q <= P:
                    require(g == 0, "short cofactor survived the compensated cutoff")
                    short += term
                    low_count += 1
                    one_weight_fail += 1 - w1 != 0
        require(total == kept == -mobchi(a), "split coefficient mismatch")
        require(null1 == null2 == 0, "a complete row did not cancel")
        nontrivial += short != 0
        lost_sign_fail += mutant_null != 0
        table[a] = (total, kept, short)
    require(nontrivial and one_weight_fail and lost_sign_fail, "mutations not exposed")
    require(table[165] == (1, 1, -2), "known-answer witness changed")
    print(f"coefficient_rows: n={len(table)} short_factorizations={low_count} "
          f"raw_short_nonzero_rows={nontrivial}")
    print(f"mutations: one_side_filter_short_survivors={one_weight_fail} "
          f"unsigned_mobius_bad_rows={lost_sign_fail}")
    print(f"n=165: full={table[165][0]} retained={table[165][1]} "
          f"raw_q_le_3={table[165][2]} compensated_removed=0")
    return table


def check_layer(table):
    naive_fail = exact_nonzero = 0
    original = expanded = Fraction(0)
    for a, (ta, ga, _) in table.items():
        for b, (tb, gb, _) in table.items():
            exact, naive = layer(a, b)
            require(exact == int(gcd(a, b) == 3), "bad exact-gcd inversion")
            naive_fail += naive != exact
            exact_nonzero += bool(exact)
            weight = ((7 * a + 23 * b + (a - b)**2) % 19) - 9
            original += weight * int(gcd(a, b) == 3) * mobchi(a) * mobchi(b)
            expanded += weight * exact * ga * gb
    require(original == expanded != 0, "two-sided weighted reconstruction failed")
    # Each side has a nonzero balanced factorization with q=q'=1.
    a, b = 3 * 15, 3 * 21
    require(mobchi(3)**2 * mobchi(15) * mobchi(21) and layer(a, b) == (0, 1),
            "omitted 9 was not exposed at split tuples")
    require(naive_fail > 0, "9 mutation never engaged")
    print(f"gcd_pairs: checked={len(table)**2} exact3_pairs={exact_nonzero} "
          f"omit_9_bad_pairs={naive_fail} weighted_totals={original},{expanded}")
    print("gcd=9 witness: (u1,u2,q)=(3,15,1) (v1,v2,q')=(3,21,1) exact=0 omit_9=1")


if __name__ == "__main__":
    check_masks()
    check_character()
    check_layer(coefficient_checks())
    print("PASS: finite arithmetic identities and negative controls only")


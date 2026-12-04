"""Exact finite checks only. No asymptotic, analytic-kernel or GRH certificate.

Frozen witnesses: 3^8 admissible assignments; all signed mixed-record
coefficients equal the normalized block expansion at (s1,s2)=(1,2);
l1 is taken AFTER summation in each record. Both illegal mutants must fail.
Negative-node interpolation must annihilate both low strips, not the pair
of primes taken on its own. All calculations use integers or Fraction.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, prod


MARKED = (5, 7)
BLOCKS = ((11, 13, 17), (19, 23, 29))
BASE = (2, 5)  # stand-ins for P_B^h; same exponent min(|U_B|,|V_B|)
P = MARKED + sum(BLOCKS, ())
EMPTY = ((), ())


def subsets(seq):
    return tuple(v for k in range(len(seq) + 1) for v in combinations(seq, k))


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def mobius_character(n):
    """Factor n itself (direct route does not obtain M by Euler summation)."""
    r, mu = n, 1
    for p in P:
        if r % p == 0:
            r //= p
            if r % p == 0:
                return 0
            mu = -mu
    assert r == 1
    return mu * chi(n)


def retain(st):
    # Non-product toy cutoff, used only in the interpolation observable.
    return F({1: 7, 5: 6, 7: 4, 35: 1}[st], 7)


def u(n):
    return F(min(4, (n.bit_length()-1)//5), 4)


def direct():
    nums = [prod(v) for v in subsets(P)]
    facts = {n: (mobius_character(n), u(n)) for n in nums}
    grouped, classes = defaultdict(F), defaultdict(F)
    states = overlap = singletons = 0
    for m in nums:
        for n in nums:
            if gcd(3*m, 3*n) != 3:
                overlap += 1
                continue
            states += 1
            rec, k, l = [], 0, 0
            for block in BLOCKS:
                a = tuple(p for p in block if m % p == 0)
                b = tuple(p for p in block if n % p == 0)
                k, l = k+len(a), l+len(b)
                singletons += bool(a) != bool(b)
                rec.append((a, b) if a and b else EMPTY)
            mm, um = facts[m]
            mn, un = facts[n]
            val = F(mm*mn, m*n*n)
            grouped[tuple(rec)] += val
            st = prod(p for p in MARKED if (m*n) % p == 0)
            # Rational symmetric dyadic ratio-window, not the analytic A.
            gram = F(2 if max(m, n) <= 8*min(m, n) else 1, 2)
            classes[k, l] -= val * um*(1-un)*gram*retain(st)/3
    assert states == 3**len(P) and overlap > 0 and singletons > 0
    return dict(grouped), dict(classes), states


def x(p):
    return F(-chi(p), p)


def y(p):
    return F(-chi(p), p*p)


def block_expansion(block, mutant=None):
    """Independent local Euler multiplication; each prime has three states."""
    tab = {EMPTY: F(1)}
    for p in block:
        fresh = defaultdict(F)
        for (a, b), v in tab.items():
            fresh[a, b] += v
            fresh[a+(p,), b] += v*x(p)
            fresh[a, b+(p,)] += v*y(p)
            if mutant == "shared":
                fresh[a+(p,), b+(p,)] += v*x(p)*y(p)
        tab = fresh
    f1 = prod(1+x(p)+y(p) for p in block)
    assert f1 > 0
    normed = defaultdict(F)
    for (a, b), val in tab.items():
        key = (a, b) if ((a and b) or mutant == "singletons") else EMPTY
        normed[key] += val/f1
    if mutant is None:
        assert sum(normed.values()) == 1
        # Nonmixing states may use several primes, all on one side.
        clean = prod(1+x(p) for p in block) + prod(1+y(p) for p in block)-1
        assert normed[EMPTY] == clean/f1
    return f1, dict(normed)


def weight(record):
    return prod(base**min(len(a), len(b)) for base, (a, b) in zip(BASE, record))


def expanded(mutant=None):
    # Marked primes are not recorded; their scalar is not a coprime-free
    # tensor product of the two axes.
    scalar = prod(1+x(p)+y(p) for p in MARKED)
    out, local_l1 = {(): F(1)}, F(1)
    for base, block in zip(BASE, BLOCKS):
        f1, table = block_expansion(block, mutant)
        scalar *= f1
        local_l1 *= sum(abs(v)*base**min(len(a), len(b))
                        for (a, b), v in table.items())
        out = {prefix+(label,): old*v for prefix, old in out.items()
               for label, v in table.items()}
    return {label: v*scalar for label, v in out.items()}, abs(scalar)*local_l1


def lagrange(L, k):
    return sum((-1)**j * comb(L+1, j+1)*(-j)**k for j in range(L+1))


def poly(table, a, b):
    return sum(c*a**k*b**l for (k, l), c in table.items())


def check_filter(table):
    L = 2
    nodes = [(-j, (-1)**j*comb(L+1, j+1)) for j in range(L+1)]
    high = lambda k: 1-lagrange(L, k)
    assert [high(k) for k in range(7)] == [0, 0, 0, 6, -12, 30, -60]
    first = sum(w*poly(table, a, 1) for a, w in nodes)
    second = sum(w*poly(table, 1, a) for a, w in nodes)
    cross = sum(w*v*poly(table, a, b) for a, w in nodes for b, v in nodes)
    budget = first + second - cross
    total = poly(table, 1, 1)
    residual = sum(v*high(k)*high(l) for (k, l), v in table.items())
    low = sum(v for (k, l), v in table.items() if min(k, l) <= L)
    assert residual == total-budget != 0
    assert all(high(k)*high(l) == 0 for k, l in table if min(k, l) <= L)
    assert low != budget and low != 0  # signed counterweight is necessary
    # Independent model: all negative node measurements vanish, but P(1,1)=1.
    n = [F(1)]
    for j in range(L+1):
        nxt = [F(0)]*(len(n)+1)
        for k, v in enumerate(n):
            nxt[k] += v*F(j, j+1)
            nxt[k+1] += v*F(1, j+1)
        n = nxt
    null = {(k, l): a*b for k, a in enumerate(n) for l, b in enumerate(n) if a*b}
    assert max(k+l for k, l in null) == 2*(L+1)
    assert poly(null, 1, 1) == 1
    assert all(poly(null, a, b) == poly(null, b, a) == 0
               for a, _ in nodes for b in range(-L-2, L+3))
    assert sum(v*high(k)*high(l) for (k, l), v in null.items()) == 1
    return residual


def main():
    direct_table, classes, states = direct()
    block_table, predicted_l1 = expanded()
    assert direct_table == block_table
    actual_l1 = sum(abs(v)*weight(r) for r, v in direct_table.items())
    assert actual_l1 == predicted_l1
    assert actual_l1 != abs(sum(v*weight(r) for r, v in direct_table.items()))
    print(f"exact mixed records: {states} legal states; {len(block_table)} records;"
          f" weighted l1 = {actual_l1}")
    for bad in ("singletons", "shared"):
        broken, _ = expanded(bad)
        differences = sum(direct_table.get(key, 0) != broken.get(key, 0)
                          for key in direct_table.keys() | broken.keys())
        assert differences > 0
        print(f"rejected {bad} mutant: {differences} different record coefficients")
    residual = check_filter(classes)
    print(f"exact Lagrange/high-pass and null polynomial: PASS; toy residual = {residual}")


if __name__ == "__main__":
    main()

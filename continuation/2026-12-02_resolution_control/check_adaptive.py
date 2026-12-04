"""Exact finite tree vs divisor Euler algebra; no floating point, no GRH."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)


def walk(tree, b):
    route = []
    while not isinstance(tree, int):
        p, no, yes = tree
        assert p not in route
        route.append(p)
        tree = yes if b % p == 0 else no
    return tree, tuple(route)


def leaves(t, sign=chi, e=1, var=1, pr=1):
    if isinstance(t, int):
        yield t, e, var, pr
        return
    p, no, yes = t
    w = F(sign(p), p)
    r = F(1, p)
    vl = (1+r)/abs(1+w)
    yield from leaves(no, sign, e/(1+w), var*vl, pr/(1+r))
    yield from leaves(yes, sign, e*w/(1+w), var*vl, pr*r/(1+r))


def oracle(P, t, sign=chi):
    total = 0
    for bits in product((0, 1), repeat=len(P)):
        b = prod(p for p, on in zip(P, bits) if on)
        s = prod(sign(p) for p, on in zip(P, bits) if on)
        total += walk(t, b)[0] * F(s, b)
    return total / prod(1+F(sign(p), p) for p in P)


if __name__ == '__main__':
    tree = (5, (3, (13, 1, -1), (7, -1, 1)),
            (1009, (19, 1, -1), (11, -1, 1)))
    primes = (3, 5, 7, 11, 13, 19, 1009)
    vals = list(leaves(tree))
    assert len(vals) == 8 and sum(t[3] for t in vals) == 1
    assert all(abs(e) == var*pr for _, e, var, pr in vals)
    actual = sum(t*e for t, e, _, _ in vals)
    assert actual == oracle(primes, tree)
    assert walk(tree, 5)[0] != walk(tree, 5*1009)[0]
    assert actual != oracle(primes, tree, lambda _: 1)
    root_stop = (5, tree[1], 1)
    assert actual != oracle(primes, root_stop)
    print('adaptive: depth 3, union 7 including 1009; 128 true-label products; '
          f'leaf/direct symbol = {actual}; forgetting branch changes it')

    # Independent optimization by finite dynamic programming. Real s=1:
    # extrema of signed weight over possible subsequent strategies, no
    # presumption of parity or of nonadaptive optimality.
    from functools import lru_cache
    @lru_cache(None)
    def best(rest, k):
        out = F(1)
        if k:
            for p in rest:
                child = tuple(q for q in rest if q != p)
                q = F(chi(p), p)
                lo = -best(child, k-1)
                hi = -lo
                out = max(out, max((n+q*y)/(1+q)
                                   for n in (lo, hi) for y in (lo, hi)))
        return out
    for k in range(5):
        targets = tuple(p for p in primes if chi(p) < 0)[:k]
        val = prod((F(p+1, p-1) for p in targets), start=F(1))
        assert best(primes, k) == val
    assert best(primes, 3) == F(16, 5)
    # All additive linear prices: bound by thresholding/clipping, not by
    # forbidding oversized questions. Synthetic rational cosines for this
    # convex inequality only. The real test above used the actual chi.
    r = {p:F(1,p) for p in primes}
    c = {p:chi(p)*F((p % 7)-3, 3) for p in primes}
    tau = F(2, 11)
    upper = 3*tau + sum((1-c[p])*max(2*r[p]-tau, 0)/2 for p in primes)
    for s in combinations(primes, 3):
        assert sum(r[p]*(1-c[p]) for p in s) <= upper
    print('real-symbol optimum, depths 0..4: adaptive DP = inert-prime parity; '
          'k=3 gives 16/5; 35 clipping inequalities verified')

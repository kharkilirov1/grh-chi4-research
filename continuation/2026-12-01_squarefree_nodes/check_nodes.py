"""Exact finite checks only. Run: python path/to/check_nodes.py"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, gcd, prod


def chi(p):
    return 1 if p % 4 == 1 else -1


def lam(n, j):
    return (-1)**j * comb(n+1, j+1)


def interp(n, k):
    return 1 - sum(lam(n, j) * (-j)**k for j in range(n+1))


def check_gcd():
    primes = (5, 7, 11, 13, 17, 19, 23, 29)
    small = {5, 7}
    integers = [(prod(ps), ps) for size in range(len(primes)+1)
                for ps in combinations(primes, size)]
    cases = ((1, -2, 0, 1), (-1, 1, 1, 0), (0, -2, 0, 0), (-2, -1, 1, 1))
    witnesses = 0
    for z, w, v1, v2 in cases:
        def enum_coef(ps, s, v, node):
            r = prod(p for p in ps if p not in small)
            count = sum(p not in small for p in ps)
            return Q(prod(-chi(p) for p in ps) * node**count,
                     prod(ps)**s * r**v)
        ax = [(n, enum_coef(ps, 1, v1, z)) for n, ps in integers]
        bx = [(n, enum_coef(ps, 2, v2, w)) for n, ps in integers]
        direct = sum(a*b for m, a in ax for n, b in bx if gcd(3*m, 3*n) == 3)
        def local(p, s, v, node):
            return Q(chi(p) * (1 if p in small else node),
                     p**(s+(0 if p in small else v)))
        xy = [(local(p, 1, v1, z), local(p, 2, v2, w)) for p in primes]
        joint = prod(1-x-y for x, y in xy)
        independent = prod((1-x)*(1-y) for x, y in xy)
        restored = independent * prod(1-x*y/((1-x)*(1-y)) for x, y in xy)
        assert direct == joint == restored and independent != direct
        if z == 1 and w == -2:
            wrong = prod(1-local(p, 1, v1, z)-local(p, 2, v2, -w) for p in primes)
            assert wrong != direct
        witnesses += 1
    return witnesses


def check_interpolation():
    for n in range(1, 9):
        assert [interp(n, k) for k in range(n+1)] == [0]*(n+1)
        assert interp(n, n+1) == factorial(n+1)
        for k in range(n+1, 28):
            assert (-1)**(k-n-1) * interp(n, k) >= 0
    n = 1
    def b(k, g):
        nodes = sum(lam(n, j)*(-j)**k for j in range(n+1))
        return nodes + g - g*nodes
    # 11*13 and 17*19: actual disjoint rough supports, two letters per axis.
    x, y = (interp(n, 2)*(1-u) for u in (Q(1,4), Q(1,3)))
    a, b1 = b(2,Q(1,4)), b(2,Q(1,3))
    assert 1-x*y == a+b1-a*b1 == -1
    assert x*y == 2  # replacing the weight by its support is a detectable error.


def check_power_marks():
    order = 9
    def mul(a, b):
        return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(order+1)]
    cases = 0
    for node in (Q(-2), Q(-1), Q(0), Q(1), Q(2,3)):
        for sign in (-1, 1):
            y = -node*sign
            pos = [y**j/factorial(j) for j in range(order+1)]
            neg = [(-y)**j/factorial(j) for j in range(order+1)]
            lin = [Q(1), y] + [Q(0)]*(order-1)
            high = mul(lin, neg)
            assert high[0:2] == [1,0] and mul(high,pos) == lin
            for a in (0, 2, 3, 6):
                for threshold in (2, 3, 5):
                    target = [pos[j] if j+a >= threshold else Q(0)
                              for j in range(order+1)]
                    multiplier = mul(neg, target)
                    assert mul(multiplier, pos) == target
                    if a == 2 and threshold == 5:
                        assert target[0] != pos[0]  # p|a alone is NOT sufficient.
                    cases += 1
    for q in range(15):
        for j in range(1, 8):
            h = sum((-1)**i*comb(q,i) for i in range(min(j,q)+1))
            want = 1 if q == 0 else (0 if q <= j else (-1)**j*comb(q-1,j))
            assert h == want
    assert sum((-1)**i*comb(4,i) for i in range(3)) == 3 != 1
    return cases


def check_runs():
    # Select actual subsets first, THEN compare against the product of run weights.
    caps = (1, 1, 2)
    runs = ({0, 1, 2}, {3, 4}, {5, 6, 7})
    selected = []
    for mask in range(256):
        s = {i for i in range(8) if mask >> i & 1}
        if all(len(s & t) <= j for t, j in zip(runs, caps)):
            selected.append(s)
    def h(q, j):
        return 1 if not q else (0 if 0 < q <= j else (-1)**j*comb(q-1,j))
    for hot_mask in range(256):
        hot = {i for i in range(8) if hot_mask >> i & 1}
        direct = sum((-1)**len(s) for s in selected if s <= hot)
        assert direct == prod(h(len(hot & t), j) for t, j in zip(runs, caps))
    # Two hot in the first run and one in the second: first survives, second kills.
    assert h(2,1)*h(1,1) == 0 != h(3,1)
    return 256


if __name__ == "__main__":
    g = check_gcd()
    check_interpolation()
    p = check_power_marks()
    runs = check_runs()
    print(f"PASS: {g} exact rational two-axis products vs gcd(3m,3n)=3 enumeration.")
    print("PASS: signed nodes, coprimality correction and non-indicator witness (ZZ=2).")
    print(f"PASS: {p} exact prime-power tail cases; factorial kernel and sieve weights.")
    print(f"PASS: {runs} hot sets, independent subset enumeration vs run-wise sieve;"
          " a global-count substitution is rejected.")
    print("Null twins rejected: both-axis prime, wrong node sign, support in place of"
          " weight, automatic threshold for p|a. No infinite estimate tested.")

"""Exact polynomial interpolation on true finite squarefree/coprime states; no asymptotic test."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod

P = (5, 7, 11, 13, 17, 19, 23, 29, 31)
PAIR_ENDS = {5, 7, 17, 19}
Y, CAP = 11, 20
SEL = PAIR_ENDS | {p for p in P if p <= Y}
U = sorted(set(P) - SEL)
BIG = prod(P) ** 2

# Frozen before execution: 3^9 legal states, four joint labels vs coprimality,
# clipping and sign mutants below. All recovered integer coefficients must match,
# not merely one evaluation. The sharp toy masks are not the analytic beta.


def chi(x):
    return (0, 1, 0, -1)[x % 4]


def retained(s):
    # numerator over a fixed denominator 3; deliberately nonmultiplicative
    return 3 if s <= 100 else (2 if s <= 500 else (1 if s <= 1400 else 0))


def low(c):
    return 3 if c <= 18 else (2 if c <= 265 else (1 if c <= 780 else 0))


def direct(bounds):
    b = len(bounds) + 1
    def band(p):
        return sum(p > n for n in bounds)

    nums = []
    for k in range(len(P) + 1):
        for fac in combinations(P, k):
            m = prod(fac)
            # Independent argument: integer sign from trial divisions and chi(m).
            t, mu, s, C = m, 1, 1, 1
            cnt = [0] * b
            for p in P:
                if t % p == 0:
                    t //= p
                    assert t % p != 0
                    mu = -mu
                    if p in SEL:
                        s *= p
                    else:
                        C *= min(p, CAP)
                        cnt[band(p)] += 1
            assert t == 1
            nums.append((m, mu * chi(m), s, C, tuple(cnt)))
    tables = [defaultdict(int) for _ in range(3)]
    count = separate_bad = 0
    abs_mass = defaultdict(int)
    for m, a, sm, cm, k in nums:
        for n, c, sn, cn, l in nums:
            if gcd(3*m, 3*n) != 3:
                continue
            count += 1
            assert BIG % (m*n*n) == 0
            val = -a*c * (BIG // (m*n*n)) * retained(sm*sn)
            coeff = k+l
            t = low(cm*cn)
            for tab, w in zip(tables, (3, t, 3-t)):
                tab[coeff] += val*w
            abs_mass[coeff] += abs(val)*t
            if val and 3*t != low(cm)*low(cn):
                separate_bad += 1
    assert count == 3 ** len(P) and separate_bad > 0
    return tables, abs_mass, separate_bad


def evaluated(t, bounds, *, both=False, no_mu=False, no_cap=False):
    b = len(bounds) + 1
    # This route stores only two arithmetic products. It never enumerates m,n
    # or class vectors. Taylor coefficients are recovered from integer evaluations.
    tab = {(1, 1): 1}
    for p in P:
        sel = p in SEL
        j = sum(p > n for n in bounds)
        a, z = (1, 1) if sel else (t[j], t[b+j])
        tag, ctag = (p, 1) if sel else (1, p if no_cap else min(p, CAP))
        # Multiplying D(s,t) by prod p^2 at s=1, t=2 gives (p², -chi*p, -chi).
        signed = chi(p) if no_mu else -chi(p)
        updated = defaultdict(int)
        for (s, c), v in tab.items():
            updated[s, c] += p*p*v
            updated[s*tag, c*ctag] += signed * (p*a+z) * v
            if both:
                # A deliberately illegal shared occupancy, nonzero with integer weight.
                updated[s*tag, c*ctag] += a*z*v
        tab = updated
    return tuple(-sum(val*retained(s)*mult(low(c)) for (s, c), val in tab.items())
                 for mult in (lambda _: 3, lambda y: y, lambda y: 3-y))


@lru_cache(None)
def inverse(deg):
    a = [[Fraction(x**k) for k in range(deg+1)] +
         [Fraction(x == k) for k in range(deg+1)] for x in range(deg+1)]
    for i in range(deg+1):
        p = next(j for j in range(i, deg+1) if a[j][i])
        a[i], a[p] = a[p], a[i]
        d = a[i][i]
        a[i] = [v/d for v in a[i]]
        for j in range(deg+1):
            if j != i:
                c = a[j][i]
                a[j] = [x-c*y for x, y in zip(a[j], a[i])]
    return tuple(tuple(row[deg+1:]) for row in a)


def interpolate(bounds):
    degrees = tuple(sum(sum(p > n for n in bounds) == b for p in U)
                    for b in range(len(bounds)+1))*2
    grid = list(product(*(range(d+1) for d in degrees)))
    tables = {x: evaluated(x, bounds) for x in grid}
    for a, d in enumerate(degrees):
        inv = inverse(d)
        out = {}
        for x in grid:
            line = [tables[x[:a]+(v,)+x[a+1:]] for v in range(d+1)]
            out[x] = tuple(sum(z * row[i] for row,z in zip(line,inv[x[a]]))
                           for i in range(3))
        tables = out
    assert all(c.denominator == 1 for triple in tables.values() for c in triple)
    return tables


def main():
    assert U == [13, 23, 29, 31]
    for bounds in [(), (22,), (14, 27), (14, 24, 30)]:
        truth, raw, wrong = direct(bounds)
        recovered = interpolate(bounds)
        assert all(tuple(v) == tuple(t[k] for t in truth) for k, v in recovered.items())
        assert all(t[0] == t[1]+t[2] for t in recovered.values())
        # Take moduli AFTER combining all pairs in each chosen class.
        kmin = 2
        class_l1 = sum(abs(v[1]) for k,v in recovered.items() if sum(k) >= kmin)
        term_l1 = sum(v for k,v in raw.items() if sum(k) >= kmin)
        if len(bounds) < 3:
            assert 0 < class_l1 < term_l1
        point = tuple(range(1, 2*(len(bounds)+1)+1))
        wanted = tuple(int(sum(v[i]*prod(y**c for y,c in zip(point,k))
                               for k,v in recovered.items())) for i in range(3))
        assert evaluated(point,bounds) == wanted
        assert evaluated(point,bounds,both=True) != wanted
        assert evaluated(point,bounds,no_mu=True) != wanted
        assert evaluated(point,bounds,no_cap=True) != wanted
        print(f"bins={len(bounds)+1} grid={len(recovered)} exact_families=3 "
              f"legal_states={3**len(P)} separate_mask_rejected={wrong}")
    print("PASS: integer tensor interpolation, sharp class envelopes and null controls only")


if __name__ == "__main__":
    main()

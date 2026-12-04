"""Exact small tests for PD1--PD8; they do not prove the asymptotic laws."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod

X, T = 144, 4096             # integer cutoffs, sqrt(X) exact
P = 15
factors = [[] for _ in range(T + 1)]
for p in range(2, T + 1):
    if not factors[p]:
        for n in range(p, T + 1, p):
            q, k = n, 0
            while q % p == 0:
                q //= p
                k += 1
            factors[n].append((p, k))


def mu(n):
    return 0 if any(k > 1 for p, k in factors[n]) else (-1) ** len(factors[n])


def chi(n):
    return 0 if not n % 2 else (-1 if n % 4 == 3 else 1)


def divisors(n):
    return [prod(p**k for (p, _), k in zip(factors[n], ks))
            for ks in product(*(range(e + 1) for _, e in factors[n]))]


labels = divisors(P)
mults = [[] for _ in range(T + 1)]
for m in range(1, T + 1):
    for a in divisors(m):
        n = m // a
        z = mu(n) * chi(n) * mu(a)**2 * chi(a)
        if z:
            mults[m].append((gcd(a, P), z))


def direct(f):
    return [sum(z * f[b] for b, z in row) for row in mults]


def radical_cost(c):
    """Represent each finite sum as rational coefficients of sqrt(s)."""
    out = Counter()
    for m in range(1, T + 1):
        if not c[m]:
            continue
        if m <= X:
            out[1] += Q(abs(c[m]), isqrt(X))
        else:
            s = prod(p for p, k in factors[m] if k % 2)
            r = isqrt(m // s)
            out[s] += Q(abs(c[m]), r * s)
    return +out


def delta(f, s, r):
    return sum(mu(s // j) * f[gcd(r*j, P)] for j in divisors(s))


def structural(f):
    c, cost = [0] * (T + 1), Counter()
    for s in range(1, T + 1, 2):
        if not mu(s):
            continue
        for r in range(1, isqrt(T // s) + 1, 2):
            if gcd(r, s) != 1 or not mu(r):
                continue
            m = s*r*r
            c[m] = mu(r)*chi(s)*delta(f, s, r)
            key, coeff = (1, Q(1, isqrt(X))) if m <= X else (s, Q(1, r*s))
            cost[key] += abs(c[m]) * coeff
    return c, +cost


def variation(f):
    Z, out = sum(Q(1, b) for b in labels), Counter()
    for s in labels:
        for b in labels:
            if gcd(b,s) == 1:
                out[s] += Q(abs(delta(f, s, b)), b*s) / Z
    return +out


base_f = dict.fromkeys(labels, 1)
base = radical_cost(direct(base_f))
assert list(base) == [1]
assert base[1] == sum((Q(1, isqrt(X)) if r*r <= X else Q(1, r))
                      for r in range(1, isqrt(T)+1, 2) if mu(r))
mins = 0
for signs in product((1, -1), repeat=len(labels)):
    f = dict(zip(labels, signs))
    c = direct(f)
    c2, price = structural(f)
    assert c == c2
    assert radical_cost(c) == price
    assert all(abs(c[r*r]) == 1 for r in range(1, isqrt(T)+1, 2) if mu(r))
    assert price[1] >= base[1] and all(z >= 0 for z in price.values())
    const = min(signs) == max(signs)
    assert (price == base) == const
    V = variation(f)
    assert V[1] == 1 and (len(V) == 1) == const
    mins += int(const)

# Four multiplicative parities, with rational coefficients of radicals in PD4/5.
for S in ((), (3,), (5,), (3,5)):
    f = {b: (-1)**sum(b % p == 0 for p in S) for b in labels}
    c = direct(f)
    for m in range(1, T+1):
        fs = factors[m]
        target = 0 if (m % 2 == 0 or any(k > 2 for _, k in fs)
                       or any(k == 1 and p not in S for p, k in fs)) else (
                           2**sum(k == 1 for _, k in fs))
        assert abs(c[m]) == target
    wanted = {s: prod(Q(2, p+1) for p, _ in factors[s]) for s in divisors(prod(S))}
    assert variation(f) == wanted

# Verify the finite exponential tilt as an exact product probability with x=1.
S = (3, 7, 11)
W = {prod(p for p, b in zip(S, bits) if b):
     Q(2**sum(bits), prod(p for p, b in zip(S, bits) if b))
     for bits in product((0, 1), repeat=len(S))}
Z = sum(W.values())
assert Z == prod(1+Q(2, p) for p in S)
direct_cdf = sum(w/Z for s,w in W.items() if s <= 24)
bernoulli_cdf = sum(prod(Q(2 if b else p, p+2) for p,b in zip(S,bits))
                    for bits in product((0,1), repeat=len(S))
                    if prod(p for p,b in zip(S,bits) if b) <= 24)
assert direct_cdf == bernoulli_cdf != 1

# Nulls: erasing gcd(r,s)=1 adds forbidden cube; dropping mu(r) fails at 9;
# ignoring gcd density falsely gives coefficient 2/3 of sqrt(3) in PD5.
f3 = {b: -1 if b % 3 == 0 else 1 for b in labels}
def wrong_unchecked_cube(r, s):
    return 2**len(factors[s]) if all(p == 3 for p, _ in factors[s]) else 0
assert gcd(3, 3) != 1 and direct(f3)[3**2 * 3] == 0 != wrong_unchecked_cube(3, 3)
assert direct(base_f)[9] == -1 != base_f[3]
assert variation(f3)[3] == Q(1,2) != Q(2,3)
print(f"PASS 16 sign tables x {T} integers: divisor convolution, PD1 and radical cutoffs.")
print(f"Universal square floor={base[1]}; unique finite minimizers={mins}.")
print(f"PASS all 4 parities: exact support, polynomial and PD4/5 radical factors; tilted CDF={direct_cdf}.")
print("Nulls: spurious cube at m=27; dropped mu(r) fails at 9; sqrt(3) coefficient 1/2 vs 2/3.")


# PD11 is stronger than an optimization of a single finite scalar.
fstar = {b: mu(b) for b in labels}
cstar = direct(fstar)
maximizers = 0
for signs in product((1, -1), repeat=len(labels)):
    f = dict(zip(labels, signs))
    c = direct(f)
    assert all(abs(z) <= abs(zstar) for z, zstar in zip(c, cstar))
    ismax = radical_cost(c) == radical_cost(cstar)
    assert ismax == (f == fstar or f == {b: -z for b,z in fstar.items()})
    maximizers += int(ismax)

# PD12 algebra: denominator makes arbitrarily high p-power coefficients
# in the signed finite filter, which cancel those of the base series exactly.
def signed_filter(j):
    return (0 if any(P % p for p,k in factors[j]) else
            prod(2*(-chi(p))**k for p,k in factors[j]))


for n in range(1, 513):
    restored = sum(mu(n//j)**2*chi(n//j)*signed_filter(j) for j in divisors(n))
    assert restored == mu(n)**2*chi(n)*fstar[gcd(n,P)]
assert signed_filter(3) == 2 and signed_filter(5) == -2
assert signed_filter(25) == 2 and signed_filter(125) == -2
assert signed_filter(3) + signed_filter(5) == 0  # count linear coefficients, not weighted logs
print(f"PD11: all tables dominated coefficientwise, {maximizers} maximizers; "
      "PD12: 512 signed Dirichlet coefficients, split-prime factor engaged.")

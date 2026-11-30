"""Finite exact checks, not a certificate of the infinite prime-block estimate."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import e, exp, fsum, log, sqrt

LIMIT = 8192
D = 16                         # X=1024=2^10; D=X^(2/5)
assert D**5 == 1024**2


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def P(x):
    t = x % 4
    if t <= 1:
        return -t/2
    if t <= 3:
        return t/2 - 1
    return 2 - t/2


def tent(t, a, h):
    pp = lambda v: max(Q(0), v)
    return pp(t-a) - 2*pp(t-a-h) + pp(t-a-2*h)


def test_primitive():
    pos = neg = fake_rejected = cases = 0
    for ai in range(1, 39):
        for hi in range(1, 29):
            a, h = Q(ai, 5), Q(hi, 7)
            vals = [tent(Q(n), a, h) for n in range(1, int(a+2*h)+1)]
            lhs = sum(chi(n) * v for n, v in enumerate(vals, 1))
            rhs = P(a) - 2*P(a+h) + P(a+2*h)
            assert lhs == rhs
            pos += lhs > 0
            neg += lhs < 0
            fake_rejected += sum(abs(chi(n))*v for n, v in enumerate(vals, 1)) != rhs
            cases += 1
    assert pos and neg and fake_rejected
    return cases, pos, neg, fake_rejected


@lru_cache(None)
def factor(n):
    ans, p = [], 2
    while p*p <= n:
        if n % p == 0:
            k = 0
            while n % p == 0:
                n //= p
                k += 1
            ans.append((p, k))
        p += 1
    if n > 1:
        ans.append((n, 1))
    return tuple(ans)


@lru_cache(None)
def divisors(n):
    result = [1]
    for p, k in factor(n):
        result = [d*p**j for d in result for j in range(k+1)]
    return tuple(result)


def mu(n):
    f = factor(n)
    return 0 if any(k > 1 for _, k in f) else (-1)**len(f)


def lam_prime(n):
    f = factor(n)
    return f[0][0] if len(f) == 1 else 0


@lru_cache(None)
def c(n):
    return sum(mu(d) for d in divisors(n) if d > D)


def clean(counter):
    # Unary +Counter drops negative entries, which would mask sign errors.
    return {p: v for p, v in counter.items() if v}


def components(n):
    # Entries are exponent vectors in the independent symbols log(p).
    low, one, two, bil = (Counter() for _ in range(4))
    div = divisors(n)
    if n <= D and (p := lam_prime(n)):
        low[p] += 1
    for d in div:
        if d > D or not (z := mu(d)):
            continue
        k = n // d
        for p, ex in factor(k):
            one[p] += z*ex
        for r in divisors(k):
            if r <= D and (p := lam_prime(r)):
                two[p] -= z
    for r in div:
        if r > D and (p := lam_prime(r)):
            bil[p] += c(n//r)
    return low, one, two, bil


def check_vaughan():
    missing = 0
    for n in range(1, LIMIT+1):
        low, one, two, bil = components(n)
        target = {p: 1} if (p := lam_prime(n)) else {}
        summed = Counter()
        for part in (low, one, two):
            summed.update(part)
        missing += bool(chi(n) and clean(summed) != target)
        summed.update(bil)
        assert clean(summed) == target, n
    assert missing > 0
    assert clean(components(17*19)[-1]) == {17: -1, 19: -1}
    return missing


def C(v):
    return (exp(-3*abs(v))-exp(-6+3*abs(v)))/6 if abs(v) <= 1 else 0.0


def check_actual_block():
    max_delta = 0.
    for x in (1024, 1280, 1600, 2048, 2560):
        sums = [[] for _ in range(4)]
        prime, powers = [], []
        for n in range(max(1, int(x/e)), int(e*x)+1):
            weight = chi(n)*C(log(x/n))/sqrt(n)
            if not weight:
                continue
            for terms, coeff in zip(sums, components(n)):
                terms.append(weight*fsum(k*log(p) for p,k in coeff.items()))
            p = lam_prime(n)
            if p:
                (prime if p == n else powers).append(weight*log(p))
        independent_B = fsum(prime)
        reconstructed_B = fsum(fsum(v) for v in sums)-fsum(powers)
        error = abs(independent_B-reconstructed_B)
        assert error < 1e-11
        max_delta = max(max_delta, error)
    return max_delta


def check_kernel_measure():
    # Independent integral in (4). On each cell P(y*v) is affine, so
    # integral P(y*v)*F''(v) dv is an endpoint expression, plus the three atoms.
    lo, hi, z = 1/e, e, exp(-6)

    def FD(v, left):
        a, b = (1, -z) if left else (-z, 1)
        return ((a*v**2.5 + b*v**-3.5)/6,
                (2.5*a*v**1.5 - 3.5*b*v**-4.5)/6)

    delta, rejected = 0.0, 0
    for y in (3.25, 6.75, 11.3, 23.45, 49.25, 86.7):
        direct = fsum(chi(n)*C(log(y/n))/sqrt(n) for n in range(1, int(e*y)+1))
        knots = sorted({lo, 1.0, hi} |
                       {k/y for k in range(1, int(y*hi)+1, 2) if lo < k/y < hi})
        integral = []
        for v, w in zip(knots, knots[1:]):
            mid = (v+w)/2
            slope = y/2 if 1 < (y*mid)%4 < 3 else -y/2
            fv, dv = FD(v, mid < 1)
            fw, dw = FD(w, mid < 1)
            integral.append(P(y*w)*dw - P(y*v)*dv - slope*(fw-fv))
        center = -(1+z)*P(y)
        unscaled = fsum(integral+[exp(-1.5)*P(y*lo), center, exp(-4.5)*P(y*hi)])
        result = unscaled/y**1.5
        delta = max(delta, abs(result-direct))
        rejected += abs((unscaled-center)/y**1.5-direct) > 1e-8
    assert delta < 1e-12 and rejected == 6
    return delta, rejected


def check_grouped_signs():
    # X=2^30: D=2^12 and [(57/50)sqrt(X),(32/25)sqrt(X)] is strictly
    # inside [exp(1/8)sqrt(X),exp(1/4)sqrt(X)]. Count unordered pairs.
    X, s, cut = 2**30, 2**15, 2**12
    assert s*s == X and cut**5 == X**2
    primes = [p for p in range((57*s+49)//50, 32*s//25+1)
              if p > cut and factor(p) == ((p, 1),)]
    A = [p for p in primes if chi(p) == 1]
    B = [p for p in primes if chi(p) == -1]
    for p, q in ((A[0], B[0]), (A[0], A[1]), (B[0], B[1])):
        n = p*q
        v = Counter()
        for r in divisors(n):
            if r > cut and (base := lam_prime(r)):
                v[base] += chi(n)*sum(mu(t) for t in divisors(n//r) if t > cut)
        assert clean(v) == {p: -chi(n), q: -chi(n)}
    return len(A)*len(B), (len(A)*(len(A)-1)+len(B)*(len(B)-1))//2


if __name__ == '__main__':
    cases, pos, neg, rejected = test_primitive()
    print(f'periodic primitive: {cases} exact tents; {pos} positive, {neg} negative; unsigned fake rejected on {rejected}')
    missing = check_vaughan()
    print(f'Vaughan: {LIMIT} exact integer log-vectors; omitting Type II fails on {missing} odd n; c_D(17)={c(17)}')
    print(f'actual B vs all four terms minus prime powers: 5 floating checks; max delta={check_actual_block():.3g}')
    delta, rejected = check_kernel_measure()
    print(f'specific C vs integrated primitive: max delta={delta:.3g}; omitting central atom fails on {rejected}/6')
    npos, nneg = check_grouped_signs()
    print(f'semiprime rectangle: {npos} positive and {nneg} negative grouped coefficients')

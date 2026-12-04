"""Exact finite checks of the supplied coefficient, independent of gamma expansion."""
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def factor(n):
    ex = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            ex.append(e)
        p += 1
    return tuple(ex + ([1] if n > 1 else []))


@lru_cache(None)
def hist(v, last=-1):
    if not any(v):
        return (1,)
    out = [0] * (1 + sum(v))
    for i, a in enumerate(v):
        if a:
            nxt = v[:i] + (a - 1,) + v[i + 1:]
            for r, count in enumerate(hist(nxt, i)):
                out[r + (last > i)] += count
    return tuple(out)


def mob(v):
    return 0 if max(v, default=0) > 1 else (-1)**sum(v)


def from_words(N, v):
    k = sum(v)
    if k <= N:
        return mob(v)
    return (-1)**N * sum(a * comb(k - 2 - r, N - 1 - r)
                         for r, a in enumerate(hist(tuple(v))) if r <= N - 1)


def raw_integer_test(limit=2600):
    # Powers of delta-L from direct Dirichlet multiplication on integers.
    power = [0] * (limit + 1)
    power[1] = 1
    Q = power[:]
    checks = fake_sf = high = 0
    for N in range(1, 7):
        nxt = [0] * (limit + 1)
        for i, a in enumerate(power):
            if a:
                for j in range(3, limit // i + 1, 2):
                    nxt[i*j] -= a * chi(j)
        Q = [a+b for a, b in zip(Q, nxt)]
        power = nxt
        for n in range(1, limit + 1):
            v = factor(n)
            q = chi(n) * from_words(N, v)
            assert Q[n] == q, (N, n, Q[n], q)
            checks += 1
            if n % 2 and sum(v) > N:
                high += 1
            if n % 2 and sum(v) == N+1:
                loose = factorial(N+1)//prod(factorial(j) for j in v)
                assert abs(q) == loose - int(mob(v) != 0)
                fake_sf += loose != abs(q)
    assert high and fake_sf
    return checks, high, fake_sf


def pair_test():
    checks = nulls = 0
    for ks in ((1,), (2,), (3,), (4,), (2, 2), (2, 4), (1, 2)):
        for mu in ((), (1,), (2,), (1, 1)):
            K = sum(ks) + sum(mu)
            for N in range(1, K+1):
                bare = lambda v: mob(v) - from_words(N, v)
                for fn in (bare, lambda v: from_words(N, v)):
                    lhs = 0
                    for js in product(*(range(k+1) for k in ks)):
                        v = mu + tuple(e for k, j in zip(ks, js) for e in (k-j, j))
                        lhs += (-1)**sum(js) * fn(v)
                    rhs = 0 if any(k % 2 for k in ks) else fn(mu + tuple(k//2 for k in ks))
                    assert lhs == rhs
                    checks += 1
                    if fn is bare and K > N and all(k % 2 == 0 for k in ks) and sum(mu)+sum(ks)//2 <= N:
                        assert rhs == 0
                        nulls += 1
    assert nulls
    return checks, nulls


if __name__ == "__main__":
    print("Dirichlet-vs-words (checks, odd artificial coefficients, false sf extensions rejected):", raw_integer_test())
    print("Collapsed-orbit identities (checks, genuine high-to-low defect zeros):", pair_test())
    # Exact cap rejecting a low squarefree prime: A=1, N=3, b=1/2, p=17.
    # 0 < 3/sqrt(17) < 1 is certified without floating point.
    assert 3**2 < 17 and chi(17)*from_words(3, (1,)) == -1
    print("Hard cap at p=17: M(p)=-1, post-cap=0; low-degree equality refuted.")

"""Exact finite constructive check of the two-prime-pool subset adjustment.

Only integer arithmetic: the target is a multiplicative interval. This
checks the selector, squarefreeness and label isolation, not an asymptotic PNT.
"""
from bisect import bisect_left
from itertools import combinations
from math import gcd, isqrt, prod


def primes_through(n):
    flags = bytearray(b"\x01")*(n+1)
    flags[:2] = b"\0\0"
    for p in range(2, isqrt(n)+1):
        if flags[p]:
            flags[p*p::p] = b"\0" * ((n-p*p)//p+1)
    return [i for i,b in enumerate(flags) if b]


def reservoir_path(pool, m):
    idx = list(range(m))
    prev = prod(pool[i] for i in idx)
    yield prev, tuple(pool[i] for i in idx)
    for slot in reversed(range(m)):
        while idx[slot] < len(pool)-m+slot:
            old = pool[idx[slot]]
            idx[slot] += 1
            new = pool[idx[slot]]
            cur = prev//old*new
            assert cur > prev and cur*32 <= prev*33
            assert cur == prod(pool[i] for i in idx) and len(set(idx)) == m
            yield cur, tuple(pool[i] for i in idx)
            prev = cur


def main():
    Y, m, n = 12_000, 5, 5
    pp = primes_through(Y+200)
    big = [p for p in pp if Y//2 <= p <= Y]
    # Deliberately choose a small, spread-out subset of real primes so
    # that every n-set can be exhaustively checked, not only easy samples.
    main_pool = [big[bisect_left(big, Y//2+500*j)] for j in range(12)]
    aux = [p for p in pp if Y//8 <= p <= Y//4]
    assert all(32*q < 33*p for p,q in zip(aux,aux[1:]))
    rows = sorted((prod(ps), ps) for ps in combinations(main_pool,n))
    B = rows[len(rows)//2][0]*2100**m
    path = list(reservoir_path(aux,m))
    products = [v for v,_ in path]
    assert products[-1] == prod(aux[-m:])
    primorial = prod(p for p in pp if 2 < p <= Y)
    rough = next(p for p in pp if p>Y)
    good, frozen, signs = set(), 0, set()
    for a, main_ps in rows:
        target = (B+a-1)//a
        if not products[0] <= target <= products[-1]:
            continue
        j = bisect_left(products, target)
        t, aux_ps = path[j]
        b = a*t
        assert B <= b and 32*b <= 33*B
        assert len(set(main_ps+aux_ps)) == n+m
        assert gcd(b,primorial) == gcd(b*rough,primorial) == b
        assert 32*b*rough > 33*B and b not in good
        signs.add(1 if b%4 == 1 else -1)
        good.add(b)
        frozen += int(B <= a*products[0] and 32*a*products[0] <= 33*B)
    assert len(good) > 9*len(rows)//10 and len(signs)==2
    assert frozen < len(good)//10
    # With e^d=3B/4, b/e^d is in [4/3, 11/8]; this is inside
    # (e^(1/4),e^(3/8)) since e^x<1/(1-x) and e^x>1+x at x in (0,1).
    print(f"PASS Y={Y}; {len(main_pool)} main primes, {len(aux)} auxiliary;"
          f" {len(path)} lattice-path nodes ({len(path)-1} single-prime steps);"
          f" distinct verified rows {len(good)}/{len(rows)},"
          f" frozen-first-aux hits {frozen}, both chi4 signs observed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()

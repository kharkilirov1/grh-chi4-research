"""Exact signed horizontal energies and the half-turn split. Python 3 + NumPy."""
from itertools import combinations
from math import comb, isqrt
import numpy as np


def sieve(upper):
    active = bytearray(b"\x01") * (upper + 1)
    active[:2] = b"\x00\x00"
    for p in range(2, isqrt(upper) + 1):
        if active[p]:
            active[p*p::p] = bytes((upper-p*p)//p+1)
    return [p for p in range(2, upper+1) if active[p]]


def chi(p):
    return 1 if p % 4 == 1 else -1


def energies(primes, m, polarized=True):
    # For all p>3, p²=1 mod 24. Remove identical global phase from each degree.
    origin = primes[0]**2
    exponents = [(p*p-origin)//24 for p in primes]
    assert all((p*p-origin) % 24 == 0 for p in primes)
    size = exponents[-1]
    assert max(comb(len(primes),j) for j in range(m+1)) < 2**63
    by_degree = [np.zeros(j*size+1, dtype=np.int64) for j in range(m+1)]
    by_degree[0][0] = 1
    for i,(p,n) in enumerate(zip(primes, exponents)):
        for j in range(min(m,i+1),0,-1):
            source=by_degree[j-1]
            by_degree[j][n:n+len(source)] += (chi(p) if polarized else 1)*source
    return [sum(int(v)**2 for v in row) for row in by_degree]


def brute(primes,m):
    from collections import Counter
    from math import prod
    counts=Counter()
    for a in combinations(primes,m):
        counts[sum(p*p for p in a)] += prod(chi(p) for p in a)
    return sum(v*v for v in counts.values())


def check():
    sample=[p for p in sieve(260) if p>127]
    for j,q in enumerate(energies(sample,4)):
        assert brute(sample,j)==q
    # b=2/11, R=2^11: H=R^(10/11)=2^10.
    R=2048
    P=[p for p in sieve(3072) if p>R]
    denominator=8*R
    cases={
        "full":lambda u: True,
        "delete one quarter":lambda u: u>=denominator//4,
        "delete opposite eighths":lambda u: not (u<denominator//8 or denominator//2<=u<5*denominator//8)
    }
    for name,g in cases.items():
        I=[]
        for p in P:
            u=((p-R)**2)%denominator
            t=(p*p+R*R)%denominator
            plus=g((t-denominator//4)%denominator)
            minus=g((t+denominator//4)%denominator)
            assert 2*chi(p)*g(u)==chi(p)*(plus+minus)+(plus-minus)
            if name=="delete opposite eighths":
                assert plus==minus
            if g(u):
                I.append(p)
        qs=energies(I,5)
        unsigned=energies(I,5,False)
        print(name, "N",len(I),"Q5",qs[5],"unsigned",unsigned[5],"diagonal",comb(len(I),5))
        assert 0<qs[5]<=unsigned[5]
    print("5 brute-force degree checks passed; all phase coefficients and signed layers checked.")


if __name__=="__main__":
    check()

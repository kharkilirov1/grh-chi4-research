"""Finite checks for the log-quadratic sampling result. Requires mpmath."""
from collections import defaultdict
from itertools import combinations
from math import isqrt, ceil, gcd
from mpmath import iv, mp

iv.dps = 45
mp.dps = 55

def chi(n):
    return (0, 1, 0, -1)[n % 4]

def prime_sieve(limit):
    a = bytearray([1]) * (limit + 1)
    a[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if a[p]:
            a[p*p::p] = bytes((limit - p*p)//p + 1)
    return [p for p in range(2, limit + 1) if a[p]]

def jordan_sieve(limit):
    j2 = [n*n for n in range(limit + 1)]
    for p in prime_sieve(limit):
        for d in range(p, limit + 1, p):
            j2[d] -= j2[d]//(p*p)
    return j2

def enclosure_string(enclosure, digits=7):
    # Endpoints are exact dyadic rationals returned by the interval engine.
    scale = 10**digits
    a, b = [mp.make_mpf(x) for x in enclosure._mpi_]
    lo, hi = int(mp.floor(a*scale)), int(mp.ceil(b*scale))
    def decimal_string(x):
        return ('-' if x<0 else '')+str(abs(x)//scale)+'.'+str(abs(x)%scale).zfill(digits)
    return '['+decimal_string(lo)+', '+decimal_string(hi)+']'

def sampled_sum(n, j2):
    y = iv.exp(iv.sqrt(n))
    d = ceil(15*float(y.b))+5
    assert d<len(j2) and (d>2*y)
    denom = 1/(2*y*y)
    value = iv.mpf(0)
    for r in range(1, d+1, 2):
        value += chi(r)*r*j2[r]*iv.exp(-r*r*denom)
    tail = y*y*(d*d+2*y*y)*iv.exp(-d*d*denom)
    return (value+iv.mpf([-1,1])*tail)/(y*iv.sqrt(y))

def shell_check(start, end, degree):
    primes = [p for p in prime_sieve(end) if p>start]
    shells = defaultdict(list)
    for tup in combinations(range(len(primes)), degree):
        s = sum(primes[i]**2 for i in tup)
        mask = sum(1<<i for i in tup)
        sign = (-1)**sum(primes[i]%4==3 for i in tup)
        shells[s].append((mask, sign))
    positive=negative=abs_shell_sum=0
    for items in shells.values():
        signed=0
        for i, (x, u) in enumerate(items):
            for y,v in items[:i]:
                if x & y:
                    continue
                if u*v==1:
                    positive+=1
                else:
                    negative+=1
                signed+=u*v
        abs_shell_sum+=abs(signed)
    return (len(primes), positive, negative, abs_shell_sum)

if __name__=='__main__':
    nodes = [4,9,13,16,25,36,42,49,53]
    limit = ceil(15*float(iv.exp(iv.sqrt(max(nodes))).b))+10
    j2 = jordan_sieve(limit)
    for k in range(1,51):
        assert j2[k]==sum(1 for a in range(1,k+1) for b in range(1,k+1)
                          if gcd(gcd(a,b),k)==1)
    for n in nodes:
        print('n=',n,' S(Y)/Y^(3/2) in',enclosure_string(sampled_sum(n,j2)))
    for block in [(10000,10240,3),(1000,1350,3)]:
        print('disjoint unordered shell pairs: interval/degree =',block,
              'N, positive, negative, sum-of-shell-absolute-differences =',shell_check(*block))
    p,q,r,s=51197,51839,51517,51521
    assert set((p,q,r,s)).issubset(prime_sieve(max(p,q,r,s)))
    assert p*p+q*q==r*r+s*s and chi(p)*chi(q)*chi(r)*chi(s)==-1
    print('square identity:',p*p+q*q)

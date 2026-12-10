"""Check the two simultaneous conclusions on actual locally matched primes."""
from collections import Counter, defaultdict
import cmath
from math import pi
from random import Random
from check_stable_deletions import primes_up_to, exact_roots, certified_norm, chi, SCALE

R,H,M,W,t=2**18,2**16,20,256,35
P=[p for p in primes_up_to(R+H) if p>R]
cells=defaultdict(lambda: defaultdict(list))
for p in P: cells[(p-R-1)//W][p%M].append(p)
blocks=[]
groups=[]
for cls in cells.values():
    for r in sorted(cls):
        if r>=(-r)%M: continue
        pairs=list(zip(cls[r],cls[(-r)%M]))
        for p,q in pairs:
            assert (p+q)%M==0 and (p*p-q*q)%M==0 and chi(p)==-chi(q) and abs(p-q)<=W
        blocks.extend(pairs)
        groups.extend(zip(pairs[::2],pairs[1::2]))
choices=Random(7793).sample(groups,t)
base=sorted(v for pair in blocks for v in pair)

def abs_coeff_counts(lst):
    return Counter((p*p%M,chi(p)) for p in lst)

best=(-1,None)
for ell in [157,163,167,173,179,181]:
    roots=[cmath.exp(2j*pi*j/ell) for j in range(ell)]
    for a in range(1,ell):
        def z(p): return chi(p)*roots[a*(p*p)%ell]
        delta=[sum(z(p) for p in m)-sum(z(p) for p in n) for m,n in choices]
        for v in [1,1j,cmath.exp(pi/4*1j),cmath.exp(3*pi/4*1j)]:
            bits=[(v.conjugate()*x).real>=0 for x in delta]
            score=sum(abs((v.conjugate()*x).real) for x in delta)
            if score>best[0]: best=(score,(a,ell,bits))
a,ell,bits=best[1]
f0={p for gr,b in zip(choices,bits) for p in gr[int(b)]}
f1={p for gr,b in zip(choices,bits) for p in gr[1-int(b)]}
U=[p for p in base if p not in f0]
V=[p for p in base if p not in f1]
assert len(U)==len(V)==len(base)-2*t
assert abs_coeff_counts(U)==abs_coeff_counts(V)
for lst in [U,V]:
    hist=abs_coeff_counts(lst)
    assert all(hist[(r,1)]==hist[(r,-1)] for r in range(M))
# The previous equality gives an exact factorization in w^2 for every a/M.
prefix=defaultdict(int); pu=set(U); pv=set(V); maximum=0
for p in P:
    prefix[p%M] += int(p in pu)-int(p in pv)
    maximum=max(maximum,abs(prefix[p%M])); assert abs(prefix[p%M])<=1
assert all(y==0 for y in prefix.values())
rt=exact_roots(ell)
values=[certified_norm(q,rt,a) for q in (U,V)]
assert 2*max(lo for lo,hi in values)>t*SCALE
print('R,H,W,M:',R,H,W,M)
print('Prime count, matched primes, number of 4-prime switches, retained:',len(P),len(base),t,len(U))
print(f'All polynomials equal at all {M} grid frequencies; all are polynomials in w^2, every odd layer zero. Max prefix discrepancy={maximum}.')
print(f'Both norms at {a}/{ell}, in units of {SCALE}: {values}')
print('PASS')

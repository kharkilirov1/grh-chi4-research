"""Exact certificates for prefix counts, grid data, and a peak after sparse removals."""
import cmath
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import cos, gcd, isqrt, log, pi, sin
from random import Random


def primes_up_to(n):
    flags = bytearray(b'\x01') * (n + 1)
    flags[0:2] = b'\x00\x00'
    for p in range(2, isqrt(n) + 1):
        if flags[p]:
            flags[p*p::p] = b'\x00' * ((n - p*p)//p + 1)
    return [p for p in range(2, n+1) if flags[p]]


def chi(p):
    return 1 if p % 4 == 1 else -1


def atan_partial(q, n):
    return sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))


SCALE = 10**9
PI_APPROX = 16*atan_partial(5, 24) - 4*atan_partial(239, 8)
PI_ERROR = F(16, 49*5**49) + F(4, 17*239**17)
assert PI_ERROR < F(1, 10**32)


def exact_roots(ell):
    # Rounded coordinates of exp(2 pi i r/ell), error < 2/SCALE per coordinate.
    out = []
    for r in range(ell):
        r0 = r if 2*r <= ell else r-ell
        x = (2*r0)*PI_APPROX/ell
        s = F(0)
        c = F(0)
        term = F(1)
        for j in range(31):
            if j % 4 == 0: c += term
            if j % 4 == 1: s += term
            if j % 4 == 2: c -= term
            if j % 4 == 3: s -= term
            term *= x/(j+1)
        assert abs(term) + PI_ERROR < F(1, SCALE)
        out.append((round(SCALE*c), round(SCALE*s)))
    return out


def certified_norm(p_list, roots, a):
    ell = len(roots)
    re = im = 0
    for p in p_list:
        x,y = roots[(a * p*p) % ell]
        re += chi(p)*x
        im += chi(p)*y
    z = isqrt(re*re + im*im)
    return z-3*len(p_list), z+1+3*len(p_list)


def check():
    R,H,M,k,t = 2**18,2**16,96,18,45
    P = [p for p in primes_up_to(R+H) if p>R]
    erase = set(Random(220551).sample(P,t))
    ordered = defaultdict(list)
    for p in P: ordered[p%M].append(p)
    switches = []
    for cls in ordered.values():
        for start in range(0,len(cls)-k+1,k):
            group = cls[start:start+k]
            if sum(p in erase for p in group) == 1: switches.append(group)
    fixed = erase - {p for group in switches for p in group}
    L=int(log(R)**2)+1
    denoms=[q for q in primes_up_to(2*L) if q>=L]
    best=(-10**10,None)
    for ell in denoms[:7]:
        m0=Counter()
        for p in P: m0[p*p%ell]+=chi(p)
        h2={p:p*p%ell for p in set(fixed).union(*(set(gr) for gr in switches))}
        w=[cmath.exp(2j*pi*j/ell) for j in range(ell)]
        for a in range(1,ell):
            roots=[w[(a*j)%ell] for j in range(ell)]
            full=sum(v*roots[j] for j,v in m0.items())
            direction=full.conjugate()/abs(full) if full else 1
            def dot(p): return chi(p)*(direction*roots[h2[p]]).real
            chosen=fixed.union(min(gr,key=dot) for gr in switches)
            delta=sum(chi(p)*roots[h2[p]] for p in chosen)
            growth=abs(full-delta)-abs(full)
            if growth>best[0]: best=(growth,(ell,a,chosen))
    ell,a,chosen=best[1]
    U=[p for p in P if p not in erase]; V=[p for p in P if p not in chosen]
    assert len(erase)==len(chosen)==t
    assert Counter(p%M for p in U)==Counter(p%M for p in V)
    maxima=0
    for cls in ordered.values():
        n=0
        for p in cls:
            n+=int(p not in erase)-int(p not in chosen)
            maxima=max(maxima,abs(n))
            assert abs(n)<=1
        assert n==0
    assert Counter((chi(p),p*p%M) for p in U)==Counter((chi(p),p*p%M) for p in V)
    roots=exact_roots(ell)
    bounds=[certified_norm(v,roots,a) for v in [P,U,V]]
    inc=(bounds[2][0]-bounds[0][1],bounds[2][1]-bounds[0][0])
    assert 5*inc[0] > 3*t*SCALE
    print(f'R={R} H={H} N={len(P)} M={M} k={k} removed={t} switchable={len(switches)}')
    print(f'All {M} residue counts and all-degree grid factors agree. Max prefix discrepancy={maxima}.')
    print(f'a/ell={a}/{ell}. Exact integer bounds below have common denominator {SCALE}.')
    print('Full, reference, selected norm intervals:', bounds)
    print('Increase in norm over full block at a/ell:', inc)
    print('PASS')

if __name__=='__main__': check()

"""Exact analytic-algebra witnesses; true Möbius/chi4, finite tables, no floating point."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def divs(n):
    return [j for j in range(1, n+1) if n % j == 0]


def mu(n):
    out = 1
    p = 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            out = -out
        p += 1
    return -out if n > 1 else out


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def direct(f,n):
    return sum(mu(j)*chi(j)*mu(n//j)**2*chi(n//j)*f[n//j]
               for j in divs(n) if j % 2 and (n//j)%2 and mu(n//j))


if __name__ == '__main__':
    P=(3,5,7)
    sf=sorted(prod(q) for k in range(4) for q in combinations(P,k))
    cells=[prod(p**j for p,j in zip(P,e)) for e in product(range(3), repeat=3)]
    divis={n: divs(n) for n in cells}
    linear={n:[(n//j,mu(j)*chi(j)*mu(n//j)**2*chi(n//j)) for j in divis[n] if mu(j)*mu(n//j)] for n in cells}
    def dct(f): return {n:sum(c*f[j] for j,c in pairs) for n,pairs in linear.items()}
    sets=[set(p for p,on in zip(P,bits) if on) for bits in product((0,1),repeat=3)]
    cases=0; strict=0; collisions=0
    weights={n:F(1,max(1,n//35)) if n<=500 else F(0) for n in cells}
    # Nonincreasing integer surrogate to exercise both a flat part and a cliff.
    for signs in product((1,-1), repeat=len(sf)):
        f=dict(zip(sf,signs)); c=dct(f)
        for n in cells:
            for p in P:
                if n%p and n*p*p in c:
                    assert c[n*p*p]+chi(p)*c[n*p]==-c[n]
        for S in sets:
            f0={r:f[prod(p for p in S if r%p==0)] for r in sf}
            folded=dct(f0)
            cost=lambda z: sum(weights[n]*abs(z[n]) for n in cells)
            gap=cost(c)-cost(folded); assert gap>=0
            exact=F(0)
            for n in cells:
                if any(n%p==0 for p in P if p not in S): continue
                for v in sf:
                    if any(v%p==0 for p in S): continue
                    z={b:chi(v//b)*c[n*v*b] for b in divis[v]}
                    assert sum(z.values()) == mu(v)*c[n] == folded[n*v*v]
                    w0=weights[n*v*v]
                    exact+=sum((weights[n*v*b]-w0)*abs(a) for b,a in z.items())
                    exact+=w0*(sum(abs(a) for a in z.values())-abs(sum(z.values())))
            assert gap==exact
            cases+=1; strict+=int(gap>0)
        base={n:f[1] for n in sf}; cb=dct(base)
        C0=sum(weights[r*r] for r in sf)
        assert cost(cb)==C0
        assert sum(weights[n]*abs(c[n]-cb[n]) for n in cells)<=2*(cost(c)-C0)
        # T9/T10: multilinear orthogonality at independent signs gives the
        # same diagonal as mean-square of the distinct true frequencies log j.
        v=105; lamb={3:F(1,2),5:F(2,3),7:F(3,5)}
        energy=F(0)
        for ep in product((-1,1), repeat=3):
            zs={p:1+t*lamb[p] for p,t in zip(P,ep)}
            value=sum(chi(v//b)*c[v*b]*prod(zs[p] for p in P if b%p==0) for b in sf)
            energy+=value*value/8
        assert energy==prod(1+t*t for t in lamb.values())
        collisions += int(any(c[n*3*3]+c[n*3] != -c[n] for n in cells if n%3 and n*9 in c))
    assert strict>0 and collisions>0
    for rule in [lambda n:1,mu,lambda n:chi(n),lambda n: -1 if n in (15,7) else 1]:
        f={r:rule(r) for r in sf}
        assert dct(f)=={n:direct(f,n) for n in cells}
    print(f'PASS 256 true sign tables; {cases} exact minimum-extension decompositions, '
          f'{strict} strict; wrong orientation detected in {collisions}/256 tables.')
    print(f'PASS T6 and translated-cube Parseval for every table; common quadratic budget {energy}.')
    # R2: a rule exactly matching mu on the pair layer has all pair signs +1.
    # A single colour for each prime is compulsory; independent edge colours
    # would (incorrectly) make every coefficient zero.
    vertices=(3,5,7,11,13,17,19,23)
    edges=list(combinations(vertices,2))
    scores=[]
    for colours in product((-1,1),repeat=len(vertices)):
        f=dict(zip(vertices,colours)); f[1]=-1
        f.update({p*q:1 for p,q in edges})
        scores.append(sum(abs(direct(f,p*q)) for p,q in edges))
    assert min(scores)==24 and max(scores)==56
    fake=sum(abs(1-(-1)-1+(-1)) for _ in edges)
    assert fake==0 and fake<min(scores)
    print('front: all 256 vertex colourings; exact minimum pair defect 24, '
          'maximum 56; inconsistent per-edge colours give impossible 0.')

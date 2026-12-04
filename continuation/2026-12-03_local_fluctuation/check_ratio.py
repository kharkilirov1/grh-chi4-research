"""Exact checks for the matching covariance. No floating point and no GRH."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod

blocks = (((17, 29), (19, 23)), ((41,53), (47,59)))
assert all(p%4 == 1 and q%4 == 3 for left,right in blocks for p in left for q in right)
X = 12000
D = 10**18
root2 = F(isqrt(2*D*D), D)
def expbounds(a,b):
    def terms(t):
        q = F(1)
        out = [q]
        for i in range(1,22):
            q *= t/i
            out.append(q)
        return out
    low, high = terms(a), terms(b)
    return sum(low), sum(high) + high[-1]*b/22/(1-b/23)

def endpoint(lo,hi):
    a,b = expbounds(lo,hi)
    yl,yu = (X*t.numerator//t.denominator for t in (a,b))
    assert yl == yu
    return yl
ends = [endpoint(F(1,4),F(1,4)),endpoint(root2/4,(root2+F(1,D))/4)]

mu = [1]*(max(ends)+1)
mu[0]=0
isp = [True]*(max(ends)+1)
for p in range(2, len(isp)):
    if isp[p]:
        for n in range(p, len(isp), p):
            if n!=p: isp[n]=False
            mu[n]*=-1
        for n in range(p*p,len(isp),p*p): mu[n]=0
def chi(n): return (1 if n%4==1 else -1) if n%2 else 0
def M(n): return mu[n]*chi(n)

# UFD oracle: non-identity alternatives have two orientations and exactly one edge.
opts = []
for left,right in blocks:
    opts.append([(1,1)] + [(u,v) for p in left for q in right for u,v in ((p,q),(q,p))])
allowed = {}
for choices in product(*opts):
    u,v = (prod(t[i] for t in choices) for i in (0,1))
    assert (u,v) not in allowed and gcd(u,v)==1
    allowed[u,v] = sum(t!=(1,1) for t in choices)
assert len(allowed)==81

# Represent sums of c_s sqrt(s) by rational dictionaries. In each term
# sqrt(mn) = gcd(m,n)*sqrt(u*v) with u*v squarefree.
def clean(d): return {s:q for s,q in d.items() if q}
def direct(Y,ab=False):
    ns=[n for n in range(X+1,Y+1) if M(n)]
    table=defaultdict(F)
    hits=[0]*3
    for m in ns:
        for n in ns:
            r=gcd(m,n); u=m//r; v=n//r
            k=allowed.get((u,v))
            if k is None: continue
            hits[k]+=1
            table[u*v]+=F(1 if ab else M(m)*M(n),r*u*v)
    return clean(table),hits

def harmonic(Y,ab=False,ignore_coprime=False):
    table=defaultdict(F)
    for (u,v),k in allowed.items():
        l=X//min(u,v)+1; h=Y//max(u,v)
        for r in range(l,h+1):
            if not r%2 or not mu[r] or (not ignore_coprime and gcd(r,u*v)!=1): continue
            table[u*v]+=F(1 if ab else (-1)**k,r*u*v)
    return clean(table)

def bounds(d):
    lo=hi=F(0)
    for s,c in d.items():
        z=isqrt(s*D*D)
        a,b = c*F(z,D),c*F(z+1,D)
        lo+=min(a,b); hi+=max(a,b)
    return lo,hi
def brief(x): return x.numerator*10**6//x.denominator

for Y in ends:
    sig,hits=direct(Y); ab,hits1=direct(Y,True)
    assert sig==harmonic(Y) and ab==harmonic(Y,True)
    assert hits==hits1 and min(hits)>0
    assert sig!=harmonic(Y,False,True)
    ls,us=bounds(sig); la,ua=bounds(ab)
    assert 0<ls and us<sig[1]<la
    print(f'X={X}, Y={Y}, hits at 0/1/2 swaps={hits}, units 1e-6: '
          f'signed>={brief(ls)}, diag={brief(sig[1])}, unsigned>={brief(la)}')

# Euler coefficient test by two routes: density for a primitive ratio versus
# multiplying local signed Laurent polynomials (also at nontrivial formal phases).
def omega_primes(n):
    return [p for L,R in blocks for p in L+R if n%p==0]
def add(a,b): return (a[0]+b[0], a[1]+b[1])
def times(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
for sg in (-1,1):
    for mode in (0,1,2):
        def phase(p): return ((1,0),(0,1),(-1,0),(0,-1))[mode*((p//3)%4)%4]
        def ph(u,v):
            a=(1,0)
            for p in omega_primes(u): a=times(a,phase(p))
            for p in omega_primes(v):
                b=phase(p); a=times(a,(b[0],-b[1]))
            return a
        formal={1:(1,0)}
        for choices in opts:
            nd={}
            for s,val in formal.items():
                for u,v in choices:
                    w=(F(1) if u==v else F(sg,(u+1)*(v+1)))
                    b=ph(u,v); key=s*u*v
                    nd[key]=add(nd.get(key,(0,0)),times(val,(w*b[0],w*b[1])))
            formal=nd
        independent={}
        for (u,v),k in allowed.items():
            ps=omega_primes(u*v)
            w=F(sg**k,u*v)*prod(F(p,p+1) for p in ps)
            val=ph(u,v); key=u*v
            independent[key]=add(independent.get(key,(0,0)),(w*val[0],w*val[1]))
        assert independent == formal

assert F(17,19)*F(29,23)==F(17,23)*F(29,19)
print('PASS: 81 UFD words; signed and unsigned density polynomials, 3 phases; '
      'opposite-control deltas; prime-sharing collision when two edges are allowed.')

cores=[(a,b) for a in (1,3,5,7,11,13) for b in (1,3,5,7,11,13) if gcd(a,b)==1]
fibres={}
for a,b in cores:
    for (u,v),k in allowed.items():
        assert gcd(a*b,u*v)==1 and gcd(a*u,b*v)==1 and (a*u,b*v) not in fibres
        fibres[a*u,b*v]=(a,b,k)
Y=ends[1]
expected={}
observed={}
ns=[n for n in range(X+1,Y+1) if M(n)]
for m in ns:
    for n in ns:
        r=gcd(n,m)
        tag=fibres.get((m//r,n//r))
        if tag is not None:
            a,b,_=tag; s=m*n//(r*r)
            key=(a,b,s); observed[key]=observed.get(key,F(0))+F(M(m)*M(n),r*s)
for (u,v),(a,b,k) in fibres.items():
    val=sum((F(M(a)*M(b)*(-1)**k,r*u*v) for r in range(X//min(u,v)+1,Y//max(u,v)+1)
             if mu[r] and r%2 and gcd(r,u*v)==1), F(0))
    if val:
        key=(a,b,u*v); expected[key]=expected.get(key,F(0))+val
assert clean(observed)==clean(expected)
assert len({(a,b) for (a,b,s),c in observed.items() if a!=b and c})>1
print(f'R5: {len(cores)} unique cores, {len(fibres)} disjoint ratios; '
      f'{len(clean(expected))} signed nonzero (core,radical) coefficients.')

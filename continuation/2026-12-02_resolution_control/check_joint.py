"""Exact finite checks: actual mu/chi/labels, inverse mark factors, joint Gram and graph budget.

The two sensors in finite_bulk use flat bins, NOT the original infinite kernel.
The limiting Dirichlet-series estimates and the Dickman law are not inferred here.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod


def mu_table(n):
    mu = [1]*(n+1)
    composite = bytearray(n+1)
    for p in range(2,n+1):
        if composite[p]:
            continue
        for a in range(p,n+1,p):
            mu[a] *= -1
            if a>p:
                composite[a] = 1
        for a in range(p*p,n+1,p*p):
            mu[a] = 0
    return mu


def labels(ps):
    return sorted(prod(p for p,k in zip(ps,bits) if k)
                  for bits in product((0,1),repeat=len(ps)))


def chi(n):
    return (0,1,0,-1)[n%4]


def local_coeff(n,pool,f,wrong=False):
    v = 1
    for p in pool:
        while n%p==0:
            n//=p
            v *= f(p) if wrong and p==3 else -f(p)
    return v if n==1 else 0


def summed_marks(mu):
    ps, xs = (3,5,7), (25,81,200,495)
    bs = labels(ps)
    bad = passed = 0
    for mode in range(4):
        def f(a):
            if not a%2:
                return 0
            return (mu[a]**2,mu[a],mu[a]**2*chi(a),mu[a]*chi(a))[mode]
        A = [0]
        for a in range(1,max(xs)+1):
            A.append(A[-1]+f(a))
        for x,b in product(xs,bs):
            direct = sum(f(a) for a in range(1,x+1) if gcd(a,prod(ps))==b)
            def stripped(wrong=False):
                return f(b)*sum(local_coeff(v,ps,f,wrong)*A[x//(b*v)]
                                for v in range(1,x//b+1))
            assert stripped()==direct
            bad += stripped(True)!=direct
            passed += 1
    assert bad
    print(f"PASS {passed} aggregate mark identities; reversed prime-3 inverse"
          f" rejected in {bad} cases.")


def finite_bulk(mu):
    ps = (3,5,7,11)
    bs = labels(ps)
    P = prod(ps)
    X = 30000
    cells = {(b,e,d): [0,0] for b,e,d in product(bs,(1,-1),(1,-1))}
    rough = {b:0 for b in bs}
    for a in range(X+1+(X%2),2*X+1,2):
        if mu[a]:
            b = gcd(a,P)
            cells[b,mu[a],chi(a)][int(2*a>3*X)] += mu[a]*chi(a)
            rough[b]+=1
    # f(b)=1/b weights for labels; 4 equally likely signs over each row:
    # compare the total normalized empirical count on these finite bins.
    Z = sum(Q(1,b) for b in bs)
    count = sum(rough.values())
    tv = sum(abs(Q(rough[b],count)-1/(b*Z)) for b in bs)/2
    fake = sum(abs(Q(rough[b],count)-Q(1,len(bs))) for b in bs)/2
    assert tv < Q(1,50) and fake > Q(1,4)
    sign_cols = [(1,1),(1,-1),(-1,1),(-1,-1)]
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    gross = neg = 0
    for b,c in product(bs,repeat=2):
        for e,d in sign_cols:
            for v,w in sign_cols:
                z = dot(cells[b,e,d],cells[c,v,w])
                assert z*e*d*v*w >= 0
                gross+=abs(z)
                neg+=max(-z,0)
    total = [sum(v[i] for v in cells.values()) for i in range(2)]
    assert gross-2*neg==dot(total,total)
    assert neg>Q(49,100)*gross
    print(f"PASS true two-bin counts at X={X}; tag TV={tv}, uniform-label"
          f" null TV={fake}; signed Gram sum {gross-2*neg}, absolute {gross}.")


def degree_extremum():
    ps = (3,5)
    bs = labels(ps)
    P = prod(ps)
    W = [P//b for b in bs]
    Z = sum(Q(1,b) for b in bs)
    for b,w in zip(bs,W):
        prob = prod(Q(1,p+1) if b%p==0 else Q(p,p+1) for p in ps)
        assert Q(1,b)/Z==prob
    best = [0]*5
    n=len(bs)
    rows = [(j,j.bit_count(),sum(W[k] for k in range(n) if j>>k&1))
            for j in range(1<<n)]
    for masks in product(rows,repeat=n):
        m=max(max(j[1] for j in masks),
              max(sum(j[0]>>k&1 for j in masks) for k in range(n)))
        best[m]=max(best[m],sum(w*j[2] for w,j in zip(W,masks)))
    for m in range(1,n+1):
        best[m]=max(best[m],best[m-1])
        h=sum(Q(1,b) for b in bs if b<=m)
        assert h*h <= Q(best[m],P*P) <= (h+1)**2
    assert best[1]==sum(w*w for w in W)
    assert best[-1]==sum(W)**2
    star = max(W)*sum(W)
    assert star>best[1]               # dropping the column degree is NOT allowed
    assert best[2] > sum(w for b,w in zip(bs,W) if b<=2)**2
    print(f"PASS all 2^16 labelled graphs; exact degree budgets in units"
          f" 1/{P*P}: {best[1:]}, row-only star {star} > {best[1]}.")


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    mu=mu_table(60000)
    summed_marks(mu)
    finite_bulk(mu)
    degree_extremum()

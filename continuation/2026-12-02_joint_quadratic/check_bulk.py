"""Exact finite controls for disjoint arithmetic sign classes on a horizontal slice.
True mu, chi_4 and n^-1/2. Compact elementary model of the two smoothing weights.
"""
from fractions import Fraction as F
from functools import lru_cache

def chi(n):
    return (0,1,0,-1)[n%4]

@lru_cache(None)
def mu(n):
    p,k=2,0
    while p*p<=n:
        if n%p==0:
            n//=p
            if n%p==0:
                return 0
            k+=1
        p+=1
    return (-1)**(k+(n>1))

labels=[(1,1),(1,-1),(-1,1),(-1,-1)]

def unit(a,X):
    return F(min(max(a-X,0),X),X)

def signs():
    for n in range(1,5000):
        m,c=mu(n),chi(n)
        for e,z in labels:
            # Test the exact four-way indicator even at nonsquarefree/even integers.
            assert 4*int((m,c)==(e,z))==m*m*int(n%2==1)+z*m*m*c+e*m*int(n%2==1)+e*z*m*c
    print("four-class indicator: 19996 exact identities")

def five():
    # Integer cutoff model X < a <= 2X. Test outside the front as well: q=3 and
    # an a beyond the transition must have nonzero coefficient somewhere.
    X,N=18,230
    saw_tail=saw_q=False
    for n in range(1,N+1):
        sectors={w:F() for w in labels}
        T=F(); J=F();comp=F(int(n==1))
        contrasts=[F() for _ in range(4)]
        for a in range(1,n+1):
            if n%a:continue
            m=mu(a); c=chi(a); v=m*c*chi(n//a)
            y=unit(a,X)
            J+=v*y
            if a<=2*X:
                comp-=v
            if not v or a<=X:continue
            if a>2*X:
                T+=v
                saw_tail=True
            else:
                sectors[m,c]+=v*y
                saw_q|=(n//a>1)
                for j,w in enumerate((m*c,m*m,m*m*c,m)):
                    contrasts[j]+=chi(n//a)*w*y
        assert J==T+sum(sectors.values()) and comp==T
        assert contrasts==[
            sum(sectors.values()),
            sum(e*z*sectors[e,z] for e,z in labels),
            sum(e*sectors[e,z] for e,z in labels),
            sum(z*sectors[e,z] for e,z in labels)]
    assert saw_q and saw_tail
    print("five sectors, four contrasts and tail complement: 230 output coefficients")

def gram():
    # k(t)=e^(-t/2) on [0,log 2), zero outside. Then n^(-1/2) k(t-log n)
    # equals e^(-t/2) on [log n,log(2n)), so the Gram weights below are exact.
    # At log(3X/2)<=t<log(2X) all genuine nonzero terms have q=1.
    X=600
    run=[0]*4
    G=[[F() for _ in labels] for _ in labels]
    E=F(); unsigned=F()
    for n in range(X+1,2*X):
        e,z=mu(n),chi(n)
        if e and z:run[labels.index((e,z))]+=e*z*(n-X)
        if 2*n<3*X:continue
        weight=F(1,X**2*n*(n+1))
        for i in range(4):
            for j in range(4):
                G[i][j]+=run[i]*run[j]*weight
        E+=sum(run)**2*weight
        unsigned+=sum(abs(v) for v in run)**2*weight
    diag=sum(G[i][i] for i in range(4))
    cross=sum(G[i][j] for i in range(4) for j in range(4) if i!=j)
    assert diag and E and E==diag+cross
    for i,(e,z) in enumerate(labels):
        for j,(a,b) in enumerate(labels):
            assert G[i][j]*e*z*a*b>0
    assert unsigned>diag
    assert F(95,100)<-cross/diag<1
    assert E*25<diag
    print("inside bulk: 0.95 < -cross/diagonal < 1; all 16 Gram signs matched; unsigned cross > 0")

if __name__=="__main__":
    signs()
    five()
    gram()

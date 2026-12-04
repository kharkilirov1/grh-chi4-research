"""Exact arithmetic, true chi/mu and square-root atoms. A finite test, not a GRH test."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import prod

D, T, R = 4, 300, 2
P = (7, 11, 13)

def mu(n):
    p, k = 2, 0
    while p*p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            k += 1
        p += 1
    return (-1)**(k+(n>1))

def chi(n):
    return (0, 1, 0, -1)[n%4]

def part(n):
    m=1
    for p in P:
        while n%p==0:
            m*=p
            n//=p
    return m

# Kernel k(t)=e^(-t/2) for 0<=t<log R. Its translated, n^(-1/2)-
# weighted atom is e^(-t/2) times 1_[log n, log(Rn)). This makes exact
# inner products rational without deleting the genuine square-root weights.
def gram(i,j):
    lo, hi=max(i,j), min(R*min(i,j),T)
    return F(1,lo)-F(1,hi) if lo<hi else F(0)

def coeffs(which=part):
    sectors=defaultdict(lambda: defaultdict(int))
    for a in range(D,T+1):
        h=mu(a)*chi(a)
        if not h:
            continue
        for q in range(1, T//a+1, 2):
            sectors[which(q)][a*q]+=h*chi(q)
    return {m:{n:v for n,v in sec.items() if v} for m,sec in sectors.items()}

def dot(u,v):
    return sum((x*y*gram(i,j) for i,x in u.items() for j,y in v.items()),F(0))

def event_integral(secs):
    events=defaultdict(lambda: defaultdict(int))
    for m,w in secs.items():
        for n,h in w.items():
            events[n][m]+=h
            events[min(R*n,T)][m]-=h
    vals=defaultdict(int)
    E,diag,cross=F(0),F(0),F(0)
    last=1
    for pt,event in sorted(events.items()):
        mass=F(1,last)-F(1,pt)
        E+=sum(vals.values())**2*mass
        diag+=sum(v*v for v in vals.values())*mass
        cross+=2*sum(v*w for v,w in combinations(vals.values(),2))*mass
        for m,z in event.items():
            vals[m]+=z
        last=pt
    return E,diag,cross

def main():
    secs=coeffs()
    unit=secs[1]
    assert any(secs[7].values())
    for m,w in secs.items():
        assert w=={m*n:chi(m)*v for n,v in unit.items() if m*n<=T}
    # Each Y divisor of the product gives the inclusion-exclusion sector U_1.
    total=defaultdict(int)
    for w in secs.values():
        for n,v in w.items():total[n]+=v
    ie=defaultdict(int)
    for r in range(len(P)+1):
        for pp in combinations(P,r):
            h=prod(pp)
            for n,v in total.items():
                if h*n<=T:ie[h*n]+=(-1)**r*chi(h)*v
    assert {n:v for n,v in ie.items() if v}==unit
    # Null twin: reversed real character at 7 destroys the sign of its replica.
    assert secs[7]!={7*n:-chi(7)*v for n,v in unit.items() if 7*n<=T}
    # Another collision control: marking the OUTPUT n in place of q is different.
    assert any(part(n)!=m for m,w in secs.items() for n in w)
    E,diag,cross=event_integral(secs)
    c2=2*sum(dot(u,v) for u,v in combinations(secs.values(),2))
    assert E==dot(total,total) and diag==sum(dot(w,w) for w in secs.values())
    assert cross==c2==E-diag
    assert F(47,100)<-cross/E<F(48,100)
    assert event_integral(coeffs(lambda q:1))[2]==0
    # Replacing every sign by its absolute value gives nonnegative cross terms.
    fake={m:{n:abs(v) for n,v in sec.items()} for m,sec in secs.items()}
    assert event_integral(fake)[2]>0
    # Output-square two-coordinate shift with the same p at the earlier scale.
    def J(n,cut):
        return sum(mu(a)*chi(a)*chi(n//a) for a in range(1,n+1) if n%a==0 and a>=cut)
    p=3
    cut=6  # At cut=4 the excluded divisors 1 and 3 cancel on every multiple of 9.
    def V(n,cut):
        return int(n%(p*p)==0)*J(n,cut)
    for n in range(1,T+1):
        lhs=V(n,cut) - (chi(p)*V(n//p,F(cut,p)) if n%p==0 else 0)
        rhs=(J(n//(p*p),cut)-J(n//(p*p),F(cut,p))) if n%(p*p)==0 else 0
        assert lhs==rhs
    assert all(V(n,D)==0 for n in range(1,T+1))
    assert V(45,cut)!=0
    print("output p^2 shift: 300 exact signed identities, nonzero sector")
    print(f"full tuples up to aq={T}, classes={len(secs)}: replica/inclusion-exclusion OK; two exact Gram routes agree")
    print("47/100 < -cross/E < 48/100; wrong 7-sign and output mark rejected; all-positive cross > 0; no-mark cross = 0")

if __name__=="__main__":
    main()

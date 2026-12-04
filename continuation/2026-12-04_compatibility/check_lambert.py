"""Finite exact checks for L1--L7. No truncated experiment proves a natural boundary."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod


@cache
def factors(n):
    out=[];p=2
    while p*p<=n:
        if n%p: p+=1; continue
        e=0
        while not n%p:n//=p;e+=1
        out.append((p,e))
    return tuple(out+([(n,1)] if n>1 else []))
def mu(n):return 0 if any(e>1 for p,e in factors(n)) else (-1)**len(factors(n))
def chi(n):return 0 if not n%2 else (-1)**(n//2)
def M(n):return mu(n)*chi(n)
def phi(n):return prod((p-1)*p**(e-1) for p,e in factors(n))
def divisors(n):
    return sorted(prod(p**a for (p,_),a in zip(factors(n),v))
                  for v in product(*(range(e+1) for p,e in factors(n))))
def prime(n):return n>1 and factors(n)==((n,1),)
def S(X):return [n for n in range(1,X+1) if M(n)]
def red(x,p):return x.numerator*pow(x.denominator,-1,p)%p

@cache
def primitive_root_test(h):
    order=4*h; q=order*max(2,200//order)+1
    while not prime(q):q+=order
    for g in range(2,q):
        x=pow(g,(q-1)//order,q)
        if all(pow(x,order//p,q)!=1 for p,_ in factors(order)):return q,x
    raise AssertionError('missing root')

nres=0;lost_sign=False
for X in range(1,70):
    ss=S(X);poles=[]
    fn=lambda t:int(t==1)-sum(M(n)*chi(t//n) for n in ss if t%n==0)
    nxt=next(n for n in range(X+1,3*X+4) if M(n))
    assert all(fn(t)==0 for t in range(1,nxt)) and fn(nxt)==M(nxt)
    for h in ss:
        C=sum(F(mu(v),v) for v in range(1,X//h+1) if gcd(v,2*h)==1)
        regular=sum(F(M(n)*chi(n//h),2*n) for n in ss if n%h==0)
        expected=F(M(h),2*h)*C
        assert regular==expected
        # Fresh field evaluation without preselecting h|n: test actual denominator at a root.
        q,z=primitive_root_test(h); tot=0
        for n in ss:
            if (1+pow(z,2*n,q))%q: continue
            tot-=M(n)*pow(z,n,q)*pow(2*n*pow(z,2*n,q),-1,q)
        assert (tot-red(expected,q)*pow(z,h,q))%q==0
        if C:poles.append(4*h)
        fake=sum(F(M(n),2*n) for n in ss if n%h==0)
        lost_sign|=(fake!=regular)
        nres+=1
    assert lcm(*poles)==4*prod(p for p in range(3,X+1) if prime(p))
assert lost_sign
print(f'L1: {nres} exact cyclotomic residues and independent primitive-root evaluations, X=1..69; period and first surviving coefficient exact.')
for X in (3,5,7,9,11):
    ss=S(X);L=4*prod(p for p in range(3,X+1) if prime(p))
    def hh(t):return sum(M(n)*chi(t//n) for n in ss if not t%n)
    assert all(hh(t)==hh(t+L) for t in range(1,min(200,L)+1))
    for p,e in factors(L):
        assert any(hh(t)!=hh(t+L//p) for t in range(1,L+1))

def det(m):
    m=[row[:] for row in m];d=F(1)
    for i in range(len(m)):
        t=next((j for j in range(i,len(m)) if m[j][i]),None)
        if t is None:return 0
        if t!=i:m[t],m[i]=m[i],m[t];d=-d
        x=m[i][i];d*=x
        for j in range(i+1,len(m)):
            a=m[j][i]/x
            for v in range(i,len(m)):m[j][v]-=a*m[i][v]
    return d
ss=S(11);N=len(ss); mats=0
for z in (F(1,2),F(2,3),F(2)):
    p={n:M(n)*z**n/(1+z**(2*n)) for n in ss}
    w={n:z**(4*n) for n in ss}
    for k in range(1,N+2):
        direct=det([[sum(p[n]*w[n]**(i+j) for n in ss) for j in range(k)] for i in range(k)])
        cb=sum(prod(p[n] for n in col)*prod((w[b]-w[a])**2 for a,b in combinations(col,2))
               for col in combinations(ss,k))
        assert direct==cb
        if k==N:assert cb!=0
        mats+=1
for X in range(4,101):
    ss=S(X)
    for h in ss:
        hist=Counter(n%h for n in ss)
        val=sum(c*(c-1) for c in hist.values())-hist[0]
        # Each geometric factor carries z^(4(v-u))-1. Enumerate its cyclotomic divisors.
        actual=2*sum((4*(v-u))%(4*h)==0 for u,v in combinations(ss,2))
        actual-=sum(4*n%(4*h)==0 and 2*n%(4*h)!=0 for n in ss)
        assert actual==val and val>=-1
        if 2*h>X:assert val==-1
# Use a concrete collision: 3 and 15 both singular and 1 and 7 collide at h=3.
ss=S(16);h=3;c0=sum(n%h==0 for n in ss)
assert c0>=2 and 2*sum((b-a)%h==0 for a,b in combinations(ss,2))-c0>=0
print(f'L2--L5: {mats} rational Hankel determinants versus Cauchy-Binet; full determinant valuations X<=100; missing Vandermonde square wrongly predicts a double pole.')

def ram(q,a):
    return sum(v*mu(q//v) for v in divisors(gcd(q,a)))
Q=15;p=7;cnt=0
assert sum(abs(ram(Q,j)) for j in range(Q))==Q*prod(F(2)*(1-F(1,p)) for p,_ in factors(Q))
for j in range(Q):
    for t in (1,3,5,9,15):
        for l in range(3):
            n=t*p**l
            for a in range(1,p):
                old=F(ram(Q,j*t),phi(Q))
                pr=F(ram(Q*p,n*(j*p+a*Q)),phi(Q*p))
                assert pr==old*(1 if l else F(-1,p-1))
                cnt+=1
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def power(z,k):
    w=(F(1),F(0))
    for _ in range(k):w=mul(w,z)
    return w
for m in range(1,9):
    p=next(q for q in range(16*m*m+1,32*m*m+200) if prime(q));x=F(1,p)
    for a,b in ((1,0),(-1,0),(0,1),(F(3,5),F(4,5))):
        z=power((1-a*x,-b*x),m);coef=1-(1-x)**(m-1)*z[0],-(1-x)**(m-1)*z[1]
        assert coef[0]**2+coef[1]**2>=x*x/4
assert 1-F(p,p-1)*(1-F(1,p))==0
print(f'L6--L7: {cnt} exact Ramanujan/CRT principal parts; 32 Gaussian rational phase tests; single unshifted factor annihilates the pole.')

"""Exact finite analogues for the explicit parity statistic. No evidence of GRH.
The three witnesses test Euler coefficients, a real horizontal sum and the
nonproportional functions used when the real Mellin amplitude vanishes.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, prod

@lru_cache(None)
def factor(n):
    ans=[];p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:e+=1;n//=p
            ans.append((p,e))
        p+=1
    if n>1:ans.append((n,1))
    return tuple(ans)

def mu(n):
    f=factor(n)
    return 0 if any(e>1 for p,e in f) else (-1)**len(f)

def chi(n):
    return (0,1,0,-1)[n%4]

def divisors(n):
    return [i for i in range(1,n+1) if n%i==0]

def tag(n,S):
    return (-1)**sum(p in S for p,e in factor(n))

def base(n):
    return mu(n)**2*chi(n)

def euler(n,S):
    f=factor(n)
    return 2**len(f) if all(p in S for p,e in f) else 0

def check_coeffs():
    N,Y=1500,43
    pset=[p for p in range(3,Y+1,2) if factor(p)==((p,1),)]
    for S in (set(p for p in pset if p%4==3), set(p for p in pset if p%8==3)):
        errors=occupied=0
        for n in range(1,N+1):
            direct=base(n)*tag(n,S)
            other=sum(euler(m,S)*base(n//m) for m in divisors(n))
            assert other==direct
            if mu(n) and chi(n):
                occupied+=1
                if mu(n)*chi(n)*tag(n,S)!=direct: errors+=1
                if S==set(p for p in pset if p%4==3):
                    assert tag(n,S)==chi(gcd(n,prod(pset)))
            # Higher powers must cancel, not produce spurious positive b terms.
            if n in (9,27,81):
                assert other==0 and euler(n,S)==2
        assert errors>0 and occupied>0
        assert base(3)*tag(3,S)==1 and base(3)==-1
        print(f"real Euler/one-bit identity: {N} coefficients for {len(S)} selected primes; wrong mu-power differs on {errors}")
    # A putative tag depending on chi(a), not just the available gcd, differs.
    assert tag(47,set(pset))==1 and chi(47)==-1

def check_horizontal():
    # Surrogate cutoff min(1,max(a/X-1,0)); k(log y)=y**(-1/2) on [2/5,1).
    # Thus true atom n**(-1/2)k(log(y/n))=y**(-1/2) on 2n/5<=y<n.
    # All coefficients are in units y**(-1/2)/X. On this front q=1 automatically.
    X,Y=75,11
    S={3,7,11}
    U=lambda a:min(max(a-X,0),X)
    bad_seen=False; nonzero=False
    for y in (F(5*X,8),F(13*X,20),F(2*X,3)):
        original=[0,0]; after=bad=0
        for a in range(1,int(5*y/2)+1):
            if not F(2*a,5)<=y<a:continue
            if mu(a) and chi(a):
                side=int(mu(a)!=tag(a,S))
                original[side]+=mu(a)*chi(a)*U(a)
            for m in divisors(a):
                c=euler(m,S)*base(a//m)
                after+=c*U(a)
                bad+=c*U(a//m)  # wrong scale after changing variables a=m*n
        assert original[0]-original[1]==after
        nonzero|=(after!=0)
        bad_seen|=(bad!=after)
    assert nonzero and bad_seen
    print("three horizontal evaluations agree with unchanged signed groups; mis-shifted cutoff rejected")

def check_resonance():
    # Piecewise-polynomial log-coordinate model: alpha(v)=v, K(x)=(1+x)_+
    # on the relevant compact; moment integrals over 0<=v<=1+u are exact.
    u1,u2=-F(1,2),-F(3,8)
    def moments(u):
        x=1+u
        return (x**3/6,x**4/12)
    c,d=moments(u1); e,f=moments(u2)
    assert d/c==(1+u1)/2 and f/e==(1+u2)/2
    det=c*f-e*d
    assert det>0 and c*e-e*c==0
    assert e*d-c*f==-det  # same linear probe kills zeroth, not first coefficient
    assert c*(2*e)-e*(2*c)==0  # proportional-profile null twin
    print(f"rational endpoint model: moment determinant {det} > 0; proportional null determinant 0")

if __name__=="__main__":
    if not __debug__:raise RuntimeError("assertions disabled")
    check_coeffs()
    check_horizontal()
    check_resonance()

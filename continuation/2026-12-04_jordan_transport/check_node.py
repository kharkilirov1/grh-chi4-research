"""Interval checks of the Jordan conductor zero and its transport, using Arb."""
from fractions import Fraction as F
from math import gcd
from flint import arb,fmpq,ctx


def ball(fr): return arb(fmpq(fr.numerator,fr.denominator))
def chi(n): return (0,1,0,-1)[n%4]
def H(v): return (v**3-3*v)*(-v*v/2).exp()


def D(q,u):
    # Used at real u>=1.70, also at the transported point p*u.
    assert u>arb("1.69")
    v=41*u
    tail=2*v**3*(-v*v/2).exp()
    return sum((chi(h)*H(h*u) for h in range(1,40,2) if gcd(h,q)==1),arb(0))+arb(0,tail)


def root(q):
    l=F(170,100);r=F(175,100)
    for _ in range(94):
        m=(l+r)/2; t=D(q,ball(m))
        assert t>0 or t<0
        if t>0: r=m
        else: l=m
    return ball((r+l)/2)+arb(0,ball((r-l)/2))


def main():
    ctx.prec=540
    u0=arb(3).sqrt()
    # Numeric margins in the analytic proof, rounding outwards.
    first=3*(arb(7)/4*3)**4*(-(arb(17)/10*3)**2/2).exp()
    assert first<arb("0.006") and first>arb("0.005")
    for q,l in ((1,3),(3,5),(15,7),(105,11),(1155,13)):
        x=D(q,u0)
        ratio=x/(chi(l)*H(l*u0))
        assert arb("0.99")<ratio<arb("1.01")
        print("q =",q," first allowed h>1 =",l," anchored D_q(sqrt(3)):",x.str(10))
    for q,p in ((1,3),(1,5),(15,7),(105,11)):
        u=arb(173)/100
        assert (D(q*p,u)-D(q,u)+chi(p)*D(q,p*u)).contains(0)
        assert not (D(q*p,u)-D(q,u)-chi(p)*D(q,p*u)).contains(0)
    lo=root(3); hi=root(1)
    assert lo<u0<hi
    # Fixed prime q=101. Intentionally choose a physical scale near its own zero,
    # then reconstruct the ENTIRE row directly over true lattice sites.
    q=101; u=root(q)+arb("1e-8"); Y=2*q*u/arb.pi()
    N=2100
    x=arb(0); single=arb(0); a=26
    assert 4*a-q==3
    for n in range(1,N+1,2):
        w=chi(n)*n**3*(-arb(n*n)/(2*Y**2)).exp()
        x+=w*((q if n%q==0 else 0)-1)
        single+=w*(2*arb.pi()*n*a/q).cos()
    tail=(-arb(N)**2/(2*Y**2)).exp()*(Y**2*N*N+2*Y**4)
    x+=arb(0,q*tail);single+=arb(0,tail)
    rhs=-(2*arb.pi()).sqrt()*Y**4*chi(q)*D(q,u)/2
    assert (x-rhs).contains(0) and not (x+rhs).contains(0)
    assert abs(single)>1000*abs(x) and abs(x)>0
    print("q=101 signed full row before multiplying by t_q:",x.str(12),
          "; one true primitive numerator / signed full row:",abs(single/x).str(10))
    print("4 prime transports verified in balls; reversed signs rejected. Node brackets: q=3",lo.str(17),"q=1",hi.str(17))


if __name__=="__main__":
    main()

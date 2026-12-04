"""Exact recurrence, rank-one jet control and optional Arb tests of both height regimes.

The infinite strip is proved in DIFFERENTIAL_RU.md, not by the finite tests.
"""
from fractions import Fraction as F
from math import comb, factorial
import argparse


def chi(n):
    return (0,1,0,-1)[n%4]


def coefficients(r):
    a=[1]
    for j in range(r):
        b=[0]*(len(a)+1)
        for i,c in enumerate(a):
            b[i]+=(2*j+1)**2*c
            b[i+1]-=c
        a=b
    return a


def exact():
    checks=0
    for r in range(11):
        m=2*r+1
        a=coefficients(r)
        for n in range(1,100):
            direct=0 if n%2==0 or n<m else (-1)**((n-m)//2)*comb((n-m)//2+m-1,m-1)
            spectral=F(chi(n)*sum(c*n**(2*j) for j,c in enumerate(a)),4**r*factorial(2*r))
            assert direct==spectral
            checks+=1
    # Actual frequency 3 for m=3: f^3 starts +e^-3t, not (f+f'')/8.
    assert chi(3)*(1+3**2)!=8
    # Mixture-placebo polynomial 1+z+z^3 has one negative real root (-1,0);
    # therefore each conjugate root has modulus >1, whereas all single translates
    # multiply a Mellin transform by an exponential with no zeros.
    p=lambda x:1+x+x**3
    q1,q2=F(-69,100),F(-68,100)
    assert p(q1)<0<p(q2)
    print(f"exact: {checks} actual additive vs shifted-beta coefficients;"
          f" wrong derivative sign rejected; control roots |z|>sqrt(100/69)")


def arb_test():
    from flint import arb,acb,ctx
    ctx.prec=600
    pi=arb.pi()
    cv=lambda x: arb(x.numerator)/x.denominator if isinstance(x,F) else arb(x)
    def beta(s):
        return (s.zeta(acb(1)/4)-s.zeta(acb(3)/4))/(acb(4)**s)
    def physical(r,s):
        # Actual 2^(2r+1) I_(2r+1); reflect negative arguments rather than taking
        # the highly oscillatory real integral over t. Independent algebra above.
        a=coefficients(r)
        poly=acb(0)
        poch=acb(1)
        scale=acb(1)
        for l,c in enumerate(a):
            poly+=abs(c)*poch*scale*beta(1-s+2*l)
            poch*=(1-s+2*l)*(2-s+2*l)
            scale*=(2/pi)**2
        return pi*(acb(2)/pi)**(1-s)*poly/(factorial(2*r)*(pi*s/2).sin())
    def saddle(h):
        # Exact rational brackets; every bisection sign is proved with Arb.
        l,r=F(0),F(2)
        hv=cv(h)
        for _ in range(330):
            z=(l+r)/2
            y=cv(z)
            v=hv*(2*hv*y).sinh()-(2*y).sin()
            if v>0: r=z
            else:
                assert v<0
                l=z
        y=arb(cv((l+r)/2),cv((r-l)/2))
        w=acb(hv,1)
        u=y*(w*(w*y).tanh()).imag
        dh=hv**2*(w*w/(w*y).cosh()**2+acb(0,u/y**2))
        assert dh.real>0
        return hv,w,y,u,dh
    sigma=arb(3)/4
    for h in [F(1,2),F(1,8),F(1,32)]:
        hv,w,y,u,dh=saddle(h);err=[]
        for m in [31,63]:
            s=acb(sigma,m*u)
            actual=physical((m-1)//2,s)
            approx=(
                w**s * y**(sigma-1) * acb(0,m*u*y.log()).exp() * (w*y).cosh()**(-m) *
                hv * (2*pi/(m*dh)).sqrt())
            quot=actual/approx
            assert not actual.contains(0) and abs(quot-1)<arb(1)/10
            assert abs(quot*hv-1)>arb(1)/3  # dropping the bandwidth h
            err.append(abs(quot-1))
        assert err[1]<err[0]
        print(f"Arb: h={h}, gamma/m={u.str(6)}, Re D={dh.real.str(6)},"
              f" |true/rotated saddle-1| at m=31,63: {err[0].str(6)}, {err[1].str(6)}")
    err=[]
    for m in (31,63):
        tau=arb(m).sqrt()/2
        s=acb(sigma,tau)
        normalized=2*physical((m-1)//2,s)*(acb(m)/2)**(s/2)/(s/2).gamma()
        err.append(abs(normalized-(-tau*tau/(12*m)).exp()))
    assert err[0]>err[1]>0
    print(f"Arb: low-height Gaussian profile errors {err[0].str(7)}, {err[1].str(7)}")
    # Direct monotonic interval quadrature for the actual normalized log jet.
    # Probability of each cell is an Erlang tail difference. No CLT is used.
    k=2**128
    boxes=[]
    for j in (5,33,80):
        def surv(x):
            z=sigma*x
            term=arb(1);val=term
            for n in range(1,j+1):
                term*=z/n
                val+=term
            return (-z).exp()*val
        def g(x):
            return ((-x).exp().cosh()**(-k))
        low=arb(0);upp=arb(0)
        p0=arb(1);g0=g(arb(0))
        for i in range(1,421):
            x=arb(i)/4
            p1=surv(x);g1=g(x)
            low+=g0*(p0-p1);upp+=g1*(p0-p1)
            p0,g0=p1,g1
        low+=g0*p0;upp+=p0
        extra=arb(1).cosh()**(-k)*(sigma/(k*arb(1).tanh()-sigma))**(j+1)
        boxes.append((low-extra,upp+extra))
    assert boxes[0][1]<arb("0.00001")
    assert boxes[1][0]>arb(".4") and boxes[1][1]<arb(".65")
    assert boxes[2][0]>arb(".999")
    print("Arb: normalized positive-axis jets k=2^128, j=5/33/80 in "
          "<1e-5, (0.4,0.65), >0.999 (including t>1 tail)")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--arb",action="store_true")
    args=p.parse_args()
    exact()
    if args.arb: arb_test()

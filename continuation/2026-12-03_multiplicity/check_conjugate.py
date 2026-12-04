"""Finite exact/Arb controls for conjugate Euler factors and one sharp tilted cut.

No zero of beta is assumed or found by this checker. --arb uses actual phases
p^(i gamma) for one fixed real gamma on a finite set of genuine odd primes.
"""
from fractions import Fraction as F
from itertools import product
from math import prod
import argparse


def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c


def power(a,k):
    c=[1]
    for j in range(k):
        c=mul(c,a)
    return c


def chi(p):
    return (0,1,0,-1)[p%4]


def exact():
    pairs=[(3,F(3,5)),(5,F(-7,25)),(7,F(-12,13)),(11,F(0))]
    for m in range(1,5):
        for p,cs in pairs:
            local=power([1,-2*chi(p)*cs,1],m)
            pos=power([1,2*abs(cs),1],m)
            assert list(map(abs,local))==pos
    # For phase i (at prime 3 this is realized by gamma=pi/(2 log 3)),
    # (1+iX)^3(1-iX)=(1+X^2)(1+2iX-X^2); these moduli are integers.
    unbalanced_mod=[1,2,0,2,1]
    balanced=power([1,0,1],2)
    assert sum(unbalanced_mod)==6>sum(balanced)==4
    assert unbalanced_mod[2]==0<balanced[2]==2
    print("exact: 16 signed prime powers pass; 3:1 absolute total 6 vs 2:2 total 4,"
          " coefficientwise false (0 vs 2)")


def arb_test():
    from flint import arb,acb,ctx
    ctx.prec=160
    ps=(3,5,7,11)
    gamma=arb(5)/7
    eta=arb(1)/4
    head=3500
    m=2
    # Build each of the four channels independently as an actual Dirichlet
    # polynomial on all squarefree products, not via abs(cos).
    def channel(sign):
        d={1:acb(1)}
        for p in ps:
            x=-chi(p)*acb(0,sign*gamma*arb(p).log()).exp()
            d.update({n*p:z*x for n,z in list(d.items())})
        return d
    def dc(a,b):
        ret={}
        for n,x in a.items():
            for r,y in b.items():
                if n*r<=head:
                    ret[n*r]=ret.get(n*r,acb(0))+x*y
        return ret
    actual={1:acb(1)}
    for sg in (1,1,-1,-1):
        actual=dc(actual,channel(sg))
    raw=sum((abs(z)/arb(n).sqrt() for n,z in actual.items()),arb(0))
    signed=sum((z/arb(n).sqrt() for n,z in actual.items()),acb(0))
    assert signed.imag.contains(0)
    # Canonical P at 1+eta, formed from INDEPENDENT prime valuations.
    local=[]; Z=arb(1); mean=arb(0)
    for p in ps:
        ct=(gamma*arb(p).log()).cos()
        q=power([arb(1),2*abs(ct),arb(1)],m)
        w=[q[j]*arb(p)**(-(1+eta)*j) for j in range(len(q))]
        mass=sum(w)
        law=[v/mass for v in w]
        local.append(law)
        Z*=mass
        mean+=sum(j*v for j,v in enumerate(law))*arb(p).log()
    cdf=arb(0); sumY=arb(0); tilted=arb(0); at=arb(0)
    for es in product(range(2*m+1),repeat=len(ps)):
        n=prod(p**j for p,j in zip(ps,es))
        mass=prod(law[j] for law,j in zip(local,es))
        cdf+=mass;sumY+=mass*arb(n).log()
        if n<=head:
            tilted+=mass*arb(n)**(arb(1)/2+eta)
            at+=mass
    diff=raw-Z*tilted
    assert (cdf-1).contains(0) and (mean-sumY).contains(0)
    assert diff.contains(0) and abs(diff)<arb(10)**-40
    contrast=abs(signed)/raw
    assert contrast<arb(1)/2 and at>arb(1)/2
    print(f"Arb: {len(actual)} signed head coefficients, 625 independent valuations; "
          f"raw-minus-tilted={diff.str(3)}; sharp signed/unsigned at frequency 0="
          f"{contrast.str(10)} vs unsigned control 1")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--arb",action="store_true")
    options=cli.parse_args()
    exact()
    if options.arb: arb_test()

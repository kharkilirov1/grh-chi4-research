"""Certified finite arithmetic checks (not certification of the asymptotic theorem)."""
from math import comb, gcd, isqrt
from fractions import Fraction as F
from flint import arb, ctx, fmpq


def chi(n): return (0,1,0,-1)[n%4]


def isprime(n):
    return n>=2 and all(n%j for j in range(2,isqrt(n)+1))


def coeff(N):
    out=[n*n for n in range(N+1)]
    for p in range(2,N+1):
        if isprime(p):
            for n in range(p,N+1,p): out[n]=out[n]//(p*p)*(p*p-1)
    return out


def profile(Y,N,J,exclude=()):
    # Density is modified only for the independent primitive-prime deletion test.
    main=arb(0); J0=[n*n for n in range(N+1)] if J is None else J
    for n in range(1,N+1,2):
        integ=F(J0[n],1)
        for p in exclude:
            if n%p==0: integ*=F(p*p,p*p-1)
        assert integ.denominator==1
        main+=chi(n)*n*integ.numerator*(-arb(n)**2/(2*Y**2)).exp()
    assert N>2*Y
    err=(-(arb(N)/Y)**2/2).exp()*(Y**2*N*N+2*Y**4)
    return main+arb(0,err)


def main():
    ctx.prec=170
    for t in (255,511,1023):
        Y=arb(t).sqrt(); N=14*(isqrt(t)+1); J=coeff(max(N,t))
        S=profile(Y,N,J)
        num=sum(chi(n)*n*J[n]*comb(t,(t-n)//2) for n in range(1,t+1,2))
        B=arb(fmpq(num,2**t)); res=Y*B-(2/arb.pi()).sqrt()*S
        # Bound here is ONLY a finite check, not an explicit O-constant for all t.
        assert abs(res)<2
        print("T",t,"S(sqrt T)",S.str(10),"sqrt(T) * error (10)",res.str(8))
    for y in (20,40,80):
        Y=arb(y); N=14*y; J=coeff(N)
        orig=profile(Y,N,J)
        vals=[]
        for sign in (1,-1):
            P=[p for p in range(2*y,3*y+1) if isprime(p) and chi(p)==sign]
            direct=profile(Y,N,J,P)-orig
            # S(Y/p) has tail at most the integral quoted in profile().
            lifted=sum((chi(p)*p*profile(Y/p,24,coeff(24)) for p in P),arb(0))
            # Below 4Y^2 coefficients coincide; above it absolute discrepancy
            # <= 3 times the Gaussian sum. Integral from 4Y^2-1.
            n0=4*y*y-1
            tail=3*(-arb(n0)**2/(2*Y**2)).exp()*(Y**2*n0*n0+2*Y**4)
            assert (direct-lifted+arb(0,tail)).contains(0)
            assert sign*direct>0
            vals.append(direct.str(10))
        print("Y",y,"S",orig.str(10),"actual primitive-prime deletions +,-:",*vals)
    y=24;Y=arb(y);N=16*y;q=31;a=8;theta=arb(a)/q
    direct=sum((chi(n)*n**3*(-arb(n)**2/(2*Y**2)).exp()*(2*arb.pi()*theta*n).cos() for n in range(1,N+1,2)),arb(0))
    dtail=(-arb(N)**2/(2*Y**2)).exp()*(Y**2*N*N+2*Y**4)
    def ff(t):
        x=2*arb.pi()*t
        return (2*arb.pi()).sqrt()*(x**3-3*x)*(-x*x/2).exp()
    iq=arb(1)/4
    dual=Y**4/4*sum((ff(Y*(j-theta-iq))-ff(Y*(j-theta+iq)) for j in range(-2,3)),arb(0))
    # |j|-1 <= |j-theta +/-1/4|. For |j|>=3 and this fixed Y,
    # polynomial factor <= exp(x^2/4); sum two geometric tails on either side.
    assert (2*arb.pi()*Y)**2/4>100
    ftail=10*Y**4*(-arb(400)).exp()
    assert (direct-dual+arb(0,ftail+dtail)).contains(0)
    assert abs(direct)>Y**4/100 and abs(direct+dual)>1
    print("nearest reduced Fourier mode q=31,a=8,Y=24: physical = Poisson in certified balls,",direct.str(14),"; sign reversal rejected")


if __name__=="__main__":
    main()

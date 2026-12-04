"""Check reverse Poisson and the true M*chi=delta with an explicit finite spline.

The compact frequency bump is an 8-box spline, not the infinite Gevrey
bump of the theorem; its physical tail is paid by a rigorous power bound.
Requires python-flint.
"""
from fractions import Fraction as Q
from math import comb, factorial, floor, ceil
from functools import lru_cache
from flint import arb,ctx

ctx.prec=145


def arm(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator


def chi(n):
    return (0,1,0,-1)[n%4]


@lru_cache(None)
def spline(w):
    # On [1,2]: sum of eight uniforms on [0,1/8], translated by 1.
    if w<=1 or w>=2:
        return Q(0)
    y=8*(w-1)
    return 8*sum((-1)**k*comb(8,k)*max(y-k,0)**7 for k in range(9))/factorial(7)


def dual(x):
    # X>0; returns exact rational times 1/sqrt(X), via the compact dual sum.
    def D(w):
        return spline(w)-spline(-w)
    v=sum((D((k+Q(1,4))/x)-D((k-Q(1,4))/x)
           for k in range(floor(-2*x)-1,ceil(2*x)+2)),Q(0))
    return arm(v)/(8*arm(x).sqrt())


def wave(x):
    # Characteristic function of centered boxes times the sine at center 3/2.
    x=arm(x)
    return (3*x).sin_pi()*((x/8).sin_pi()/(arb.pi()*x/8))**8


def direct(x,n):
    X=arm(x)
    val=X.sqrt()*sum((chi(j)*wave(j*x) for j in range(1,n+1) if chi(j)),arb(0))
    tail=X.sqrt()*(8/(arb.pi()*X))**8/(7*arb(n)**7)
    return val+arb(0,tail)


def main():
    for x in [Q(1,5),Q(1,10)]:
        a,b=direct(x,4096),dual(x)
        diff=a-b
        assert diff.contains(0) and abs(diff)<arb(10)**-12
        if x==Q(1,5):
            assert b>0 and not (a+b).contains(0)
        else:
            assert b==0 and a.contains(0) and not wave(x).contains(0)
        print(f"X={x}: dual={b.str(8)}, direct-minus-dual={diff.str(3)}")

    x=Q(1,5)
    nmax=128
    # mu for this finite prefix obtained independently by divisor recurrence.
    mu=[0,1]
    for n in range(2,nmax+1):
        mu.append(-sum(mu[j] for j in range(1,n) if n%j==0))
    inv=sum((mu[n]*chi(n)/arb(n).sqrt()*dual(n*x)
             for n in range(1,nmax+1) if mu[n]*chi(n)),arb(0))
    wrong=sum((abs(mu[n]*chi(n))/arb(n).sqrt()*dual(n*x)
               for n in range(1,nmax+1) if mu[n]*chi(n)),arb(0))
    X=arm(x)
    # Remaining n,q double sum <= sqrt(X)(8/(pi X))^8 sum_{n>N}n^-8 zeta(8).
    tail=X.sqrt()*(8/(arb.pi()*X))**8*arb(8).zeta()/(7*arb(nmax)**7)
    check=inv+arb(0,tail)-X.sqrt()*wave(x)
    mutant=wrong+arb(0,tail)-X.sqrt()*wave(x)
    assert abs(check)<arb("0.00001") and check.contains(0) and not mutant.contains(0)
    print(f"true M*H-K={check.str(3)}; all-positive inversion error={mutant.str(5)}")


if __name__=="__main__":
    main()

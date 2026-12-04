"""True finite Euler products, fractional inversion and actual integral of H.

Finite products are NOT used to test a square-root zero at the boundary:
they do not have that infinite-product singularity. Optional --arb checks
the model inversion by two independent evaluators and the actual mass H_0.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial as fac, prod
import argparse


def chi(n):
    return (0,1,0,-1)[n%4]


def euler():
    pairs=((3,5),(7,13),(17,19),(29,31))
    extra=(23,)
    G=tuple(p for pair in pairs for p in pair)+extra
    B=(2,11,37,41)
    assert all(chi(p)==-chi(q) for p,q in pairs)
    direct=sum((Q((-1)**j*chi(prod(aa)),prod(aa)) for j in range(len(G)+1)
                for aa in combinations(G,j)),Q())
    assert direct==prod(1-Q(chi(p),p) for p in G)
    zeta_inv=prod(1-Q(1,p*p) for p in G+B)
    odd=prod((1-Q(chi(p),p))/(1+Q(chi(p),p)) for p in G)
    excluded=prod(1/(1-Q(1,p*p)) for p in B)
    assert direct**2==zeta_inv*odd*excluded
    assert direct**2!=zeta_inv*odd and direct**2!=zeta_inv/odd*excluded
    print(f"Euler: {2**len(G)} signed squarefree coefficients, split-prime "
          f"factorization exact; omitted bad-prime factor rejected")


def kernel(a0,a1,wrong=False):
    c=a1+(0 if wrong else 6*a0)
    # Laplace powers (1+z)^(-m-1), hence physical e^-y y^m/m!.
    return {3:c,4:a0-2*c,5:c-a0}


def moments():
    a0,a1=2,-3
    def nu(j,wrong=False):
        return sum(c*Q(fac(m+j),fac(m)) for m,c in kernel(a0,a1,wrong).items())
    assert [nu(i) for i in range(3)]==[0,-a0,2*a1]
    assert nu(2,True)==2*a1-12*a0
    print(f"model moments exact: {[int(nu(i)) for i in range(3)]}; "
          f"uncompensated quadratic moment {int(nu(2,True))}")


def arb_checks():
    from flint import arb,ctx
    ctx.prec=210
    asarb=lambda x: arb(x.numerator)/x.denominator
    a0,a1=2,-3
    def kummer(t,nu):
        b=arb(6)-nu
        return t**(b-1)*(-t).hypgeom_1f1(6,b,regularized=True)
    def model(t):
        return a0*kummer(t,arb(1)/2)+(a1+6*a0)*kummer(t,arb(3)/2)
    t,L=5,100
    val=Q(0);err=Q(0)
    for m,c in kernel(a0,a1).items():
        integ=Q(0)
        for l in range(L+1):
            # Integral on [0,1] of x^(2l) (1-x^2)^m.
            I=sum(Q((-1)**i*comb(m,i),2*l+2*i+1) for i in range(m+1))
            integ+=Q(t**l,fac(l))*I
        coeff=Q(c*t**m,fac(m))
        val+=coeff*integ
        err+=abs(coeff)*Q(t**(L+1),fac(L+1))/(1-Q(t,L+2))
    pref=2*(arb(t)/arb.pi()).sqrt()*(-arb(t)).exp()
    physical=pref*(asarb(val)+arb(0,asarb(err)))
    dif=model(arb(t))-physical
    assert dif.contains(0) and abs(dif)<arb(10)**-48
    first=-arb(a0)/(2*arb.pi().sqrt())
    second=3*arb(a1)/(4*arb.pi().sqrt())
    rows=[]
    for t in (256,1024,4096):
        x=arb(t)
        h=(model(x)*x**(arb(3)/2)-first)*x
        rows.append((t,h))
    errors=[abs(h-second) for _,h in rows]
    assert errors[0]>errors[1]>errors[2] and errors[2]<arb(1)/32
    assert abs(rows[-1][1]+second)>1  # wrong branch/second coefficient
    s=arb(1)/2
    beta=(s.zeta(arb(1)/4)-s.zeta(arb(3)/4))/2
    # Alternating series brackets beta, independent of Hurwitz evaluation.
    lower=sum(((-1)**n/arb(2*n+1).sqrt() for n in range(100)),arb(0))
    assert 0<lower<beta<lower+1/arb(201).sqrt()
    H0=beta*(1-arb(-3).exp())**2/9
    print(f"Arb: inverse Kummer minus physical convolution={dif.str(3)}; "
          f"normalized second coefficient at 4096={rows[-1][1].str(9)}, "
          f"limit={second.str(9)}; original H0={H0.str(12)}")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--arb",action="store_true")
    args=cli.parse_args()
    euler()
    moments()
    if args.arb: arb_checks()

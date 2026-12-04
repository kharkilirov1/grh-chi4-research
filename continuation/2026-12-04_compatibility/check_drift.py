"""Rigorous derivative of the simple critical zero in the ordinary power f^m.

Two independent enclosures: analytic ball quadrature on log t (both tails
paid) and a harmonic Dirichlet series with explicit finite-difference tail.
The mpmath/float approximations are not inputs.
"""
import json
from pathlib import Path
from math import comb, factorial
from flint import acb, acb_series, arb, ctx, dirichlet_char, fmpq


def first_root():
    archive=(Path(__file__).resolve().parents[1]/"2026-11-29_round3"/"constants_zeros"
             /"zeros_T300"/"zero_intervals.json")
    l,r=map(fmpq,json.loads(archive.read_text(encoding="utf8"))[0]["bracket"])
    assert 6<l<r<7
    ch=dirichlet_char(4,3)
    assert ch.is_primitive() and ch.is_real() and ch.parity()==1 and ch(3)==-1
    zl,zr=ch.hardy_z(arb(l)),ch.hardy_z(arb(r))
    assert zl.imag.contains(0) and zr.imag.contains(0) and zl.real*zr.real<0
    g=arb((l+r)/2,(r-l)/2)
    s=acb(arb(1)/2,g)
    vals=acb_series([s,1],2).dirichlet_l(ch)
    assert vals[0].contains(0) and abs(vals[1])>0
    assert not vals[1].real.contains(0) or not vals[1].imag.contains(0)
    return ch,s,vals[1]


def quadrature(s,dval):
    # -d_m I / (Gamma beta') at the zero. log 2 * I_1 is exactly zero.
    def integrand(x,analytic):
        co=x.exp().cosh()
        return (s*x).exp()*co.log(analytic=analytic)/(2*co)
    L,R=-24,4
    finite=sum((acb.integral(integrand,j,j+1,abs_tol=arb(2)**-61,
                             rel_tol=arb(2)**-61) for j in range(L,R)),acb(0))
    tail=arb(-60).exp()/10+(arb(R).exp()+1)*(-arb(R).exp()).exp()
    # The complex tail is inside a disk of radius tail; use a containing rectangle.
    finite+=acb(arb(0,tail),arb(0,tail))
    return finite/(s.gamma()*dval),tail


def dirichlet_route(ch,s,dval):
    # sum (-1)^(n-1) H_n (2n+1)^(-s), followed by the t*f part.
    N,p=384,8
    h=arb(0)
    main=acb(0); col=[]
    for n in range(1,N+p):
        h+=arb(1)/n
        an=h*(acb(2*n+1)**(-s))
        if n<N: main+=(-1)**(n-1)*an
        else: col.append(an)
    head=acb(0)
    for j in range(p):
        head+=col[0]/2**(j+1)
        col=[x-y for x,y in zip(col,col[1:])]
    main+=(-1)**(N-1)*head
    # |Delta^p H_n (2n+1)^-s| <= n^(-p-1/2) C (1+log(2n)).
    # The shift in the product difference is at most p and N>p.
    C=sum(comb(p,j)*(max(1,factorial(j-1)) if j else 1)*(7+p)**(p-j)
          for j in range(p+1))
    assert abs(s)<7
    alpha=arb(p)-arb(1)/2
    x=arb(N-1)
    # Integrating the decreasing majorant from N-1 to infinity.
    err=C/arb(2**p)*x**(-alpha)*((1+(2*x).log())/alpha+1/alpha**2)
    main+=acb(arb(0,err),arb(0,err))
    return (main+s*(s+1).dirichlet_l(ch))/dval,err


def main():
    ctx.prec=150
    ch,s,db=first_root()
    vel,tail=quadrature(s,db)
    second,derr=dirichlet_route(ch,s,db)
    assert (vel-second).contains(0)
    for v in (vel,second):
        assert arb("1.475151")<v.real<arb("1.475154")
        assert arb("3.303196")<v.imag<arb("3.303201")
    slope=abs(s.gamma()*db)
    assert slope>arb("0.0001") and abs(vel)<4
    # Uniform Rouche with the elementary Hessian bound 100, epsilon<=10^-8.
    assert 50*(arb(21)/4)**2*arb("1e-8") < slope/4
    assert abs(vel)*slope>50*arb("1e-8") # numerator no longer vanishes at old root
    for n in (4,7):
        ps=[(arb.pi()*(2*j-1)/(2*n)).cos()**2 for j in range(1,n//2+1)]
        y=arb(7)/9
        for m in (1-arb("1e-8"),1+arb("1e-8")):
            val=y**(m*n);mean=m*n
            for p in ps:
                val*=((1-p)/(1-p*y*y))**m
                mean+=2*m*p/(1-p)
            assert (val-(n*(1/y).acosh()).cosh()**(-m)).contains(0)
            assert (mean/m-n*n).contains(0)
    print("root",s.imag.str(22)," |Gamma beta'|",slope.str(15))
    print("quadrature slope",vel.str(14)," tails <=",tail.str(6))
    print("Dirichlet slope",second.str(13)," unsigned series tail <=",derr.str(6))
    print("Rouche: one zero in disk centered at rho + epsilon*slope_complex,"
          " radius |epsilon|/4, 0<|epsilon|<=10^-8; positive epsilon goes RIGHT")
    print("fractional-clock PGF and mean n^2: n=4,7; m=1 +/- 10^-8")


if __name__=="__main__":
    main()

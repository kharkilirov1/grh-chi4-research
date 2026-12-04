"""Arb checks on actual Jordan rows. No finite bank tests an infinite edge law."""
from math import gcd,prod
from flint import arb,acb,ctx,dirichlet_char,fmpz


def chi(n): return (0,1,0,-1)[n%4]
def cc(pr): return prod((1-arb(1)/p**3 for p in pr),start=arb(1))
def drow(ps,y):
    q=prod(ps);u=arb.pi()*y/(2*q)
    # 25/u is only used to pick a cutoff, then certified by an interval test.
    n=max(5,int(float(arb(25)/u))+2)
    assert n*u>20
    f=arb(0)
    for h in range(1,n+1,2):
        if gcd(q,h)==1:
            v=h*u;f+=chi(h)*(v**3-3*v)*(-v*v/2).exp()
    v=n*u; err=(v*v+2)*(-v*v/2).exp()/u
    return f+arb(0,err)
def G(ps,y):
    q=prod(ps); m=prod(-chi(p) for p in ps)
    return -(arb.pi()/2).sqrt()*y**4*m/q**3*8/(7*arb(3).zeta()*cc(ps))*drow(ps,y)
def phi(x):
    if x>2:
        return -(arb.pi()/2).sqrt()*x**4*drow([],x)
    n=60
    f=sum((chi(a)*a**3*(-arb(a*a)/(2*x*x)).exp() for a in range(1,n+1,2)),arb(0))
    tail=(-arb(n*n)/(2*x*x)).exp()*(n*n*x*x+2*x**4)
    return f+arb(0,tail)
def overlap(a,b): return (a-b).contains(0)
def subsets(s):
    return [[p for j,p in enumerate(s) if (i>>j)&1] for i in range(1<<len(s))]


def main():
    ctx.prec=160
    a=[3,5,11,13]; Uconst=(arb(8)/(7*arb(3).zeta()))/cc(a)
    def profile(y):
        return Uconst*sum((prod(-chi(p) for p in ls)*prod(ls)*phi(y/prod(ls)) for ls in subsets(a)),arb(0))
    for other in ([],[7],[17],[7,17]):
        y=arb(83); e=prod(other); M=prod(-chi(p) for p in other)
        direct=sum((G(ls+other,y) for ls in subsets(a)),arb(0))
        peel=M*e/cc(other)*sum((prod(-chi(p) for p in ls)*profile(y*prod(ls)/e)/prod(ls)**4 for ls in subsets(other)),arb(0))
        assert overlap(direct,peel) and abs(direct)>arb("1e-10")
        print("actual Jordan B_e from all permitted conductors vs divisors of core",e,":",direct.str(10))
    start=2**48
    def first(mod):
        p=start+mod
        while not fmpz(p).is_prime():p+=4
        return p
    p,r=first(1),first(3); y=arb(27)*p/2
    assert y**(arb(9)/10)<min(p,r) and y**(arb(19)/20)>max(p,r)
    assert abs(r-p)<arb(p)**(arb(2)/5)
    x1,x2=G([3,p],y),G([3,r],y)
    for a0,v in ((p,x1),(r,x2)):
        assert overlap((1-arb(1)/a0**3)*v,-chi(a0)*a0*G([3],y/a0)+G([3],y)/a0**3)
    ratio=(abs(x1)+abs(x2))/abs(x1+x2)
    assert x1*x2<0 and ratio>10**7
    print("physical interval from the spec; p+,p- =",p,r,"b=3; pre/post modulus ratio",ratio.str(12))
    ch=dirichlet_char(4,3)
    k=arb(2)**(-arb(1)/4)*arb("0.75").gamma()*acb("-1.5").dirichlet_l(ch).real
    assert k<0
    L=arb(10000)
    model=(acb(0,arb.pi()/4).exp()*(acb(1,-L)**(-arb(3)/2))).real*arb("1.5").gamma()/arb.pi()
    expected=-1/(2*arb.pi().sqrt())
    assert abs(model*L**arb("1.5")/expected-1)<arb("0.00001")
    print("K(1/2)=",k.str(13),"scaled Fourier model coefficient at L=10000:",(model*L**arb("1.5")).str(11))


if __name__=="__main__":
    main()

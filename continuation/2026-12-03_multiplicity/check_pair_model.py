"""Arb cumulative flip quotas, true primes, and exact common-cut grid minors."""
from fractions import Fraction
from math import comb, isqrt
from flint import arb, acb, ctx


def chi(n):
    return (0,1,0,-1)[n%4]


def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))


def floor_cert(x):
    if x.is_zero():
        return 0
    k=int(float(x))
    assert k<x and x<k+1, (x,k)
    return k


def build():
    x0=4096
    # These blocks cross exactly one change of cos(log(x)/2), namely 3*pi.
    s,turn=acb(arb(3)/5,arb(1)/2), 3*arb.pi()
    u0=arb(x0).log()
    def T(u):
        return (s*u).ei().real
    def quotas(x):
        if x==x0:
            return [arb(0),arb(0)]
        u=arb(x).log()
        if u<turn:
            return [arb(0),4*(T(u0)-T(u))]
        assert turn<u and u<5*arb.pi()
        return [4*(T(u)-T(turn)),4*(T(u0)-T(turn))]
    flips=set()
    x=x0
    wrong=[0,0]
    blocks=0
    while x<40_000:
        y=x+isqrt(isqrt(x**3))
        a,b=quotas(x),quotas(y)
        for i,sign in enumerate((1,-1)):
            count=floor_cert(b[i])-floor_cert(a[i])
            eligible=[p for p in range(x+1,y+1) if p%4==(1 if sign==1 else 3)
                      and prime(p)]
            assert 0<=count<=len(eligible)
            flips.update(eligible[:count])
            # If the target is constant, its increment is exactly zero
            # (including after the sign switch); do not lose Arb dependence.
            if (i==0 and arb(y).log()<turn) or (i==1 and arb(x).log()>turn):
                wrong[i]+=0
            else:
                wrong[i]+=floor_cert(b[i]-a[i])
            assert sum(chi(p)==sign for p in flips)==floor_cert(b[i])
        blocks+=1
        x=y
    true=[sum(chi(p)==sign for p in flips) for sign in (1,-1)]
    assert all(true) and all(w<t for w,t in zip(wrong,true))
    assert min(flips)>x0 and prime(2003) and 2003<x0
    print(f"{blocks} short intervals after {x0}: flipped (chi=+,-)={true}; "
          f"false floor-by-increment rule gives {wrong}.")
    return flips


def fac(n):
    out={}
    p=2
    while p*p<=n:
        while n%p==0:
            out[p]=out.get(p,0)+1
            n//=p
        p+=1
    if n>1:
        out[n]=1
    return out


def loc(n,k,flips,inv):
    a=1
    for p,j in fac(n).items():
        f=(-1 if p in flips else 1)*chi(p)
        if inv:
            a*=(-f)**j*(comb(k,j) if j<=k else 0)
        else:
            a*=f**j*comb(k+j-1,j)
    return a


def e(n,k,flips):
    # e^d=60 and k<=3; every divisor in these grids is 1 or >=2003
    # (>60*e^3). Consequently this equals the true SMOOTH common-tail
    # coefficient for every g supported on [0,1], not a replacement by a sharp step.
    div=[1]
    for p,j in fac(n).items():
        div=[r*p**z for r in div for z in range(j+1)]
    assert all(a==1 or a>=2003 for a in div)
    return sum(loc(a,k,flips,True)*loc(n//a,k,flips,False) for a in div if a>60)


def det(m):
    return m[0][0]*m[1][1]-m[0][1]*m[1][0]


def main():
    ctx.prec=144
    A=build()
    p=min(A); q=2003
    for k in (2,3):
        rows=(1,p)
        for cols in ((1,q),(p,q)):
            old=[[e(i*j,k,set()) for j in cols] for i in rows]
            new=[[e(i*j,k,A) for j in cols] for i in rows]
            for i in range(2):
                for j in range(2):
                    assert new[i][j]==(-1)**((rows[i]==p)+(cols[j]==p))*old[i][j]
            assert det(old)!=0 and abs(det(old))==abs(det(new))
            if cols==(1,q):
                assert det(old)==-det(new)
            else:
                fake=[row.copy() for row in new]; fake[1][1]*=-1
                assert abs(det(fake))!=abs(det(new))
            print(f"k={k}, cols={cols}: determinants beta/twist={det(old)}/{det(new)}")
    # Check the residue-producing sign with formal log(p) stripped away.
    for p in (min(p for p in A if chi(p)==i) for i in (1,-1)):
        w=Fraction(1,p); c=chi(p)
        assert c*w/(1-c*w)+c*w/(1+c*w)==2*c*w/(1-w*w)
    print("Cumulative phase, common cuts, nonmultiplicative counterexample and "
          "both signed logarithmic-derivative factors passed. No claim of a zero "
          "of a finite Euler product.")


if __name__=='__main__':
    main()

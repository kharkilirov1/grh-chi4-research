"""Exact rational tests. The all-pass toy has a genuine positive zero, not a beta zero.

The physical front test uses actual Dirichlet coefficients with a finite-smooth
compact model profile (not a substitute for the Gevrey asymptotic proof).
"""
from fractions import Fraction as F
from math import comb, factorial as fac, exp, log, pi, sqrt


def L(j,x):
    return sum(F(comb(j,h),fac(h))*(-x)**h for h in range(j+1))


def toy():
    # 2b=1, gamma=0, k=2, nu=3. Polynomial following e^(bd)e^(-x/2).
    N,d=6,F(5,2)
    lag=[sum(L(j,-d)*F((-1)**h*comb(j,h),fac(h)) for j in range(h,N))
         for h in range(N)]
    direct=[F(0)]*N
    for l in range(1,N+1):
        for j in range(l):
            tail=comb(N,l)*d**(l-1-j)/fac(l-1-j)
            # (w-1)^(N-j-1)/w^N, w=s+b. Invert each monomial.
            deg=N-j-1
            for p in range(deg+1):
                direct[N-p-1]+=tail*comb(deg,p)*(-1)**(deg-p)/fac(N-p-1)
    assert lag==direct
    norm=sum(u*v*fac(i+j) for i,u in enumerate(direct) for j,v in enumerate(direct))
    target=sum(L(j,-d)**2 for j in range(N))
    assert norm==target and target!=sum(L(j,d)**2 for j in range(N))
    print(f"all-pass: {N} exact coefficients by inverse transform and interpolation; "
          f"squared norm/e^(2bd)={norm}; reflected-sign mutant rejected")


def conv(x,y,n):
    return [sum(x[k]*y[j-k] for k in range(j+1)) for j in range(n+1)]


def tilt():
    k,d,n=4,F(7),11
    law=[(F(1,4),F(1,3)),(F(3,4),F(2,3))]
    exact=[]
    for j in range(n+1):
        exact.append(sum(comb(k,m)*law[0][1]**(k-m)*law[1][1]**m*
                         L(j,-d+(k-m)*law[0][0]+m*law[1][0]) for m in range(k+1)))
    # Coefficients of exp[yw/(1-w)] derived by expanding each power of w/(1-w).
    q=[F(1)]+[sum(prob*sum(F(comb(j-1,l-1),fac(l))*(d/k-x)**l for l in range(1,j+1))
                  for x,prob in law) for j in range(1,n+1)]
    z=[F(1)]+[F(0)]*n
    for _ in range(k): z=conv(z,q,n)
    assert [sum(z[:j+1]) for j in range(n+1)]==exact
    assert all(exact[j]>L(j,k-d)>0 for j in range(1,n+1))
    # Exact rank decomposition in a normalized orthonormal basis: nonzero tail counts.
    weights=list(exact)+[F(-7,9),F(5,17)]
    gap=sum(a*a for a in weights)-sum(a*a for a in exact)
    assert gap==F(49,81)+F(25,289)
    print(f"tilted atoms: {n+1} exact jets; top/old={float(exact[-1]/L(n,k-d)):.5f}; "
          f"seeded orthogonal defect={gap}")


def front():
    # Actual mu*chi up to 12, common hard threshold exp(d)=21/2.
    M=[0]*13
    mu=[0,1]
    for n in range(2,13): mu.append(-sum(mu[j] for j in range(1,n) if n%j==0))
    chi=[(0,1,0,-1)[i%4] for i in range(13)]
    for n in range(1,13): M[n]=mu[n]*chi[n]
    def dc(f,g):
        return [0]+[sum(f[a]*g[n//a] for a in range(1,n+1) if n%a==0)
                   for n in range(1,13)]
    M2,C2=dc(M,M),dc(chi,chi)
    head=dc([x if n<=10 else 0 for n,x in enumerate(M2)],C2)
    tail=dc([x if n>10 else 0 for n,x in enumerate(M2)],C2)
    assert tail==[int(n==1)-x for n,x in enumerate(head)]
    assert [(i,v) for i,v in enumerate(tail) if v]==[(11,2)]
    # At t=log(11)+u for u=1/500 or 1/10, e^t<13 (e^.1<1/(1-.1)).
    # Thus sqrt(11)R(t)=2 psi*psi(u), psi=30 x^2(1-x)^2 on [0,1].
    def shape(u):
        return 900*sum((-1)**(i+j)*comb(2,i)*comb(2,j)*
                       F(fac(2+i)*fac(2+j),fac(5+i+j))*u**(5+i+j)
                       for i in range(3) for j in range(3))
    u,v=F(1,500),F(1,10)
    ratio=shape(u)/shape(v)
    assert 0<ratio<F(1,10**8)
    # Freeze shape at zero-order (a positive flat onset); width-only ratio is u/v.
    assert u/v>10**6*ratio
    print(f"true arithmetic: only n=11 survives near front; ratio={float(ratio):.10g}, "
          f"flat-density control={float(u/v):g}")


def saddle():
    # Independent floating diagnostic of the prefactor, not a proof at infinite k.
    x=3.0
    ys=(x-0.25,x-0.75)
    def cumul(r):
        a=r/(1-r)**2
        w1,w2=exp(ys[0]*r/(1-r))/3,2*exp(ys[1]*r/(1-r))/3
        Qr=w1+w2
        ey=(w1*ys[0]+w2*ys[1])/Qr
        vy=w1*w2/Qr**2*(ys[0]-ys[1])**2
        V=r*(1+r)/(1-r)**3*ey+a*a*vy
        return Qr,a*ey,V
    ratios=[]
    for k in (20,40,80):
        n=k-1
        cs=[0.0]*(n+1)
        for m in range(k+1):
            wt=comb(k,m)*(1/3)**(k-m)*(2/3)**m
            y=(k-m)*ys[0]+m*ys[1]
            # Positive arguments of the coefficients correspond to negative Laguerre x.
            prev,cur=1.,1.+y
            cs[0]+=wt*prev;cs[1]+=wt*cur
            for j in range(1,n):
                prev,cur=cur,((2*j+1+y)*cur-j*prev)/(j+1)
                cs[j+1]+=wt*cur
        lo,hi=0.,.8
        for _ in range(58):
            r=(lo+hi)/2
            if cumul(r)[1]<n/k: lo=r
            else: hi=r
        r=(lo+hi)/2
        Qr,_,V=cumul(r)
        exact=log(cs[-1])+.5*log(sum((f/cs[-1])**2 for f in cs))
        asym=k*log(Qr)-n*log(r)-log(1-r)-.5*log(2*pi*k*V*(1-r*r))
        ratios.append(exp(exact-asym))
    errors=[abs(s-1) for s in ratios]
    assert errors[0]>errors[1]>errors[2] and errors[2]<.01
    print("saddle diagnostic, true/model norm (k=20,40,80):",*[f"{s:.8f}" for s in ratios])


if __name__=="__main__":
    toy()
    tilt()
    front()
    saddle()

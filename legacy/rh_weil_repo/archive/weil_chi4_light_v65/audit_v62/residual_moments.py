"""Correlated far-tail Gram bound, no L-zero inputs. All trigonometric
moments enclosed by summation by parts; power moments by Euler--Maclaurin.
Converts entry enclosures to an exact Loewner upper matrix via row radii.
A point Cholesky is only a witness, with its error bounded in intervals.
"""
import math
from fractions import Fraction
import mpmath as mp
from iv_bridge import iv_to_scaled_pair,scaled_pair_to_iv
from build_q import get_prime_powers_iv
from digamma_iv import _get_bernoulli_iv

def far_factor(c,sector,M,Z,KT,S,first,P):
    iv=mp.iv; pi=iv.pi; odd=sector in ('odd','odd-zero'); L=Z+1
    # Normalize the powers at M, not Z. Large moment indices then decay.
    rho=iv.mpf(M)/Z; exps=[2*k for k in range(KT)]+[2*k+1 for k in range(KT)]; R=2*KT
    pmax=2+2*max(exps)+2; J=16; JEM=20
    bern=_get_bernoulli_iv(JEM,iv.dps)
    pure={}; diffs={}
    for p in range(2,pmax+1):
        scale=rho**(p-2)/Z
        f=iv.mpf(1)/(p-1)-iv.mpf(1)/(2*Z)
        rising=iv.mpf(1)
        for j in range(1,JEM+1):
            if j==1: rising=iv.mpf(p)
            else: rising*=(p+2*j-3)*(p+2*j-2)
            term=bern[j]*rising/(math.factorial(2*j)*iv.mpf(Z)**(2*j))
            f+=term
        # Euler--Maclaurin remainder (periodic B_{2J} bound).
        rb=abs(term);pure[p]=scale*(f+iv.mpf([-rb.b,rb.b]))
        arr=[(iv.mpf(M)/(L+i))**(p-2)/iv.mpf(L+i)**2 for i in range(J+1)]
        dd=[arr[0]]
        for j in range(J):
            arr=[arr[k+1]-arr[k] for k in range(len(arr)-1)];dd.append(arr[0])
        diffs[p]=dd
    ell=iv.log(iv.mpf(c)); q4=pi/4
    pp=[(n,w) for n,_,w in get_prime_powers_iv(c) if Fraction(n)<Fraction(c)]
    # Combine identical rational log frequencies before summation.
    sinco={}; cosco={}
    def add(dic,r,w): dic[r]=dic.get(r,iv.mpf(0))+w
    # A_n=pi/4+sum w sin; A_n^2=constant+sin+cos.
    const=q4*q4
    for i,(n,w) in enumerate(pp):
        const+=w*w/2;add(sinco,Fraction(n),2*q4*w);add(cosco,Fraction(n*n),-w*w/2)
        for m,v in pp[i+1:]:
            add(cosco,Fraction(n,m),w*v);add(cosco,Fraction(n*m),-w*v)
    one={p:q4*pure[p] for p in pure}; two={p:const*pure[p] for p in pure}
    base={Fraction(n):w for n,w in pp}; freqs=set(base)|set(sinco)|set(cosco)
    for r in sorted(freqs):
        # Exact resonances q=1, relevant for c an integer.
        isone=any(r==Fraction(c)**k for k in range(-3,4))
        if isone:
            if r in cosco:
                for p in pure:two[p]+=cosco[r]*pure[p]
            continue
        theta=2*pi*iv.log(iv.mpf(r.numerator)/r.denominator)/ell
        q=iv.mpc(iv.cos(theta),iv.sin(theta)); den=1-q; dist=abs(den)
        if not dist.a>0: raise ValueError('unresolved log frequency resonance')
        # q^L directly via trig, not repeated multiplication.
        z=iv.mpc(iv.cos(L*theta),iv.sin(L*theta))/den; ratio=q/den
        cf=[]
        for j in range(J):cf.append(z);z*=ratio
        powers=[dist**(j+1) for j in range(J+1)]
        for p in pure:
            dd=diffs[p]; bounds=[2*abs(dd[j])/powers[j] for j in range(J+1)]
            j=min(range(J+1),key=lambda k:float(bounds[k].b)); val=iv.mpc(0)
            for k in range(j):val+=cf[k]*dd[k]
            rb=bounds[j].b; re=val.real+iv.mpf([-rb,rb]); im=val.imag+iv.mpf([-rb,rb])
            if r in base:one[p]+=base[r]*im
            if r in sinco:two[p]+=sinco[r]*im
            if r in cosco:two[p]+=cosco[r]*re
    print('correlated moment sums ready',len(freqs),pmax,flush=True)
    # |S_n-A_n| <= C_arch/n by the proven elementary digamma estimate.
    C=iv.exp(-iv.mpf('1.5')*ell)/(1-iv.exp(-2*ell)); A=(1+C)*ell/(2*pi)
    eta=iv.mpf(1)/Z; etaT=iv.mpf('0.001')
    def has(i):return i>=KT if odd else i<KT
    G=[]
    for i in range(R):
        row=[]
        for j in range(R):
            p=2+exps[i]+exps[j]; h=has(i)+has(j)
            x=(pure[p] if h==0 else one[p] if h==1 else two[p])*(1+eta)
            if h==2:x+=(1+1/eta)*A**2/M**2*pure[p+2]
            row.append(x*(1+etaT))
        G.append(row)
    # Exact dyadic midpoint and row radius, ensuring G_actual <= Gupper.
    mid=[[0]*R for _ in range(R)]; rad=[0]*R
    for i in range(R):
        for j in range(i,R):
            lo,hi=iv_to_scaled_pair(G[i][j],P); m=(lo+hi)//2; rr=max(m-lo,hi-m);mid[i][j]=mid[j][i]=m;rad[i]+=rr
            if i!=j:rad[j]+=rr
    # Add exact tiny positive ridge to facilitate numerical factorization.
    for i in range(R):mid[i][i]+=rad[i]+(1<<max(0,P-350))
    Gp=mp.matrix([[mp.ldexp(mp.mpf(m),-P) for m in row] for row in mid]); Lp=mp.cholesky(Gp)
    Li=[[iv.mpf(Lp[i,j]) for j in range(R)] for i in range(R)]
    # Bound exact point witness Lp Lp^T error by row-sum norm, accounting
    # for rounding of Gp in the arbitrary-precision search.
    error=iv.mpf(0)
    for i in range(R):
        row=iv.mpf(0)
        for j in range(R):
            exact=scaled_pair_to_iv(mid[i][j],mid[i][j],P)
            row+=abs(exact-sum(Li[i][k]*Li[j][k] for k in range(min(i,j)+1)))
        if row.b>error.b:error=iv.mpf(row.b)
    # G <= L L^T + error I. Use U=V [L, sqrt(error) I].
    U=[]; sr=iv.sqrt(error)
    for m in range(first,M+1):
        sign=(-1)**m; r=iv.mpf(m)/M; v1=[];v2=[]; rr=iv.mpf(1)
        for k in range(KT):
            if m==0: a=-iv.sqrt(2)/pi if k==0 else iv.mpf(0); b=iv.mpf(0)
            elif odd:a=-2*sign/pi*rr*S[m];b=2*sign/pi*rr*r
            else:a=2*sign/pi*rr;b=-2*sign/pi*rr*r*S[m]
            v1.append(a);v2.append(b);rr*=r**2
        v=v1+v2; U.append([sum(v[i]*Li[i][j] for i in range(j,R)) for j in range(R)]+[x*sr for x in v])
    # Geometric remainder of the normalized Taylor expansion, same bound
    # as the elementary diagonal-CS version, now with etaT.
    from build_q import sup_S_tail_bound_iv
    Sup=sup_S_tail_bound_iv(c,Z); rem=iv.mpf(0)
    for m in range(max(1,first),M+1):
        r=iv.mpf(m)/Z; v=abs(S[m])+r*Sup if odd else r*abs(S[m])+Sup
        rem+=(2/pi)**2*r**(4*KT)*v**2/(1-r**2)**2/((4*KT+1)*Z)
    return U,(1+1/etaT)*rem

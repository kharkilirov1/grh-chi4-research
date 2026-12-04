"""Independent integer/ball controls. Not an experiment claiming the asymptotics."""
from math import isqrt
from flint import arb, ctx


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def sieve(N):
    prime = [True]*(N+1)
    prime[:2] = [False,False]
    mu = [1]*(N+1)
    for p in range(2,N+1):
        if prime[p]:
            for n in range(p,N+1,p):
                mu[n] *= -1
                if n != p: prime[n]=False
            for n in range(p*p,N+1,p*p): mu[n]=0
    return prime,mu


def blocks(Y,H,pr):
    ps=[p for p in range(Y+1,2*Y+1) if pr[p] and p!=2]
    grid=[]
    for s in range(H):
        pair=[]
        for z in range(Y+s,2*Y-H+1,H):
            cell=[p for p in range(z+1,z+H+1) if pr[p] and p!=2]
            pair.extend(zip([p for p in cell if chi(p)==1],
                            [p for p in cell if chi(p)==-1]))
        grid.append(pair)
    pairs=max(grid,key=len)
    G={p for pair in pairs for p in pair}
    assert len(G)==2*len(pairs) and all(abs(p-q)<=H and chi(p)==-chi(q) for p,q in pairs)
    s=mx=0
    for p in ps:
        if p in G:
            s+=chi(p);mx=max(mx,abs(s))
    assert s==0 and mx<=H
    return G,set(ps)-G,len(pairs),mx


if __name__=='__main__':
    ctx.prec=156
    pr,mu=sieve(32768)
    G=set();B=set();np=mx=0
    for j in range(1,15):
        Y=2**j
        g,b,np0,mx0=blocks(Y,max(2,isqrt(isqrt(Y))),pr)
        G|=g;B|=b;np+=np0;mx=max(mx,mx0)
    assert G|B=={p for p in range(3,32769) if pr[p]} and not G&B
    assert np>300 and len(B)>0 and mx>0
    lo,hi=800,1030
    # nu=3/4: strict p>n^nu is compared by integer powers.
    dense={n:mu[n]*chi(n) for n in range(lo+1,hi+1)
           if mu[n]*chi(n) and any(n%p==0 and p**4>n**3 for p in G if p<=n)}
    factored={}
    for m in range(1,hi+1):
        if not mu[m]*chi(m):continue
        for p in G:
            n=m*p
            if lo<n<=hi and p>m**3:
                assert n not in factored
                factored[n]=-chi(p)*mu[m]*chi(m)
    assert dense and dense==factored
    print(f'prime mask: {np} disjoint real +/- pairs, max prefix discrepancy {mx}; '
          f'{len(B)} residual primes; {len(dense)} actual cone coefficients agree.')
    # sum_{r|n} chi(r) Lambda(r) chi(n/r) = chi(n) log n,
    # independent comparison in basis {log p}, no floating point.
    P={}
    for p in range(2,260):
        if not pr[p]:continue
        k=1;n=p
        while n<=260:
            P[n]=(p,k,chi(n)); n*=p;k+=1
    broken=0
    for n in range(1,261):
        left={};wrong={}
        for u,(p,k,sgn) in P.items():
            if n%u==0:
                left[p]=left.get(p,0)+sgn*chi(n//u)
                if k==1:wrong[p]=wrong.get(p,0)+sgn*chi(n//u)
        rhs={};r=n
        for p in range(2,n+1):
            if pr[p]:
                while r%p==0:rhs[p]=rhs.get(p,0)+chi(n);r//=p
        clean=lambda f:{p:v for p,v in f.items() if v}
        assert clean(left)==clean(rhs)
        broken+=int(clean(wrong)!=clean(rhs))
    assert broken>0
    # Z3: two integrals separately by primitive, compared to the exact triangle
    # on true prime-power atoms. End points chosen away from jumps.
    h=arb(1)/4; nulls=0
    for u in (6,8,15,21,25,62):
        x=(arb(u)+arb(1)/7).log()
        Xavg=arb(0); corr=arb(0); triangle=arb(0)
        for n,(_,k,sgn) in P.items():
            if not sgn:continue
            z=arb(n).log(); i=max(x,z-h); j=min(x+h,z)
            if i>=j:continue
            weight=arb(sgn)/(k*arb(n).sqrt())
            Xavg+=weight*(j*j-i*i)/(2*h*h)
            corr+=weight*(x*(j-i)-(j*j-i*i)/2)/(h*h)
            triangle+=weight*z*(h-abs(x-z+h))/(h*h)
        assert (Xavg-corr-triangle).contains(0)
        nulls+=int(not (Xavg+corr-triangle).contains(0))
    assert nulls>=4
    print(f'Z3: 6 true-log sensors, wrong sign fails {nulls}; '
          f'Z5: 260 exact log-prime vectors, removing prime powers changes {broken}.')
    # Z6: the unweighted p^2 continuum contribution is ell(x)=log((x+h)/x)/(2h).
    # Integrate (2y-x)*ell(y)/h independently via a primitive; forgetting 1/k
    # would double the output. A genuine cross-check of the source constant.
    for x in map(arb,(6,11,27,73)):
        def prim(y,c):
            t=y+c
            return t*t*t.log()-t*t/2-(2*c+x)*(t*t.log()-t)
        a=prim(x+h,h)-prim(x,h)-prim(x+h,arb(0))+prim(x,arb(0))
        value=a/(2*h*h)
        assert (value-arb(1)/2).contains(0) and not (2*value-arb(1)/2).contains(0)
    print('Z6: continuum square baseline -> exactly 1/2 within Arb on 4 intervals; '
          'wrong prime-power multiplicity rejected.')

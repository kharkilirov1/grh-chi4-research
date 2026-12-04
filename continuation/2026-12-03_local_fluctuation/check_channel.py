"""Finite witnesses for CHANNEL_RU, genuine M, optional physical log-window using Arb."""
from fractions import Fraction as Q
from itertools import product
import argparse
from math import gcd, isqrt, prod


def arithmetic(n):
    fac = [[] for _ in range(n+1)]
    for p in range(2,n+1):
        if not fac[p]:
            for j in range(p,n+1,p):
                u, exponent = j, 0
                while u%p == 0:
                    exponent += 1
                    u //= p
                fac[j].append((p,exponent))
    mu = [0] + [0 if any(e>1 for _,e in f) else (-1)**len(f) for f in fac[1:]]
    chi = [(0,1,0,-1)[n%4] for n in range(n+1)]
    return fac,[u*c for u,c in zip(mu,chi)],chi


def algebra():
    N=3000
    fac,M,chi=arithmetic(N)
    primes=(3,5,11)
    P=prod(primes)
    # Direct coefficient enumeration, not the factored polynomial.
    smooth=[m for m in range(1,N+1) if all(p in primes for p,_ in fac[m])]
    sieve=[0]*(N+1); placebo=[0]*(N+1)
    for m in smooth:
        for k in range(1,N//m+1):
            sieve[m*k]+=chi[m]*M[k]
            placebo[m*k]+=M[k]
    assert sieve==[M[j] if gcd(j,P)==1 else 0 for j in range(N+1)]
    assert placebo[3]!=sieve[3] and sieve[3]==0
    # Pair ledger: simultaneous jumps rn=sm, multiplied by sqrt(uv).
    for r,s in [(1,5),(1,9),(3,5),(9,15),(6,2),(2,3)]:
        u,v=r//gcd(r,s),s//gcd(r,s)
        lhs=sum((Q(M[n]*M[r*n//s]*v,n) for n in range(1,N//r+1) if r*n%s==0),Q())
        rhs=M[u]*M[v]*sum((Q(1,j) for j in range(1,N//(r*v)+1)
                            if M[j] and gcd(j,2*u*v)==1),Q())
        assert lhs==rhs
    # Dirichlet polynomial tail supported on mutually disjoint valuation profiles.
    kmax=2
    profiles=set()
    for bits in product((0,1),repeat=len(primes)):
        div=prod(p**((kmax+1)*k) for p,k in zip(primes,bits))
        indices={div*n for n in range(1,N//div+1) if sieve[n]}
        assert profiles.isdisjoint(indices)
        profiles|=indices
    # Tensor Gram route for the finite-order tail; the arithmetic chi^j cancels
    # the sign of chi in the adjacent local covariance, leaving a negative entry.
    ledger=Q(1)
    for p in primes:
        entry=sum(Q(1,p**i) if i==j else
                  -Q(1,(p+1)*p**min(i,j)) if abs(i-j)==1 else Q(0)
                  for i in range(kmax+1) for j in range(kmax+1))
        ledger*=entry
    rho=prod(Q(p,p+1) for p in primes)
    tail=rho*(prod(1+Q(1,p**(kmax+1)) for p in primes)-1)
    assert ledger-rho==tail>0
    # For the dynamic sieve, within (sqrt(N),N] precisely primes survive.
    ps=[p for p in range(3,isqrt(N)+1,2) if fac[p]==[(p,1)]]
    kept={n for n in range(isqrt(N)+1,N+1) if M[n] and all(n%p for p in ps)}
    assert kept=={n for n in range(isqrt(N)+1,N+1) if fac[n]==[(n,1)]}
    print(f"exact: {N} Euler coefficients, placebo at 3={placebo[3]} vs {sieve[3]}; "
          f"6 rational jump ledgers; tensor projection squared tail={tail}; "
          f"prime-only cut has {len(kept)} indices")


def physical():
    from flint import arb,ctx
    ctx.prec=180
    N=400
    _,M,_=arithmetic(N)
    A,B=arb(127)/2,arb(421)/2
    lo,hi=A.log(),B.log()
    hs=[arb(0),arb(1)/4,arb(2).sqrt()/4]
    eps=arb(2)**-32
    # (width index, multiplier r, remove p=5 or not)
    rows=[(h,r,cut) for h in (1,2) for r,cut in ((1,False),(3,False),(5,False),
                                                 (9,False),(1,True))]
    values=[]; accum={}
    for j,(h,r,cut) in enumerate(rows):
        pre=[arb(0)]
        for n in range(1,N+1):
            m=M[n] if not cut or n%5 else 0
            v=arb(m)/arb(n).sqrt()
            pre.append(pre[-1]+v)
            if m:
                for shift,sign in [(0,-1),(h,1)]:
                    key=(r*n,shift)
                    z=arb(r*n).log()-hs[shift]
                    assert not abs(z-lo)<=2*eps and not abs(z-hi)<=2*eps
                    if lo<z<hi:
                        if key not in accum: accum[key]=[arb(0) for _ in rows]
                        accum[key][j]+=sign*v
        assert B*hs[h].exp()/r < N-1
        values.append(pre)
    coords=sorted(((arb(n).log()-hs[h],vec) for (n,h),vec in accum.items()),
                  key=lambda t:float(t[0]))
    assert all(z1+2*eps<z2 for (z1,_),(z2,_) in zip(coords,coords[1:]))
    def floor_proved(z):
        n=int(float(z))
        assert n<z<n+1
        return n
    def f(j,x):
        h,r,_=rows[j]
        y=x.exp()/r
        l,u=floor_proved(y),floor_proved(y*hs[h].exp())
        return values[j][u]-values[j][l]
    def dot(a,b):
        return sum((x*y for x,y in zip(a,b)),arb(0))
    actual=[[] for _ in rows]; ledger=[[] for _ in rows]
    for z,vec in coords:
        for j in range(len(rows)):
            # Genuine two evaluations of h*A_h, not matching the integer key.
            v=f(j,z+eps/2)-f(j,z-eps/2)
            assert abs(v-vec[j])<arb(10)**-45
            actual[j].append(v)
            ledger[j].append(vec[j])
    for j in range(len(rows)):
        for k in range(len(rows)):
            assert abs(dot(actual[j],actual[k])-dot(ledger[j],ledger[k]))<arb(10)**-43
    perm={row:i for i,row in enumerate(rows)}
    i=perm[1,1,False]; j=perm[1,5,False]; k=perm[1,9,False]
    cross=dot(actual[i],actual[j]); forbidden=dot(actual[i],actual[k])
    assert cross<0 and abs(forbidden)<arb(10)**-43
    i=perm[1,1,True]
    high=dot(actual[i],actual[j])
    assert abs(high)<arb(10)**-43
    edges=[lo]+[z for z,_ in coords]+[hi]
    full=sum(((r-l)*f(i,(r+l)/2)*f(j,(r+l)/2) for l,r in zip(edges,edges[1:])),arb(0))
    assert not full.contains(0)
    print(f"Arb: {len(coords)} distinct locations; 100 Gram entries within 1e-43; "
          f"true 5-shift={cross.str(7)}, 9-shift={forbidden.str(2)}; "
          f"orthogonality after 5-sieve: micro={high.str(2)}, UNFILTERED={full.str(8)}")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--arb",action="store_true")
    args=parser.parse_args()
    algebra()
    if args.arb: physical()

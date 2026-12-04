"""Exact horizontal Gram tests for the parity split. No numerical GRH test.

k(log y)=y^(-1/2) 1_[2/5,1)(y), u(a)=min(1,max(0,a/X-1)).
Thus n^(-1/2) k(log(y/n)) = y^(-1/2) 1_[2n/5,n)(y), with the
ACTUAL square-root weight; d t=d y/y. Fields below store integral
numerators, with the common factors y^(-1/2) and 1/X kept in the Gram.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import gcd, prod

@lru_cache(None)
def mu(n):
    p,k=2,0
    while p*p<=n:
        if n%p==0:
            n//=p
            if n%p==0:
                return 0
            k+=1
        p+=1
    return (-1)**(k+(n>1))

def chi(n):
    return (0,1,0,-1)[n%4]

def u_num(a,X):
    return min(max(a-X,0),X)

def squarefree_odd_divisors(P):
    return [b for b in range(1,P+1,2) if P%b==0 and mu(b)]

def compact(d):
    return {k:v for k,v in d.items() if v}

def small_lab():
    X,P=15,3*5*7
    lo,hi=Q(10),Q(96)
    N=int(hi*5/2)
    bs=squarefree_odd_divisors(P)
    selectors=list(product((-1,1),repeat=4))
    direct=defaultdict(int)    # keyed by (a gcd label, original mu sign, n)
    copro=defaultdict(int)     # independent a=bm with coprimality forced
    D=defaultdict(int)         # direct mu^2 chi formula for the signed difference
    wrong_mu=defaultdict(int)
    wrong_theta=defaultdict(int)
    for a in range(X+1,N+1,1):
        m,c=mu(a),chi(a)
        if not c:continue
        b=gcd(a,P)
        for q in range(1,N//a+1,2):
            n=a*q
            w=c*chi(q)*u_num(a,X)
            if m: direct[b,m,n]+=m*w
            D[b,n]+=m*m*w
            wrong_mu[b,n]+=m*w  # mu instead of mu^2
            wrong_theta[n]+=c*m*m*w  # theta=chi(a) is not a function of b
    for b in bs:
        for m in range(1,N//b+1,2):
            if gcd(m,P)!=1 or not mu(m):
                continue
            a=b*m
            for q in range(1,N//a+1,2):
                copro[b,mu(b)*mu(m),a*q]+=mu(b)*mu(m)*chi(b)*chi(m)*chi(q)*u_num(a,X)
    assert compact(copro)==compact(direct)
    correct_theta=defaultdict(int)
    for (b,n),val in D.items():
        correct_theta[n]+=chi(b)*val
    assert compact(wrong_mu)!=compact(D)
    assert wrong_theta[19] != correct_theta[19] # gcd(19,P)=1 but chi(19)=-1
    for b in bs:
        for n in range(1,N+1):
            assert D[b,n]==direct[b,1,n]-direct[b,-1,n]

    cuts={lo,hi}
    for n in range(1,N+1,2):
        cuts.update(v for v in (Q(2*n,5),Q(n)) if lo<v<hi)
    cuts=sorted(cuts)
    # Entries at midpoints are complete real arithmetic fields, not random signs.
    rows=[]; weights=[]
    for l,r in zip(cuts,cuts[1:]):
        mid=(l+r)/2
        active=[n for n in range(1,N+1,2) if 2*n<5*mid and mid<n]
        js={(b,m):sum(direct[b,m,n] for n in active) for b in bs for m in (-1,1)}
        ds={b:sum(D[b,n] for n in active) for b in bs}
        full=sum(js.values())
        rows.append((js,ds,full))
        weights.append((1/l-1/r)/X**2)
    def energy(v):
        return sum(w*x*x for w,x in zip(weights,v))
    E=energy([j for _,_,j in rows])
    assert E>0
    def state(b):
        return 2*int(b%3==0)+int(b%5==0)
    mask_checks=nonfactor=0
    for h in selectors:
        th={b:h[state(b)] for b in bs}
        nonfactor+=int(h[0]*h[3]!=h[1]*h[2])
        plus=[sum(js[b,th[b]] for b in bs) for js,_,_ in rows]
        minus=[sum(js[b,-th[b]] for b in bs) for js,_,_ in rows]
        dif=[sum(th[b]*ds[b] for b in bs) for _,ds,_ in rows]
        assert all(v+w==full and v-w==d for v,w,d,(_,_,full) in zip(plus,minus,dif,rows))
        assert 2*(energy(plus)+energy(minus))==E+energy(dif)
        mask_checks+=1
    assert nonfactor==8
    # Stronger quadratic pair-mask check: not just an outer product theta_b theta_c.
    gram={(b,c):sum(w*ds[b]*ds[c] for w,(_,ds,_) in zip(weights,rows)) for b in bs for c in bs}
    assert any(gram[b,c] for b in bs for c in bs if (b%3==0)!=(c%3==0))
    for h in selectors:
        def pairmask(b,c):
            return h[2*int(b%3==0)+int(c%3==0)]
        via_gram=sum(pairmask(b,c)*g for (b,c),g in gram.items())
        via_fields=Q(0)
        for w,(js,_,_) in zip(weights,rows):
            # Independent direct sweep of two endpoint classes in the arithmetic field.
            left=sum(js[b,1]-js[b,-1] for b in bs if b%3)
            right=sum(js[b,1]-js[b,-1] for b in bs if not b%3)
            via_fields+=w*(h[0]*left*left+(h[1]+h[2])*left*right+h[3]*right*right)
        assert via_fields==via_gram
    print(f"gcd/cofactor arrays agree for n <= {N}; {len(bs)} labels; {len(rows)} horizontal intervals")
    print(f"all {mask_checks} local sign tables and 16 quadratic pair tables agree; 8 nonfactorable tables in each family")
    print("wrong mu^2 replacement rejected; illegal theta=chi(a) differs already at the n=19 coefficient")

def threshold():
    X,Y,k=4200,43,3
    primes=[p for p in range(3,Y+1,2) if all(p%d for d in range(2,int(p**0.5)+1))]
    P=prod(primes)
    chosen=sorted(prod(s) for s in combinations(primes,k) if 4*X<=3*prod(s) and 5*prod(s)<=7*X)
    assert len(chosen)>=4 and all(mu(b)==-1 and gcd(b,P)==b for b in chosen)
    assert {chi(b) for b in chosen}=={1,-1}
    # z=e^t in [5X/8, 2X/3]; b/X in [4/3,7/5]. All selected b-atoms
    # remain fully visible throughout. Test existence anywhere in this closed band,
    # not just a midpoint. A kernel atom is nonzero for 2a q/5 <= z < a q.
    L,R=Q(5*X,8),Q(2*X,3)
    N=int(5*R/2)
    seen=defaultdict(list)
    for a in range(X+1,N+1):
        if not (mu(a) and chi(a)):continue
        b=gcd(a,P)
        if b not in chosen:continue
        for q in range(1,N//a+1,2):
            n=a*q
            if Q(2*n,5)<=R and n>L:
                seen[b].append((a,q))
    signed=0; aligned=0; unsigned=0
    for b in chosen:
        assert seen[b]==[(b,1)]
        assert Q(2*b,5)<L and b>R
        v=mu(b)**2*chi(b)*u_num(b,X)
        signed+=v; aligned+=chi(b)*v; unsigned+=abs(v)
    assert aligned==unsigned>abs(signed)
    # Alter an actual coefficient instead of changing the admissible mask.
    flip=chosen[0]
    assert aligned-2*u_num(flip,X)!=unsigned
    print(f"thin-bin isolation, k={k}: {chosen}; all (a,q)=(b,1)")
    print(f"D coefficient sum on selected classes only, in units y^(-1/2)/X: unaligned={signed}, aligned={aligned}=l1")
    print("single signed-coefficient corruption breaks the equality")

if __name__=="__main__":
    small_lab()
    threshold()

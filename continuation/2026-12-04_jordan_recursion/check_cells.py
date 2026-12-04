"""Finite matching on actual primes. Counts are diagnostics, not density estimates."""
from bisect import bisect_left
from math import isqrt, prod
from collections import Counter

def chi(p):return 1 if p%4==1 else -1
def measure(pairs):return {p for a in pairs for p in a}
def cut_groups(items,lower,upper,h,k):
    # Edge pieces left alone. Use labels only inside complete cells.
    start=lower+k
    stop=start+h*((upper-start)//h)
    from collections import defaultdict
    groups=defaultdict(list);u=[]
    for p in items:
        if not start<=p<stop:u.append(p)
        else:groups[(p-start)//h].append(p)
    cost=len(u)+sum(abs(sum(map(chi,c))) for c in groups.values())
    return cost,groups,u
def from_cells(items,lo,hi,h):
    k=min(range(h),key=lambda k:cut_groups(items,lo,hi,h,k)[0])
    cost,groups,u=cut_groups(items,lo,hi,h,k)
    pairs=[]
    for c in groups.values():
        a=[p for p in c if chi(p)==1]; b=[p for p in c if chi(p)==-1]
        n=min(len(a),len(b));pairs.extend(zip(a[:n],b[:n]))
        u.extend(a[n:]+b[n:])
    assert len(u)==cost and len(u)+2*len(pairs)==len(items)
    assert measure(pairs).isdisjoint(u) and measure(pairs).union(u)==set(items)
    assert all(chi(p)*chi(r)==-1 and abs(p-r)<h for p,r in pairs)
    return pairs,sorted(u)
def main():
    n=2**16
    fac=list(range(n))
    for i in range(2,isqrt(n-1)+1):
        if fac[i]==i:
            for j in range(i*i,n,i):
                if fac[j]==j:fac[j]=i
    primes=[i for i in range(3,n,2) if fac[i]==i]
    first=[]; second=[]; remaining=[]
    for j in range(1,16):
        p=2**j;h=1
        while (h+1)**5<=p*p:h+=1
        xs=primes[bisect_left(primes,p):bisect_left(primes,2*p)]
        a,b=from_cells(xs,p,2*p,h);c,u=from_cells(b,p,2*p,max(1,isqrt(p)))
        first+=a; second+=c;remaining+=u
    a0=measure(first);a1=measure(second);u=set(remaining)
    assert a0.isdisjoint(a1) and (a0|a1).isdisjoint(u) and a0|a1|u==set(primes) and len(second)>0
    covered=a0|a1
    counts=Counter()
    partners={p:r for p,r in first+second}
    for q in range(1,n,2):
        f=[];j=q
        while j>1:f.append(fac[j]);j//=fac[j]
        if len(set(f))!=len(f):continue
        e=prod(p for p in f if p in u)
        assert e*prod(p for p in f if p in covered)==q
        counts["all"]+=1
        counts["small" if e<=100 else "tail"]+=1
        counts["newly fully covered"]+=e==1 and any(p in a1 for p in f)
        counts["both in one pair"]+=any(partners.get(p) in f for p in f)
    assert counts["all"]==counts["small"]+counts["tail"]
    assert min(counts[x] for x in ("both in one pair","newly fully covered","tail"))>0
    print("odd primes < 65536:",len(primes),"first pairs:",len(first),"additional pairs in actual surplus:",len(second),"unpaired:",len(u))
    print("complete conductor partition on the same interval; finite core threshold 100:",dict(counts))

if __name__=="__main__":
    main()

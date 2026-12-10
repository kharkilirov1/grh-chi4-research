"""Exact finite arithmetic controls for paired prime masks and a stationary arc."""
from collections import defaultdict
from math import isqrt

def sieve(n):
    flags=bytearray([1])*(n+1)
    flags[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if flags[p]:
            count=(n-p*p)//p+1
            flags[p*p:n+1:p]=b'\0'*count
    return flags

def run():
    R=1000000
    H=120000
    s=1024
    modulus=24
    b=sieve(R+H)
    primes=[p for p in range(R+1,R+H+1) if b[p]]
    buckets=defaultdict(list)
    for p in primes:
        buckets[(p-R-1)//s,p%modulus].append(p)
    pairs=[]
    for (c,r),pp in list(buckets.items()):
        if r%4==1:
            pairs.extend(zip(pp,buckets.get((c,(-r)%modulus),())))
    # Exact test: e(-(p-R)^2/(8R)) lies within 1/8 turn of j/16.
    period=8*R
    def in_sector(p,j):
        d=(-16*((p-R)**2)-j*period)%(16*period)
        return min(d,16*period-d)<=2*period
    candidates=[[(p,q) for p,q in pairs if in_sector(p,j) and in_sector(q,j)] for j in range(16)]
    j=max(range(16),key=lambda u:len(candidates[u]))
    erased=set(candidates[j][:len(pairs)//20])
    assert len(erased)>0
    retained=[x for x in pairs if x not in erased]
    for family in (pairs, retained):
        counts=defaultdict(int)
        for p,q in family:
            assert b[p] and b[q] and p%4==1 and q%4==3 and abs(p-q)<s
            counts[p*p%modulus]+=1
            counts[q*q%modulus]-=1
        assert all(x==0 for x in counts.values())
    for p,q in erased:
        assert in_sector(p,j) and in_sector(q,j)
    # After common rotation each atom deleted has real part >= 1/sqrt(2),
    # so the larger of the two masked moduli is >= len(erased)/sqrt(2).
    print(f'R={R}, H={H}, microcell={s}, M={modulus}, primes={len(primes)}')
    print(f'pool={2*len(pairs)}, trimmed={2*len(retained)}, erased_pairs={len(erased)}')
    print(f'exact low rational cancellation at all j/{modulus}: both masks')
    print(f'common arc center={j}/16; max stationary modulus >= {len(erased)}/sqrt(2)')
    k=min(100,len(candidates[j])//2)
    assert k>0
    true_counts=defaultdict(int)
    for p in primes:
        true_counts[p*p%modulus]+=1 if p%4==1 else -1
    for num_pairs in (k,2*k):
        removed={p for pair in candidates[j][:num_pairs] for p in pair}
        assert len(removed)==2*num_pairs
        masked_counts=defaultdict(int)
        for p in primes:
            if p not in removed:
                masked_counts[p*p%modulus]+=1 if p%4==1 else -1
        assert all(masked_counts[u]==true_counts[u] for u in range(modulus))
    print(f'nested full-baseline deletions: {2*k}, {4*k}; all signed residue counts unchanged')
    print(f'larger stationary modulus for nested variants >= {k}/sqrt(2)')

if __name__=='__main__':
    run()

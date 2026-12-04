"""Independent direct convolution, phaseless decoding, and AND extremal support."""
from itertools import product
from math import prod
from check_transport import chi, mu, divs


def chi8(n):
    return (0,1,0,-1,0,-1,0,1)[n%8]


def system(P):
    sf=[prod(p for p,e in zip(P,vec) if e) for vec in product((0,1),repeat=len(P))]
    arr=[prod(p**e for p,e in zip(P,vec)) for vec in product((0,1,2),repeat=len(P))]
    pairs={n:[(j,n//j) for j in sf if not n%j and n//j in sf] for n in arr}
    return sorted(sf),sorted(arr),pairs


def solve(nlist, pairs, rule, char):
    return {n:sum(mu(j)*char(j)*char(k)*rule[k] for j,k in pairs[n]) for n in nlist}


if __name__=='__main__':
    P=(3,5,7); sf,arr,mp=system(P); ds={r:divs(r) for r in sf}
    nulls=0
    for fig in product((-1,1),repeat=len(sf)):
        f=dict(zip(sf,fig)); c=solve(arr,mp,f,chi); c8=solve(arr,mp,f,chi8)
        assert all(abs(c[n])==abs(c8[n]) for n in arr)
        nulls+=int(c!=c8)
        bit={b:abs(c[b])//2%2 for b in sf if b>1}
        for n in sf:
            assert f[n]==f[1]*(-1)**sum(bit[b] for b in ds[n] if b>1)
        for r in sf:
            for s in sf:
                if s==1 or any(r%p==0 and s%p==0 for p in P): continue
                assert c[r*r*s]==mu(r)*sum(chi(v)*c[s*v] for v in ds[r])
    assert nulls>0
    fm={n:mu(n) for n in sf}; c=solve(arr,mp,fm,chi)
    assert abs(c[15])==4 and (abs(c[15])//2)%2==0 and abs(c[105])==8
    print('PASS 256 rules: phaseless recovery of all 2048 signs up to global sign; '
          'all propagated nonsquares match; chi4/chi8 have identical absolute cost, '
          f'but signed coefficients differ in {nulls} tables; parity prime-only bits hide 4 and 8.')
    P=(3,5,7,11,13); sf,arr,mp=system(P); gate=3*5*7
    f={j:(-1 if j%gate==0 else 1) for j in sf}
    c=solve(arr,mp,f,chi)
    assert [j for j in sf if j>1 and c[j]]==[gate]
    outside=[j for j in sf if not any(j%p==0 for p in (3,5,7))]
    square={j*j for j in sf}
    expected={gate*v*k*k for v in divs(gate) if v<gate for k in outside}
    assert {n for n in arr if n not in square and c[n]}==expected
    assert all(abs(c[n])==2 for n in expected)
    print(f'PASS AND(3,5,7): exactly one nonconstant squarefree coefficient, '
          f'{len(expected)} regenerated nonsquares on 5 primes; all absolute values 2.')

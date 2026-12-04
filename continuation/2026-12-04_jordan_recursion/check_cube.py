"""Actual 8-vertex conductor cube, exact marking algebra and the log-edge sign."""
from itertools import product,combinations
from math import prod
from fractions import Fraction as F
from flint import arb,acb,ctx,fmpz
from check_true import G,chi

def prime(base,mod):
    p=base+((mod-base)%4)
    while not fmpz(p).is_prime():p+=4
    return p

def main():
    ctx.prec=280
    pairs=[(prime(n,1),prime(n,3)) for n in (10**8,10**10,10**12)]
    assert all(abs(p-r)**3<min(p,r) for p,r in pairs)
    y=arb(9)*prod(p for p,r in pairs)/2
    v={}
    for bits in product(range(2),repeat=3):
        ss=[pair[j] for pair,j in zip(pairs,bits)]
        assert y/5<prod(ss)<y/4
        v[bits]=G(ss,y)
    raw=sum(map(abs,v.values()))
    edge=sum(abs(v[(0,x,z)]+v[(1,x,z)]) for x,z in product(range(2),repeat=2))
    face=sum(abs(sum(v[(x,b,z)] for x,b in product(range(2),repeat=2))) for z in range(2))
    cube=abs(sum(v.values()))
    assert cube>0 and raw/edge>1000 and edge/face>1000 and face/cube>1000
    print("3 real prime swaps, 8 genuine G_q; gain by each additional dimension:",
          (raw/edge).str(10),(edge/face).str(10),(face/cube).str(10))
    print("total pre/post variation ratio:",(raw/cube).str(12))
    last=max(v,key=lambda bits:prod(pair[j] for pair,j in zip(pairs,bits)))
    cut=abs(sum(x for bits,x in v.items() if bits!=last))
    assert cut>raw/10 and cut>cube*10**15
    print("sharp cut that loses just the largest vertex: magnitude / raw variation",(cut/raw).str(10))
    # Actual local coefficients a_p(2): count according to the number of doubly
    # occupied pairs in two independent ways.
    sets=[(5,3),(13,11),(17,19)]
    ap=lambda p:(F(1,p**3)-F(chi(p),p*p))/(1-F(1,p**3))
    ms=[p for pair in sets for p in pair];grp=[F(0)]*4
    for j in range(7):
        for sub in combinations(ms,j):
            k=sum(p in sub and r in sub for p,r in sets)
            grp[k]+=prod(ap(p) for p in sub)
    coeff=[F(1)]
    for p,r in sets:
        s=1+ap(p)+ap(r);d=ap(p)*ap(r)
        coeff=[s*x+d*y for x,y in zip(coeff+[0],[0]+coeff)]
    assert grp==coeff and grp[1]!=0 and sum(grp[2:])!=0
    assert grp[0]+grp[1]!=sum(grp)  # nontrivial double-choice defect
    # J'(0,L) from the explicit half-line Laplace integral for the log model.
    L=arb(10)**5;z=acb(1,-L)
    model=((arb(1).digamma()+acb(0,arb.pi()/2)-z.log())/z).real/arb.pi()
    assert abs(model*L+1)<arb("0.001") and model<0
    print("all 4 marked double-occupancy coefficients exact; L times log-model inverse at 1e5:",(L*model).str(13))

if __name__=="__main__":
    main()

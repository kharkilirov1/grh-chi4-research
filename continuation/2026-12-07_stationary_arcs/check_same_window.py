"""Rational enclosures of two order-16 coefficients at the same rational phase."""
from fractions import Fraction as F
from math import isqrt
from collections import Counter
import numpy as np
from certify_full_window import primes_between, root_table

R=65536
J=8*R
S=1<<27
primes=primes_between(R,isqrt(2**31))
roots_re,roots_im=root_table(J,S)
root_error=F(4*(J.bit_length()-1),S)
assert ((1+F(2,S))**(J.bit_length()-1)-1)*F(3,2)<=root_error


def signed_roots(primes,k):
    phase=(-k*primes**2)%J
    sign=1-2*(phase>=J//2).astype(np.int64)
    if k%2:
        sign=sign*(1-2*(primes%4==3).astype(np.int64))
    return sign*roots_re[phase%(J//2)],sign*roots_im[phase%(J//2)]


def multiply(z,w):
    return (z[0]*w[0]-z[1]*w[1], z[1]*w[0]+z[0]*w[1])


def l1(z):
    return abs(z[0])+abs(z[1])


def newton_bounds(primes,m):
    sums=[None]
    for k in range(1,m+1):
        re,im=signed_roots(primes,k)
        sums.append((F(int(re.sum()),S),F(int(im.sum()),S)))
    eps=len(primes)*root_error
    coeff=[(F(1),F(0))]
    error=[F(0)]
    for j in range(1,m+1):
        re=im=rad=F(0)
        for k in range(1,j+1):
            term=multiply(sums[k],coeff[j-k])
            sgn=1 if k%2 else -1
            re+=sgn*term[0]
            im+=sgn*term[1]
            rad+=(l1(sums[k])+eps)*error[j-k]+eps*l1(coeff[j-k])
        coeff.append((re/j,im/j))
        error.append(rad/j)
    def bounds(j):
        z=coeff[j];r=error[j]
        return (max(F(0), max(abs(z[0]),abs(z[1]))-r),l1(z)+r)
    return bounds(1),bounds(m)


def delete_pairs(primes,count,modulus):
    # Sort local opposite pairs by projection onto the negative full direction.
    re,im=signed_roots(primes,1)
    full_re,full_im=int(re.sum()),int(im.sum())
    scores={int(p):-int(x)*full_re-int(y)*full_im for p,x,y in zip(primes,re,im)}
    cells={}
    for p in map(int,primes):
        cells.setdefault((p//1024,p%modulus),[]).append(p)
    pairs=[]
    for (cell,residue),left in cells.items():
        if residue%4!=1:
            continue
        right=cells.get((cell,-residue%modulus),[])
        left=sorted(left,key=scores.get,reverse=True)
        right=sorted(right,key=scores.get,reverse=True)
        pairs.extend((scores[p]+scores[q],p,q) for p,q in zip(left,right))
    chosen=sorted(pairs,reverse=True)[:count]
    assert len(chosen)==count and chosen[-1][0]>0
    erased={p for _,p,q in chosen}|{q for _,p,q in chosen}
    assert len(erased)==2*count
    assert all(p%4==1 and q%4==3 and (p+q)%modulus==0 for _,p,q in chosen)
    return np.array([p for p in primes if int(p) not in erased],dtype=np.int64)


def signed_residues(primes,modulus):
    out=Counter()
    for v in primes:
        p=int(v)
        out[p*p%modulus]+=1 if p%4==1 else -1
    return out


if __name__=='__main__':
    m=16
    M=60
    masked=delete_pairs(primes,80,M)
    assert signed_residues(primes,M)==signed_residues(masked,M)
    (lo1,up1),(lom,upm)=newton_bounds(primes,m)
    (bl1,bu1),(blm,bum)=newton_bounds(masked,m)
    assert min(lo1,lom)>0
    print("R, m, full, retained, signed residues preserved modulo:",R,m,len(primes),len(masked),M)
    print("ceil upper full |Theta|:",-(-up1.numerator//up1.denominator))
    print("floor lower retained |Theta|:",bl1.numerator//bl1.denominator)
    ratio=blm/upm
    print("floor certified lower factor for |elementary coefficient of order 16|:",ratio.numerator//ratio.denominator)
    assert ratio>100

    prefix_length=isqrt(2**31)//4
    offsets=primes-R
    erase=(offsets<=prefix_length)&((offsets**2%(8*R))<2*R)
    retained=primes[~erase]
    runs=int((~erase)[0])+int(np.sum(erase[:-1]&(~erase[1:])))
    (qlo,qup),(elo,eup)=newton_bounds(retained,m)
    factor=elo/upm
    print("fixed quarter; prefix, removed, retained prime runs:",prefix_length,int(erase.sum()),runs)
    print("fixed quarter; floor amplitude lower, floor degree-16 factor lower:",
          qlo.numerator//qlo.denominator, factor.numerator//factor.denominator)
    assert qlo>up1 and factor>100

"""NM6 exact checks: one product cutoff, actual mu*chi4 signs, no floating point."""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, gcd, isqrt, prod

@cache
def fac(n):
    out=[]
    p=2
    while p*p<=n:
        if n%p:
            p+=1; continue
        e=0
        while not n%p: n//=p; e+=1
        out.append((p,e))
    if n>1: out.append((n,1))
    return tuple(out)

def mu(n): return 0 if any(i>1 for p,i in fac(n)) else (-1)**len(fac(n))
def chi(n): return 0 if n%2==0 else (1 if n%4==1 else -1)
@cache
def div(n):
    return tuple(prod(p**i for (p,_),i in zip(fac(n),exps))
                 for exps in product(*(range(e+1) for p,e in fac(n))))

@cache
def mk(n,k): return int(n==1) if not k else sum(mu(a)*chi(a)*mk(n//a,k-1) for a in div(n))
@cache
def lk(n,k): return int(n==1) if not k else sum(chi(a)*lk(n//a,k-1) for a in div(n))

def tail(n,k,X): return sum(mk(a,k)*lk(n//a,k) for a in div(n) if a>X)

cnt=0
for X in (1,9,85,261):
    for k in range(1,8):
        for n in range(1,700,2):
            y=tail(n,k,X); gs=prod(k//gcd(k,e) for p,e in fac(n))
            assert y%gs==0
            assert y==int(n==1)-sum(mk(a,k)*lk(n//a,k) for a in div(n) if a<=X)
            if mu(n):
                assert y==chi(n)*k**len(fac(n))*sum(mu(a) for a in div(n) if a>X)
            cnt+=1
print(f'G0,G1: {cnt} exact inverse/content tests.')

def det(m):
    a=[list(map(Fraction,row)) for row in m]; d=Fraction(1)
    for i in range(len(a)):
        ii=next((j for j in range(i,len(a)) if a[j][i]),None)
        if ii is None:return 0
        if ii!=i:a[i],a[ii]=a[ii],a[i];d=-d
        p=a[i][i];d*=p
        for j in range(i+1,len(a)):
            b=a[j][i]/p
            for c in range(i,len(a)):a[j][c]-=b*a[i][c]
    return d

def U(r,k,l):
    return sum((-1)**j*comb(k,j)*comb(k+r-j-1,r-j) for j in range(l+1,min(k,r)+1))

hm=0
for k in range(1,9):
    for l in range(k+1):
        for r in range(l+1,l+5):
            if l==k:
                assert U(r,k,l)==0;continue
            assert U(r,k,l)==(-1)**(l+1)*comb(r-1,l)*comb(k+r-l-1,k-l-1)
            g=(-1)**(l+1)*comb(k-1,l)
            for size in (k,k+1):
                lhs=det([[U(r+i+j,k,l) for j in range(size)] for i in range(size)])
                assert lhs==((-1)**(k*(k-1)//2)*g**k if size==k else 0)
                hm+=1
for p,k,l in product((3,5),range(1,5),range(4)):
    for r in range(l+1,6):
        assert tail(p**r,k,p**l)==chi(p)**r*U(r,k,l)
print(f'G2,G3: {hm} Hankel determinants versus independent binomial tail; full-axis support checked.')

ps=(29,31,37,43,41,47); X=28**2
assert max(ps)**2<3*X<3*min(ps)**2
for k in range(1,8):
    full=[[tail(p*q,k,X) for q in ps] for p in ps]
    t=k*(k+1)//2; N=len(ps)
    assert det(full)==(-t)**(N-1)*(N*k*k-t)
    for i,p in enumerate(ps):
        for j,q in enumerate(ps):
            ordered=k*k*chi(p)*chi(q)
            assert full[i][j]==ordered-(t if i==j else 0)
            field=(Fraction(k*k)*chi(p)*chi(q) if i!=j else Fraction(k*k-k,2))
            assert field==tail(p*q,k,X)
    assert tail(ps[0]**2,k,X)!=k*k
print('G4: front matrix rank=6; signed determinant, multiplicity of a square, and all unique outputs verified.')

def mul(f,g,m):
    z=defaultdict(Fraction)
    for (deg,n),a in f.items():
        for (e,v),b in g.items():
            if deg+e<=m:z[(deg+e,n*v)]+=a*b
    return {a:b for a,b in z.items() if b}

# Finite rational check of the formal convolutional logarithm in G6.
small=(17,19)
for k,m in product(range(1,6),range(1,8)):
    ppoly={(0,1):1}
    lg={}
    for p in small:
        ppoly=mul(ppoly,{(r,p**r):(-chi(p))**r*comb(k,r) for r in range(min(k,m)+1)},m)
        for j in range(1,m+1):lg[(j,p**j)]=-Fraction(k*chi(p)**j,j)
    calc={(0,1):1}; term={(0,1):1}
    for j in range(1,m+1):
        term={z:c/j for z,c in mul(term,lg,m).items()}
        for z,c in term.items():calc[z]=calc.get(z,0)+c
    assert {z:v for z,v in calc.items() if v}==ppoly
    for (j,n),v in ppoly.items():
        if j==m:
            expected=prod((-chi(p))**e*comb(k,e) for p,e in fac(n))
            assert expected==v
print('G6: 35 exact prime-multiset exponential factorizations, rational arithmetic.')

@cache
def all_words(n,k):
    if not k:return ((),) if n==1 else ()
    return tuple(((a,b),)+w for m in div(n) for a in div(m)
                 for b in [m//a] if mu(a)*chi(a)*chi(b)
                 for w in all_words(n//m,k-1))
def valid(w,X):return prod(a for a,b in w)>X
def sg(w):return prod(mu(a)*chi(a)*chi(b) for a,b in w)
def rot(w):return {w[i:]+w[:i] for i in range(len(w))}
def right_orbits(n,k,X,wrong=False):
    val=0
    for s in div(k):
        if not mu(s):continue
        exps=fac(n)
        if any(e%s for p,e in exps):continue
        m=prod(p**(e//s) for p,e in exps)
        val+=mu(s)*sum((sg(w) if wrong else sg(w)**s) for w in all_words(m,k//s)
                        if prod(a for a,b in w)**s>X)
    return val
nc=0
for k in range(1,7):
    for n in range(1,154,2):
        for X in (1,4,12):
            ws=[w for w in all_words(n,k) if valid(w,X)]
            assert sum(map(sg,ws))==tail(n,k,X)
            primitive={w:sg(w) for w in ws if len(rot(w))==k and w==min(rot(w))}
            expected=k*sum(primitive.values())
            assert expected==right_orbits(n,k,X)
            nc+=1
assert right_orbits(25,2,4) != right_orbits(25,2,4,wrong=True)
print(f'G7: {nc} signed rotation tests including powers and composites; signed repeat bug at n=25,k=2 rejected.')

# Averaging is not an integer operation. On a coordinate plateau it is exact,
# and averaging a Hankel determinant is not averaging its polynomial entries.
for k in range(1,8):
    for p,q in product(ps,repeat=2):
        assert set(tail(p*q,k,T) for T in range(79,800,13))=={mk(p*q,k)}
w=Fraction(1,4)
assert w*tail(7,3,5)+(1-w)*tail(7,3,7)==Fraction(3,4)
k=3
m=[[w*U(5+i+j,k,0)+(1-w)*U(5+i+j,k,1) for j in range(k)] for i in range(k)]
g=w*(-1)+(1-w)*2
assert det(m)==-g**3 and det(m)!=w*1+(1-w)*(-8)
print('True common-cutoff plateau: every layered coefficient identical; '
      'off-plateau mean=3/4, Hankel of mean=-125/64 vs mean of determinants=-23/4.')

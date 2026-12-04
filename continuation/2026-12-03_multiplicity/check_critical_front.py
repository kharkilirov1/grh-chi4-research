"""Exact finite witness for critical-line extrapolation algebra (not the asymptotic theorem)."""
from fractions import Fraction as Q
from math import comb, factorial


def cheb(n,x):
    a,b=Q(1),x
    for _ in range(n): a,b=b,2*x*b-a
    return a


def poly_cheb(n):
    # Coefficients of T_n(1-2x), independent of point evaluation.
    a,b=[Q(1)],[Q(1),Q(-2)]
    for _ in range(n):
        t=[Q(0)]*(len(b)+1)
        for i,v in enumerate(b):t[i]+=2*v;t[i+1]-=4*v
        for i,v in enumerate(a):t[i]-=v
        a,b=b,t
    return a


def solve(a,v):
    m=[row[:]+[c] for row,c in zip(a,v)]
    for i in range(len(m)):
        p=m[i][i]
        assert p
        m[i]=[e/p for e in m[i]]
        for j in range(len(m)):
            if i!=j:
                q=m[j][i]
                m[j]=[x-q*y for x,y in zip(m[j],m[i])]
    return [row[-1] for row in m]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def moment(f,j):
    return sum(Q(v,i+j+1) for i,v in enumerate(f))


cases=0
for d,W,k,n in ((40,8,4,3),(55,9,5,4),(80,13,6,7),(27,5,3,1)):
    xx=[Q(m-d,W) for m in range(k+1)]
    mass=[Q(comb(k,m),2**k) for m in range(k+1)]
    rhs=[dot(mass,[x**j for x in xx]) for j in range(n+1)]
    gram=[[Q(1,i+j+1) for j in range(n+1)] for i in range(n+1)]
    f=solve(gram,rhs)  # physical R(t) = f((t-d)/W)/W on the slab
    cc=poly_cheb(n)
    src=dot(mass,[cheb(n,1-2*x) for x in xx])
    assert [moment(f,j) for j in range(n+1)] == rhs
    assert dot(cc,[moment(f,j) for j in range(n+1)])==src
    assert src >= cheb(n,1+Q(2*(d-k),W)) > 1
    physical_norm_sq=dot(f,rhs)/W
    assert W*physical_norm_sq >= src**2
    trunc=solve([v[:-1] for v in gram[:-1]],rhs[:-1])
    assert dot(cc,[moment(trunc,j) for j in range(n+1)]) != src
    assert abs(cheb(n,1-2*Q(3))) <= (4*3)**n
    cases+=1
print(f'CF1/5: {cases} rational Hilbert-space slab witnesses; sqrt(W), extrapolation sign, last-moment null.')


# Complex Gaussian-rational source: independent atom enumeration vs generating function.
def add(a,b): return a[0]+b[0],a[1]+b[1]
def mul(a,b): return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def scale(a,q):return a[0]*q,a[1]*q
def power(a,n):
    t=(1,0)
    for _ in range(n):t=mul(t,a)
    return t
def conv(a,b):
    n=len(a);out=[(0,0)]*n
    for i,x in enumerate(a):
        for j,y in enumerate(b[:n-i]):
            out[i+j]=add(out[i+j],mul(x,y))
    return out

checked=0
for k in (2,3,4,5):
    for phase in ((0,1),(-1,0),(Q(3,5),Q(4,5))):
        D=43
        for n in range(k+1):
            src=(0,0)
            for m in range(k+1):
                src=add(src,scale(power(phase,m),Q(comb(k,m)*(D-m)**n,2**k)))
            h=[scale(phase,Q((-1)**j,2*factorial(j))) for j in range(n+1)]
            h[0]=add(h[0],(Q(1,2),0))
            coeff=[(Q(D**j,factorial(j)),0) for j in range(n+1)]
            for _ in range(k):coeff=conv(coeff,h)
            assert src==scale(coeff[-1],factorial(n))
            if phase==(-1,0):assert (src==(0,0)) == (n<k)
            else:assert src!=(0,0)
            checked+=1
print(f'CF6: {checked} complex rational coefficients via two routes; A=0 kills exactly the first k moments.')

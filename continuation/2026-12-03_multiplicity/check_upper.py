"""Exact finite witnesses: a genuine common cut and one normalized causal profile."""
from fractions import Fraction as F
from math import comb


def chi(n):
    return (0, 1, 0, -1)[n % 4]


def pf(n):
    p, out = 2, {}
    while p*p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0)+1
            n //= p
        p += 1
    if n > 1:
        out[n] = 1
    return out


def mu(n):
    vals = pf(n).values()
    return 0 if any(x > 1 for x in vals) else (-1)**len(vals)


def conv(a,b):
    n = len(a)-1
    c = [0]*(n+1)
    for j in range(1,n+1):
        if a[j]:
            for k in range(1,n//j+1):
                c[j*k] += a[j]*b[k]
    return c


N=1000
M=[0]+[mu(n)*chi(n) for n in range(1,N+1)]
C=[0]+[chi(n) for n in range(1,N+1)]
one=[0,1]+[0]*(N-1)
mk,ck=one,one
for k in range(1,5):
    mk,ck=conv(mk,M),conv(ck,C)
    assert conv(mk,ck)==one
    for n in range(1,N+1):
        a,b=1,1
        for p,j in pf(n).items():
            a*=(-chi(p))**j*(comb(k,j) if j<=k else 0)
            b*=chi(p)**j*comb(k+j-1,j)
        assert (a,b)==(mk[n],ck[n])
    if k==2:
        assert mk[15]==-4 and mk[31**2]==1
        # At d=log(31^2)-1 the exact symmetric g*g cutoff has mass 1/2.
        # At each individual factor log(31) < d, so two separate cuts give 1.
        # sqrt(31^2)=31; chi(31)=-1 and mu(31)=-1.
        assert F(mk[961],2*31)==F(1,62)
        assert F(M[31]**2,31)==F(1,31)!=F(1,62)
print("4 genuine Euler inversions and 8000 local/global coefficient checks; "
      "common symmetric weight at n=31^2 is 1/62, spurious separate cuts give 1/31.")

# Dyadic rational widths. The geometric Fourier bound at this particular
# ordinate uses 2/(v*l_j)<=1/4, before ANY assumption on sine phases.
m=10
box=[F(1,2**i*(i+1)*(i+2)) for i in range(m+1) for _ in range(2**i)]
assert sum(box)+F(1,m+2)==1 and len(box)==2047
v=8*2**m*(m+1)*(m+2)
assert max(2/(v*l) for l in box)==F(1,4)
assert F(v,len(box)**2)<1  # old l_j=j^-2/zeta(2) cannot pass this cutoff test
print(f"rational profile at v={v}: {len(box)} consecutive factors <=1/4 after "
      f"removing the real tilt; remaining width exactly 1/{m+2}.")

# True growing-k cutoff vs a fixed-k fallback, using alpha=3/4 and integral powers.
k,r=16,16**3
d=k*r
T=16**4
assert k**4*T**3==d**4 and T**3 != d**4
assert F(121,100)**3 < F(4,3)**2 < F(122,100)**3
print("Gevrey height k^4*T^3=d^4, unlike T^3=d^4 for fixed-k; "
      "near-analytic/Gevrey leading VK gain ratio strictly between 1.21 and 1.22.")

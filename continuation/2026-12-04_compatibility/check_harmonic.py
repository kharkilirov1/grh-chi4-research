"""Exact polynomial and finite signed Euler witnesses; runs with stdlib only."""
from collections import Counter
from fractions import Fraction as F
from math import comb, prod


def pi_kappa(h):
    """Exact pi*kappa_h, from the odd cosine integral."""
    return (F(2**(2*h+1), comb(2*h+1, h))
            * prod(F(2*j, 2*j+1) for j in range(1, h+1)))


def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    return c


for h in range(80):
    assert pi_kappa(h+1)/pi_kappa(h) == 1-F(1, (2*h+3)**2)
    assert sum(comb(2*h+1, t) for t in range(2*h+2)) == 2**(2*h+1)

for n in range(4,65):
    D = n-2
    q = [i*(n-i) for i in range(1,n)]
    a = [sum(v*w for v,w in zip(q,q[j:])) for j in range(len(q))]
    assert a[0] == (n**5-n)//30
    assert 2*(a[0]-a[1]) == n*(n*n-1)//3
    weights = {j:2*a[abs(j)] for j in range(-D,D+1) if j%2}
    n0 = sum(weights.values())
    assert n0 == sum(q)**2-sum((-1)**i*c for i,c in enumerate(q))**2
    assert weights[-1]+weights[1] == 4*a[1]
    assert F(a[0],2*a[1]) == F(1,2)+F(5,2*(n*n-4))
    if n==17:
        bound, ratio=F(a[0],2*a[1]),F(n0,4*a[1])
        assert bound < pi_kappa(7)*F(7,22)  # pi<22/7: strict win at same D=15
        print(f"D=15: integer taper has k0={4*a[1]}, N0={n0}, "
              f"N0/k0={ratio}, proved kappa <= {bound}; "
              f"binomial kappa > {pi_kappa(7)*F(7,22)}.")

for l in range(2,52):
    q=mul([1]*l,[1]*l)
    aa=sum(v*v for v in q); ab=sum(u*v for u,v in zip(q,q[1:]))
    assert 3*aa==2*l**3+l and aa-ab==l
    assert 4*ab==8*(l**3-l)//3
    assert sum(q)**2-sum((-1)**i*v for i,v in enumerate(q))**2==l**4-l%2
    assert F(aa,2*ab)==F(1,2)+F(3,4*(l*l-1))

# At theta=2*pi/3 the six shifted factors with phases exp(+/-i theta)
# combine into (1+Z+Z^2)^3, while exp(+/-3i theta)=1.
p = [1,-2,1]
for _ in range(3):
    p=mul(p,[1,1,1])
assert p == [1,1,1,-2,-2,-2,1,1,1]
z=F(1,3)
def value(poly,z):
    return sum(c*z**j for j,c in enumerate(poly))
price=value([abs(c) for c in p],z)
assert value(p,z) < price
# Equality in the full triangle would force phase 1 by terms 0 and 1,
# contradicted by the degree-3 coefficient. Sign(a single coefficient)
# is not the legitimate arithmetic sign substitution Z -> -Z.
chi3=-1
flipped=[c*chi3**j for j,c in enumerate(p)]
assert value(flipped,-z) == value(p,z)
wrong=p.copy(); wrong[3]*=-1
assert value(wrong,z)!=value(p,z)
print(f"Mixed degrees at one prime: signed value {value(p,z)}, "
      f"absolute-coefficient price {price}; true flip recovered by Z -> -Z.")

# A finite physical witness for the distinction N vs k: jet reference
# for compact probabilities at positive real b. Oracle uses a point mass
# at log(2) (only for this support/weight check), with b=1.
weights=Counter({-3:1,-1:3,1:3,3:1})
k,N=weights[1]+weights[-1],sum(weights.values())
assert (k,N)==(6,8) and F(1,2)**k/F(1,2)**N==4
print("80 binomial recurrences; 61 integer families; support/weight control "
      "separates k=6 from N=8 and their reference amplitudes differ by factor 4.")

"""Exact finite checks. No zeta-zero approximation and no infinite norm certificate."""
from fractions import Fraction
from functools import lru_cache
from math import prod

@lru_cache(None)
def factors(n):
    d, f = 2, {}
    while d*d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = 1
    return f

def mu(n):
    f = factors(n)
    return 0 if max(f.values(), default=0) > 1 else (-1)**len(f)

def P(n):
    return prod(p**e for p, e in factors(n).items() if e >= 2)

def divisors(n):
    return [j for j in range(1, n+1) if n % j == 0]

def chi(n):
    return (0, 1, 0, -1)[n % 4]

# Bounded, intentionally nonmultiplicative function of repeated prime powers.
def mask(n):
    return {1: 1, 9: 2, 25: -3, 225: 5}.get(P(n), -1)

def check_masks():
    assert mask(9*25) != mask(9)*mask(25)
    support = pairs = 0
    for a in (1, 3, 5, 7, 15, 35, 105):
        h = {}
        for q in range(1, 300, 2):
            ds = divisors(q)
            h[q] = sum(mu(j)*mask(a*q//j) for j in ds)
            if any(e == 1 and a%p != 0 for p,e in factors(q).items()):
                assert h[q] == 0
                support += 1
            assert chi(q)*mask(a*q) == sum(
                h[j]*chi(j)*chi(q//j) for j in ds)
            pairs += 1
    # Different behaviour on n=1 and squarefree n=5 breaks singleton cancellation.
    assert sum(mu(j)*int(5//j == 1) for j in divisors(5)) == -1
    # Four independent scale cuts; local arithmetic convolution against its complement.
    trials = 0
    for D in (4, 11, 19, 37):
        for n in range(1, 200, 2):
            def u(a):
                return Fraction(min(max(a-D, 0), 7), 7)
            ds = divisors(n)
            left = mask(n)*sum(mu(a)*chi(a)*chi(n//a)*u(a) for a in ds)
            right = int(n == 1)*mask(1)-sum(
                mu(a)*chi(a)*(1-u(a))*chi(n//a)*mask(a*(n//a)) for a in ds)
            assert left == right
            trials += 1
    print(f"mask inversion={pairs}; forced singleton zeros={support}; full signed cuts={trials}")

# Weighted two-axis shifts are probed by formal coefficients before applying
# translations, so coincident numerical values cannot conceal a false factor.
# Use independent forward recurrence for division by a series with constant 1.
def poly_mul(a, b, N):
    c = {}
    for (k,j), u in a.items():
        for (l,i), v in b.items():
            if k+l <= N:
                key = (k+l,j+i)
                c[key] = c.get(key, 0) + u*v
    return {k:v for k,v in c.items() if v}

def divide(a,b,N):
    assert b[(0,0)] == 1
    c = {}
    for k in range(N+1):
        for j in range(k+1):
            v = a.get((k,j),0) - sum(w*c.get((k-h,j-i),0) for (h,i),w in b.items() if h)
            if v:
                c[k,j] = v
    return c

def check_shifts():
    N=15
    one={(0,0):1}
    Fnum={**one,(1,1):-1}
    Fden={**one,(1,0):-1}
    S={**one,(1,0):1,(1,1):-1}
    Qnum={**one,(2,1):-1}
    Qden={**one,(2,0):-1}
    F=divide(Fnum,Fden,N)
    Q=divide(Qnum,Qden,N)
    U=divide(F,poly_mul(S,Q,N),N)
    rolled=divide({(3,1):1,(3,2):-1},poly_mul(S,Qnum,N),N)
    assert U=={**one,**rolled}
    Ui=divide(one,U,N)
    Ui_delta=divide(poly_mul({(3,1):-1,(3,2):1},Fden,N),poly_mul(Fnum,Qden,N),N)
    assert Ui=={**one,**Ui_delta} and poly_mul(U,Ui,N)==one
    assert poly_mul(poly_mul(S,Q,N),U,N)==F
    V = {key:v for key,v in F.items() if key[0] >= 2}
    square_mask = divide({(2,0):1,(2,1):-1},Fnum,N)
    assert poly_mul(square_mask,F,N) == V
    # Changing the sign of the d-shift no longer selects exactly the p**2 outputs.
    assert poly_mul(divide({(2,0):1,(2,1):1},Fnum,N),F,N) != V
    # Clear x^-2 in the exact telescoping reconstruction at 4 preceding cuts.
    L=4
    lhs=poly_mul({(2,0):1,(2,L):-1},F,N)
    rhs=poly_mul({(0,j):1 for j in range(L)},poly_mul(Fnum,V,N),N)
    assert lhs==rhs
    # Wrong square correction and a seeded loss of the Mobius sign both leave quadratic mass.
    badQ=divide(one,Qden,N)
    assert divide(F,poly_mul(S,badQ,N),N).get((2,1))==-1
    unsigned=divide({**one,(1,1):1},Fden,N)
    unsignedS={**one,(1,0):1,(1,1):1}
    assert divide(unsigned,poly_mul(unsignedS,Q,N),N).get((2,1))==2
    # Geometric Q inverse has transversal displacement >= k*log p, termwise.
    for V in (Q,divide(Qden,Qnum,N)):
        assert all(k==0 or (k%2==0 and 0<=j<=k//2) for k,j in V)
    print(f"two-axis identities through degree {N}; signed cubic first term={U[3,1]},{U[3,2]}; null twins=-1,2")

if __name__=="__main__":
    check_masks()
    check_shifts()

"""Finite exact algebra and an Arb local contour model. Not a GRH proof."""
from fractions import Fraction as Q
from math import factorial, prod
from flint import arb, ctx, fmpq


def lagrange(N, nu, j):
    return prod((-nu-k)/(j-k) for k in range(N+1) if k != j)


def tests_newton():
    count = 0
    for n in range(2, 11):
        for h in (Q(1, 3), Q(2, 5), Q(5, 4)):
            nu = n+1/h
            weights = [lagrange(n, nu, j) for j in range(n+1)]
            for k in range(n+1):
                assert sum(w*(-h*(n+j))**k for j,w in enumerate(weights)) == 1
            for r in (Q(-4), Q(1, 2), Q(7, 8), Q(1), Q(4), Q(5)):
                direct = sum(w*r**j for j,w in enumerate(weights))
                newton = sum(prod(nu+i for i in range(k))*(1-r)**k/factorial(k)
                             for k in range(n+1))
                assert direct == newton
                if abs(r) >= 4:
                    assert abs(direct) >= abs(r)**n/2
                count += 1
    print(f"PASS: {count} exact Newton/Lagrange values and low moments.")


def factors(n):
    p, out = 2, []
    while p*p <= n:
        a = 0
        while n % p == 0:
            a += 1
            n //= p
        if a:
            out.append((p,a))
        p += 1
    if n != 1:
        out.append((n,1))
    return out


def tests_prefix():
    # Compare (L B_Y)'/B_Y with L' + L (log B_Y)' as formal log-prime vectors.
    tested = 0
    for y in (3, 7, 13):
        for n in range(1, 271, 2):
            fac = factors(n)
            chi = 1 if n % 4 == 1 else -1
            for p, e in fac:
                lhs = 0
                for d in range(1,n+1,2):
                    if n%d or any(q<=y for q,k in factors(d)):
                        continue
                    b=n//d
                    if any(q>y for q,k in factors(b)):
                        continue
                    lhs -= (1 if d%4==1 else -1)*(1 if b%4==1 else -1)*dict(factors(d)).get(p,0)
                rhs = -chi*e + sum(chi for k in range(1, e+1) if p<=y)
                assert lhs == rhs and (n>y or lhs == 0)
                tested += 1
    assert -2 + 1 != 0  # deleting p^2 from the logarithmic derivative fails
    print(f"PASS: {tested} exact coefficient components of the prefix gap.")


def toarb(q):
    q = Q(q)
    return arb(fmpq(q.numerator, q.denominator))


def test_jump():
    # Local model X=w, true function 1/w, e^(Dw) test, circle |w|=1.
    # Predict the signed jump near +1, not zero or -1, and huge absolute cost.
    ctx.prec = 1280
    n, h, D, kmax = 100, Q(1,64), 50, 420
    nu = n+1/h
    cuts = (Q(1),Q(1,4),Q(3,4))
    partial = {x:arb(0) for x in cuts}
    absolute = arb(0)
    powers = {}
    for x in cuts:
        vals = [arb(1)]
        endpoint = toarb(x**64)
        for k in range(1,kmax+2):
            vals.append(-D*endpoint*vals[-1]/k)
        powers[x] = vals
    for j in range(n+1):
        a = toarb((n+j)*h)
        prefactor = -toarb(lagrange(n,nu,j))*a.sin_pi()/arb.pi()
        for x,vals in powers.items():
            J = sum(vals[k]/(a+k+1) for k in range(kmax+1))
            J += arb(0, abs(vals[kmax+1]/(a+kmax+2)))
            term = prefactor*toarb(x**(n+j+64))*J
            partial[x] += term
            if x == 1:
                absolute += abs(term)
    signed = partial[Q(1)]
    assert abs(signed-1)<toarb(Q(1,10**24)) and absolute>10**20
    assert abs(-signed-1)>1 and abs(absolute-1)>1
    assert abs(partial[Q(1,4)])<toarb(Q(1,10**10))
    outer = abs(signed-partial[Q(3,4)])
    assert toarb(Q(6,10**7)) < outer < toarb(Q(7,10**7))
    print("PASS: certified local signed jump: |jump-1|<1e-24; sum of magnitudes >1e20.")
    print("PASS: x<=1/4 gives |jump|<1e-10; x>=3/4 gives 6e-7<|jump|<7e-7.")
    print("Null twins: reversed contour and replacing the sum by magnitudes rejected.")


if __name__ == "__main__":
    tests_newton()
    tests_prefix()
    test_jump()

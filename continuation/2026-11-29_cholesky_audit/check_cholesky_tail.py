"""Independent finite-period checks of Cholesky versus physical tails.

The expectation file was written before running this script.
No full Gram matrix is constructed; all numbers here are diagnostic mpmath.
"""
from pathlib import Path
import json
import math
import mpmath as mp

mp.mp.dps = 70

def mobius(n):
    a = n
    p = 2
    k = 0
    while p*p <= a:
        if a % p == 0:
            a //= p
            k += 1
            if a % p == 0:
                return 0
            while a % p == 0:
                a //= p
        p += 1
    if a > 1:
        k += 1
    return (-1)**k

def chi(n):
    return 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)

def s(n):
    return int(n % 4 in (1, 2))

def run(D):
    L = mp.log(D)
    coeff = {n: mp.mpf(mobius(n)*chi(n))*(1-mp.log(n)/L)
             for n in range(1, D)}
    coeff = {n:c for n,c in coeff.items() if c}
    P = 4*math.lcm(*coeff.keys())
    C = mp.fsum(coeff.values())/2
    A = mp.pi/4*mp.fsum(c/n for n,c in coeff.items())
    def F(m):
        return mp.fsum(c*s(m//n) for n,c in coeff.items())
    def q(a):
        return mp.fsum(c*chi(a//n) for n,c in coeff.items() if a % n == 0)
    def tails(R):
        vals = [F(R+j) for j in range(P)]
        weights = [(mp.digamma(mp.mpf(R+j+1)/P)-mp.digamma(mp.mpf(R+j)/P))/P
                   for j in range(P)]
        return mp.fsum(v*w for v,w in zip(vals,weights)), mp.fsum(v*v*w for v,w in zip(vals,weights))
    A_check, J = tails(1)
    R = math.ceil(D**1.5)-1
    mean_tail, physical_tail = tails(R)
    B = []
    b = A
    for r in range(1, R+2):
        B.append(b)
        b -= q(r)/r
    coefficient_tail = J - mp.fsum(b*b for b in B[:R])
    square_of_local_mean = R*mean_tail**2
    max_remainder_ratio = mp.mpf(0)
    for r in range(D+1, R+2):
        remainder = B[r-1]+(F(r-1)-C)/r
        max_remainder_ratio=max(max_remainder_ratio,abs(remainder)*r*r/(D*D))
    return dict(D=D, period=P, R=R,
        J=str(J), B1_squared=str(A*A), mean_coefficient=str(C),
        coefficient_tail=str(coefficient_tail), physical_tail=str(physical_tail),
        square_of_local_mean=str(square_of_local_mean),
        exact_identity_residual=str(coefficient_tail-(physical_tail-square_of_local_mean)),
        boundary_formula_residual=str(mean_tail-(B[R]+F(R)/R)),
        first_moment_residual=str(A_check-A),
        max_Lemma31_remainder_bound_ratio=str(max_remainder_ratio))

results=[run(D) for D in (2,4,6,10)]
path=Path(__file__).with_name('cholesky_tail_checks.json')
path.write_text(json.dumps(results,indent=2),encoding='utf-8')
for row in results:
    print({k:row[k] for k in ['D','period','R','coefficient_tail','physical_tail','square_of_local_mean','exact_identity_residual','max_Lemma31_remainder_bound_ratio']})

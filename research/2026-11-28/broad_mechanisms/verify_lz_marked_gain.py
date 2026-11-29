#!/usr/bin/env python3
"""Lewis--Zagier marked Schur gains: small diagnostic, not a GRH certificate.
Uses their exact finite cotangent formula, evaluated at 90 decimal digits.
The source criterion is known (Lewis--Zagier 2019); the block identity is ordinary
orthogonal projection / Schur complement algebra.
"""
from pathlib import Path
import json
import mpmath as mp
mp.mp.dps=90
out=Path(__file__).resolve().parent

def chi4(k):
    return 0 if k%2==0 else (1 if k%4==1 else -1)

def S_rat(p,q):
    r=p%(4*q)
    if r in (q,3*q): return mp.mpf("0.5")
    return mp.mpf(1 if q<r<3*q else 0)

def build_C(n):
    H=mp.matrix(n)
    for j in range(1,n+1):
        coeff=[(k,chi4(k)*mp.cot(mp.pi*k/(4*j))) for k in range(1,2*j,2)]
        for i in range(1,n+1):
            H[i-1,j-1]=mp.fsum(S_rat(k*i,j)*v for k,v in coeff)
    return H+H.T

def submat(A,I,J):
    return mp.matrix([[A[i,j] for j in J] for i in I])

def dot(x,y):
    return (x.T*y)[0]

def delta(C):
    n=C.rows
    b=mp.matrix(list(range(1,n+1)))
    return 1-mp.pi*dot(b,mp.lu_solve(C,b))/(4*n)

def fmt(x):
    return mp.nstr(x,55)

C=build_C(64)
# Independent comparison against the explicit C_4 from Proposition 2.
sq=mp.sqrt
C4=mp.matrix([
[1,2-sq(2),2-sq(3),2-2*sq(2-sq(2))],
[2-sq(2),2,sq(2),4-2*sq(2)],
[2-sq(3),sq(2),3,6-2*sq(2+sq(2))],
[2-2*sq(2-sq(2)),4-2*sq(2),6-2*sq(2+sq(2)),4]])
c4_err=mp.norm(submat(C,list(range(4)),list(range(4)))-C4)
assert c4_err<mp.mpf("1e-80")
rows=[]
for n in (1,2,4,8,16,32):
    Cn=submat(C,list(range(n)),list(range(n)))
    C2=submat(C,list(range(2*n)),list(range(2*n)))
    even=list(range(1,2*n,2)); odd=list(range(0,2*n,2))
    A=submat(C2,even,even); F=submat(C2,even,odd); D=submat(C2,odd,odd)
    # A = 2 C_n exactly; avoid numerical matrix inversion.
    AF=mp.matrix(n)
    for j in range(n):
        sol=mp.lu_solve(A,F[:,j])
        for i in range(n): AF[i,j]=sol[i]
    Schur=D-F.T*AF
    b_even=mp.matrix(list(range(2,2*n+1,2)))
    b_odd=mp.matrix(list(range(1,2*n,2)))
    eta=b_odd-F.T*mp.lu_solve(A,b_even)
    gain=mp.pi*dot(eta,mp.lu_solve(Schur,eta))/(8*n)
    dn=delta(Cn); d2=delta(C2)
    identity_error=abs((dn-d2)-gain)
    assert mp.norm(A-2*Cn)<mp.mpf("1e-78")
    assert identity_error<mp.mpf("1e-78")
    assert gain>0 and d2>0
    rows.append(dict(N=n,delta_N=fmt(dn),delta_2N=fmt(d2),
                     gain=fmt(gain),relative_gain=fmt(gain/dn),
                     schur_identity_error=fmt(identity_error),
                     eta_norm_squared=fmt(dot(eta,eta)),
                     trace_schur=fmt(mp.trace(Schur)) if hasattr(mp,"trace") else fmt(mp.fsum(Schur[i,i] for i in range(n)))))
# A rational/integer Gram countercontrol with an actual persistent omitted direction:
# v_j = e_0 + e_* + e_j, target e_0.
# C_N=I_N+2 J_N, b=ones, delta_N=(N+1)/(2N+1) -> 1/2.
controls=[]
for n in (1,2,4,8,16,32,64):
    controls.append(dict(N=n,det_gram=2*n+1,
                        delta_exact=f"{n+1}/{2*n+1}",
                        delta=fmt(mp.mpf(n+1)/(2*n+1))))
result=dict(precision_digits=mp.mp.dps,
            status="diagnostic_mp_not_interval",
            C4_independent_formula_error=fmt(c4_err),
            dyadic_data=rows,
            persistent_false_direction_control=controls,
            exact_Galois_control={
                "C2_off_diagonal":"2-sqrt(2)",
                "det_C2":"4*(sqrt(2)-1)",
                "conjugate_det":"-4*(sqrt(2)+1)",
                "implication":"algebraic integrality does not make C_N totally positive"
            })
(out/"lz_marked_gain_results.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result,indent=2))


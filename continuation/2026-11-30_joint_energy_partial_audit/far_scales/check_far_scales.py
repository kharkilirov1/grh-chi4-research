#!/usr/bin/env python3
"""Independent finite controls for second scale differences.

Exact log-vector identities use Fraction; transcendental full-period integrals
use mpmath at 80 digits and are explicitly diagnostic, not interval proofs.
No all-cutoff or bounded-subsequence proof is claimed by this program.
"""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import math
import mpmath as mp

ROOT=Path(__file__).resolve().parent
mp.mp.dps=80
TOL=mp.mpf('1e-65')
PAIRS=((1,1),(1,2),(1,3),(1,5),(1,8),(1,16),(1,32),
       (2,1),(2,2),(2,3),(2,8),(2,16),(3,1),(3,2),(3,3),
       (3,5),(3,16),(5,2),(5,5),(5,8),(5,16),(8,3),(8,8),
       (8,16),(11,3),(11,16))

def require(value,message):
    if not value: raise AssertionError(message)

@lru_cache(None)
def factors(n):
    ans={};p=2
    while p*p<=n:
        while n%p==0:
            ans[p]=ans.get(p,0)+1;n//=p
        p+=1
    if n>1:ans[n]=1
    return ans

def mu(n):
    fs=factors(n)
    return 0 if any(e>1 for e in fs.values()) else (-1)**len(fs)

def chi(n):return 0 if n%2==0 else (1 if n%4==1 else -1)

def add(x,y,scale=F(1)):
    z=dict(x)
    for p,v in y.items():z[p]=z.get(p,F())+scale*v
    return {p:v for p,v in z.items() if v}

def scale(x,c):return {p:c*v for p,v in x.items() if c*v}

def lv(x):
    x=F(x);z={p:F(e) for p,e in factors(x.numerator).items()}
    return add(z,{p:F(e) for p,e in factors(x.denominator).items()},F(-1))

def pcoef(D,n):
    if n>D or not mu(n)*chi(n):return {}
    return scale(lv(F(D,n)),F(mu(n)*chi(n),n))

def tau(D,n):
    if n<=D or n>4*D:return {}
    return lv(F(n,D) if n<=2*D else F(4*D,n))

@lru_cache(None)
def bcoefs(D):
    return {n:scale(tau(D,n),F(mu(n)*chi(n),n))
            for n in range(D+1,4*D+1) if mu(n)*chi(n) and tau(D,n)}

@lru_cache(None)
def logprime(p):return mp.log(p)

def mf(x):return mp.mpf(x.numerator)/x.denominator

def evaluate(x):return mp.fsum(mf(v)*logprime(p) for p,v in x.items())

def serial(x):return mp.nstr(x,76)

def frac(x):
    x=F(x);return [str(x.numerator),str(x.denominator)]

@lru_cache(None)
def events(D):
    es={}
    for n,b in bcoefs(D).items():
        for k in range(1,4*n,2):
            t=F(k,n)
            es[t]=add(es.get(t,{}),b,F(-2*chi(k)))
    return {t:x for t,x in es.items() if x}

@lru_cache(None)
def cot_kernel(t):return mp.cot(mp.pi*mf(t)/4)

@lru_cache(None)
def digamma_kernel(t):return mp.digamma(mf(t)/4)

@lru_cache(None)
def trigamma_kernel(t):return mp.polygamma(1,mf(t)/4)

def sumlv(values):
    answer={}
    for value in values:answer=add(answer,value)
    return answer

def pair_control(D,E):
    ed,ee=events(D),events(E)
    pts=[F(0),*sorted(set(ed)|set(ee)),F(4)]
    sd={};se={};bn0=evaluate(sumlv(bcoefs(E).values()))
    qd=evaluate(sumlv(scale(v,F(n)) for n,v in bcoefs(D).items()))
    cot=mp.mpf(0);dig=mp.mpf(0);cot_res=mp.mpf(0);dig_res=mp.mpf(0)
    moment=mp.mpf(0)
    oldd=mp.mpf(0);olde=mp.mpf(0)
    for i,t in enumerate(pts[:-1]):
        sd=add(sd,ed.get(t,{}));se=add(se,ee.get(t,{}))
        wd,we=evaluate(sd),evaluate(se)
        f=wd*we/4;fr=wd*(we+bn0)/4
        if 0<t<2:
            cot+=(f-oldd*olde/4)*cot_kernel(t)
            cot_res+=(fr-oldd*(olde+bn0)/4)*cot_kernel(t)
            moment+=(wd-oldd)*cot_kernel(t)
        b=pts[i+1]
        if t>0:
            ker=(digamma_kernel(b)-digamma_kernel(t))/4
            dig+=f*ker;dig_res+=fr*ker
        else:require(not sd and not se,'central interval not zero')
        oldd,olde=wd,we
    require(not sd and not se,'period did not return to zero')
    cot*=mp.pi/4;cot_res*=mp.pi/4;moment*=mp.pi/16
    scalar=mp.pi*qd*bn0/8
    cfar=mp.mpf(45)/128*(2+mp.pi**2/4)
    bound=cfar*mp.log(2)**2*D**2/E
    errors={'cot_vs_digamma':abs(cot-dig),
            'uncentered_cot_vs_digamma':abs(cot_res-dig_res),
            'scalar_split':abs(cot-scalar-cot_res),
            'scalar_moment':abs(moment+mp.pi*qd/8)}
    require(max(errors.values())<TOL,'periodic kernel identity mismatch')
    require(abs(cot-scalar)<=bound+TOL,'sharpened far bound failed')
    return {'D':D,'E':E,'event_points':len(pts)-2,'full_pair':serial(cot),
            'scalar_term':serial(scalar),'residual':serial(cot-scalar),
            'sharpened_bound':serial(bound),'ratio':serial(abs(cot-scalar)/bound),
            'errors':{k:serial(v) for k,v in errors.items()}}

def primitive_fraction(x):
    u=x-4*(x//4)
    if u<=1:return u
    if u<=3:return 2-u
    return u-4

def primitive_control(E):
    maximum=mp.mpf(0)
    for t in [F(0),*events(E),F(4)]:
        z={}
        for n,v in bcoefs(E).items():z=add(z,v,primitive_fraction(n*t)/n)
        maximum=max(maximum,abs(evaluate(z)))
    bound=3*mp.log(2)/(8*E)
    require(maximum<=bound+TOL,'primitive bound failed')
    return {'E':E,'supremum_at_breakpoints':serial(maximum),'bound':serial(bound)}

def variation_control(D):
    es=events(D);pts=[F(0),*sorted(es),F(4)]
    state={};jump=mp.mpf(0);continuous=mp.mpf(0)
    for i,t in enumerate(pts[:-1]):
        delta=es.get(t,{})
        if t>0:jump+=abs(evaluate(delta))*trigamma_kernel(t)/16
        state=add(state,delta)
        if t>0:
            continuous+=abs(evaluate(state))*(trigamma_kernel(t)-trigamma_kernel(pts[i+1]))/16
        else:require(not state,'initial variation interval not zero')
    weighted=mp.fsum(abs(evaluate(v))*n*n for n,v in bcoefs(D).items())
    bound=(2+mp.pi**2/4)*weighted
    coarse=(2+mp.pi**2/4)*mp.log(2)*15*D*D/4
    require(jump+continuous<=bound+TOL and bound<=coarse+TOL,'variation bound failed')
    return {'D':D,'jump_variation':serial(jump),'continuous_variation':serial(continuous),
            'actual_variation':serial(jump+continuous),'coefficient_bound':serial(bound),
            'odd_coarse_bound':serial(coarse)}

def main():
    counts={'second_difference_log_vectors':0,'reconstruction_log_vectors':0,
            'odd_linear_sum_bounds':0,'odd_reciprocal_square_bounds':0,
            'normalization_coefficients':0,'near_cut_counterexample':0}
    for D in range(1,41):
        for n in range(1,4*D+1):
            direct=add(add(pcoef(4*D,n),pcoef(2*D,n),F(-2)),pcoef(D,n))
            require(direct==bcoefs(D).get(n,{}),'second difference coefficient')
            counts['second_difference_log_vectors']+=1
    for D0 in (1,3):
        for N in range(8):
            DN=D0*2**N
            for k in range(1,DN+1):
                rhs=add(scale(pcoef(D0,k),F(1-N)),pcoef(2*D0,k),F(N))
                for n in range(N-1):rhs=add(rhs,bcoefs(D0*2**n).get(k,{}),F(N-1-n))
                require(rhs==pcoef(DN,k),'reconstruction coefficient')
                counts['reconstruction_log_vectors']+=1
    for D in range(1,1001):
        value=sum(n for n in range(D+1,4*D+1) if n%2)
        require(value==4*D*D-((D+1)//2)**2 and value<=F(15*D*D,4),'odd n sum')
        counts['odd_linear_sum_bounds']+=1
    for E in range(1,101):
        value=sum((F(1,n*n) for n in range(E+1,4*E+1) if n%2),F())
        require(value<=F(3,8*E),'odd reciprocal square bound')
        counts['odd_reciprocal_square_bounds']+=1
    for N in range(2,65):
        for n in range(N-1):
            require(0<=F(N-1-n,N+14)<=1,'normalization coefficient bound')
            counts['normalization_coefficients']+=1
    vectors=(F(1),F(-2),F(1));near=sum(v*v for v in vectors);far=F()
    for n in range(3):
        for m in range(n+1,3):
            if m>=2*(n+1)**2:far+=2*vectors[n]*vectors[m]
            else:near+=2*vectors[n]*vectors[m]
    require((near,far,sum(vectors)**2)==(F(-2),F(2),F(0)),'near sign counterexample')
    counts['near_cut_counterexample']+=1
    require(F(45,128)*(2+F(10,4))==F(405,256)<F(8,5),'rational constant improvement')
    pairs=[pair_control(D,E) for D,E in PAIRS]
    primitives=[primitive_control(E) for E in (1,2,3,4,5,8)]
    variations=[variation_control(D) for D in (1,2,3,4,5,8)]
    result={'status':'PASSED_FINITE_CONTROLS','script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'expectations_sha256':hashlib.sha256((ROOT/'EXPECTATIONS.md').read_bytes()).hexdigest(),
            'exact_counts':counts,'near_cut_certificate':{'weighted_vectors':[frac(x) for x in vectors],
             'K':2,'near':frac(near),'far':frac(far),'total':frac(sum(vectors)**2)},
            'rational_constant_ceiling':frac(F(405,256)),
            'pair_diagnostics':pairs,'primitive_diagnostics':primitives,'variation_diagnostics':variations,
            'mpmath_decimal_digits':80,'diagnostic_absolute_tolerance':'1e-65',
            'transcendental_diagnostics_are_interval_certificates':False,
            'all_D_analytical_theorems_machine_verified':False,'infinite_bounded_subsequence_proved':False,
            'new_lean_theorems_verified':False,'original_user_archive_verified':False,
            'original_user_proof_text_read':True,'original_user_archive_executed':False,
            'countermodel_preserves_original_coefficients':False,
            'scope':'Exact finite log-vector and rational controls; high-precision two-route full-period kernel diagnostics. All-D proofs are separately written in REPORT_RU.md.'}
    (ROOT/'far_scales_checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':result['status'],'exact_counts':counts,'pair_diagnostics':len(pairs),
                      'primitive_diagnostics':len(primitives),'variation_diagnostics':len(variations)}))

if __name__=='__main__':main()

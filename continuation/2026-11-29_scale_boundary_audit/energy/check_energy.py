#!/usr/bin/env python3
"""Independent finite controls for the scale-energy audit, not an all-D proof."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import hashlib, json, math
import mpmath as mp

ROOT = Path(__file__).resolve().parent
mp.mp.dps = 70

@lru_cache(None)
def fac(n):
    answer = {}; p = 2
    while p*p <= n:
        while n % p == 0:
            answer[p] = answer.get(p,0)+1; n //= p
        p += 1
    if n > 1: answer[n] = 1
    return answer

def mu(n):
    ff = fac(n)
    return 0 if any(e>1 for e in ff.values()) else (-1)**len(ff)

def chi(n):
    return 0 if n%2 == 0 else (1 if n%4 == 1 else -1)

def avec(n): return mu(n)*chi(n)

def logv(x):
    x = F(x); answer = {p:F(e) for p,e in fac(x.numerator).items()}
    for p,e in fac(x.denominator).items(): answer[p] = answer.get(p,F())-e
    return {p:v for p,v in answer.items() if v}

def linear(*terms):
    answer = {}
    for c,v in terms:
        for p,x in v.items(): answer[p] = answer.get(p,F())+c*x
    return {p:v for p,v in answer.items() if v}

def product(v,w):
    answer = {}
    for p,a in v.items():
        for q,b in w.items():
            key = tuple(sorted((p,q)))
            answer[key] = answer.get(key,F())+a*b
    return {k:v for k,v in answer.items() if v}

def poly_sum(*terms): return linear(*terms)

def value(p):
    return sum((mp.mpf(v.numerator)/v.denominator *
                (mp.log(k) if isinstance(k,int) else mp.fprod(mp.log(z) for z in k))
                for k,v in p.items()),mp.mpf('0'))

@lru_cache(None)
def coeffs(D):
    return [(n,linear((F(avec(n),n),logv(F(D,n)))))
            for n in range(1,D+1) if avec(n) and n<D]

def centered(D,t):
    return linear(*[(F(-2),v) for n,v in coeffs(D)
                    if math.floor(n*t)%4 in (1,2)])

def jumps(maxD,lo,hi):
    answer = {lo,hi}
    for n in range(1,maxD+1,2):
        if not mu(n): continue
        for k in range(1,math.floor(hi*n)+1,2):
            z=F(k,n)
            if lo<z<hi:answer.add(z)
    return sorted(answer)

def energy(D,lo,hi):
    answer={}
    points=jumps(D,lo,hi)
    for x,y in zip(points,points[1:]):
        v=centered(D,(x+y)/2)
        answer=poly_sum((1,answer),(F(1,4)*(1/x-1/y),product(v,v)))
    return answer

def mixed(D,lo,hi):
    answer={}
    points=jumps(2*D,lo,hi)
    for x,y in zip(points,points[1:]):
        t=(x+y)/2; old=centered(D,t)
        delta=linear((1,centered(2*D,t)),(-1,old))
        w=1/x-1/y
        answer=poly_sum((1,answer),(w/2,product(old,delta)),
                        (w/4,product(delta,delta)))
    return answer

def new_band_integral(D):
    answer={}
    for u in range(D,2*D):
        w=linear(*[(1,v) for n,v in coeffs(2*D) if n>u])
        answer=poly_sum((1,answer),(1,product(w,w)))
    return answer

def new_band_double(D,R=None,high=False):
    answer={}; cc=[(n,v) for n,v in coeffs(2*D) if n>D]
    for i,(n,v) in enumerate(cc):
        for m,w in cc[i:]:
            ht=m//math.gcd(n,m)
            if R is not None:
                use=(n<m and ht>R) if high else (n==m or ht<=R)
                if not use:continue
            factor=F((1 if n==m else 2)*(min(n,m)-D))
            answer=poly_sum((1,answer),(factor,product(v,w)))
    return answer

def exact_constants():
    results={}
    results['log2_below_7_over_10']=sum((F(7,10)**j/math.factorial(j) for j in range(5)),F())>2
    results['sqrt11_below_10_over_3']=F(10,3)**2>11
    results['sqrt2_minus_1_below_29_over_70']=F(99,70)**2>2
    results['sqrt2_above_7_over_5']=F(7,5)**2<2
    results['increment_average_below_8']=F(949,336)**2<8
    results['exp10_above_20000']=sum((F(10**j,math.factorial(j)) for j in range(15)),F())>20000
    results['squarefree_density_above_one_third']=F(13,36)-F(1,160)-F(1,20000)>F(1,3)
    results['square_root_count_cutoff']=20000>3*80**2
    results['positive_frequency_constant']=F(4,9*28*3)==F(1,189)
    results['error_rate_remainder_below_two_thirds']=F(7,6)*F(7,10)**2+F(7,80)<F(2,3)
    results['delta_endpoint']=F(12,5)/10000<F(1,4096)
    results['log10_below_12_over_5']=sum((F(12,5)**j/math.factorial(j) for j in range(7)),F())>10
    assert all(results.values())
    return results

def squarefree_counts():
    Ds=[22027,100000]; limit=3*max(Ds)
    sf=bytearray(b'\x01')*(limit+1)
    # Removing every square j², rather than only prime squares, is exact for squarefreeness.
    for j in range(2,math.isqrt(limit)+1):
        s=j*j
        for n in range(s,limit+1,s):sf[n]=0
    answer=[]
    for D in Ds:
        n=sum(sf[k] for k in range(2*D+1,3*D,2))
        assert 3*n>D
        answer.append({'D':D,'odd_squarefree_count':n,'three_times_count_exceeds_D':True})
    return answer

def main():
    result={'status':'RUNNING','precision_dps':mp.mp.dps,'numeric_tolerance':'1e-55',
      'exact_arithmetic':'Fraction coefficients of log-prime monomials, degree two',
      'all_D_analytical_theorems_machine_verified':False,
      'infinite_bounded_subsequence_proved':False,'phase_zero_increment_bound_proved':False,
      'original_user_archive_verified':False,'new_lean_theorems_verified':False,
      'high_precision_diagnostics_are_interval_certificates':False}
    result['rational_constants']=exact_constants()
    nchecks=0
    for D in range(2,33):
        assert new_band_integral(D)==new_band_double(D)
        nchecks+=1
    result['exact_new_band_two_route_cases']=nchecks
    balance=0
    for D in [4,5,6,8,10,12,16,20,30]:
        for oldb,newb in [(F(1,2),F(1,3)),(F(1,3),F(1,4)),(F(1,4),F(1,5))]:
            if newb<=F(1,D):continue
            lhs=energy(2*D,F(1,2*D),newb)
            rhs=poly_sum((1,energy(D,F(1,D),oldb)),
                (-1,energy(D,newb,oldb)),(1,new_band_integral(D)),
                (1,mixed(D,F(1,D),newb)))
            assert lhs==rhs
            balance+=1
    result['exact_phase_zero_balance_cases']=balance
    h=mp.log(2); diagnostics=[]
    for D in [2,3,4,8,16,31,64,100]:
        full=new_band_double(D)
        for R in [1,2,3,5,10,20,50]:
            low=new_band_double(D,R)
            high=new_band_double(D,R,True)
            assert poly_sum((1,low),(1,high))==full
            actual=abs(value(low)); bound=h**3+h**2*R/4
            assert actual<=bound+mp.mpf('1e-55')
            diagnostics.append({'D':D,'R':R,'abs_low_height':mp.nstr(actual,55),
                                'improved_bound':mp.nstr(bound,55)})
    result['low_height_cases']=diagnostics
    counts=0
    for v in range(1,2002,2):
        n=sum(1 for u in range(1,v,2) if 2*u>v)
        assert n==(v-1)//4 and 4*n<=v
        counts+=1
    result['exact_odd_reduced_count_cases']=counts
    acc=[]
    for D0 in [22027,65536]:
        T0=mp.log(D0)
        for N in [1,2,4,8,16,64,256]:
            t=T0+N*h
            Ls=[T0+(n+1)*h for n in range(N)]
            flat=sum(h**3+h**2*mp.floor(L)/4 for L in Ls)/t**2
            flat_bound=h/8+9*h**2/(8*t)
            fade=sum(h**3+h**2*mp.floor(L/mp.log(L))/4 for L in Ls)/t**2
            fade_bound=h/(4*mp.log(t))+mp.mpf(2)/(3*t)
            assert flat<=flat_bound and fade<fade_bound
            acc.append({'D0':D0,'N':N,'linear_cutoff_budget':mp.nstr(flat,55),
                        'linear_cutoff_bound':mp.nstr(flat_bound,55),
                        'vanishing_cutoff_budget':mp.nstr(fade,55),
                        'explicit_vanishing_bound':mp.nstr(fade_bound,55)})
    result['accumulation_checks']=acc
    result['squarefree_counts']=squarefree_counts()
    result['scope']='Exact finite identities; rational constant checks; finite high-precision budget diagnostics. Analytical all-D proofs are in REPORT_RU.md.'
    result['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result['expectations_sha256']=hashlib.sha256((ROOT/'EXPECTATIONS.md').read_bytes()).hexdigest()
    result['status']='PASSED_FINITE_CONTROLS'
    (ROOT/'energy_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k.endswith('_cases') and isinstance(v,int)}))
    print(result['status'])

if __name__=='__main__':main()

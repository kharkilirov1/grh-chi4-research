#!/usr/bin/env python3
"""Independent finite audit of the scale/frequency formulas; no infinite target proof."""
from __future__ import annotations
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parent
BITS=192
SCALE=1<<BITS

@lru_cache(None)
def fac(n):
    out={};p=2
    while p*p<=n:
        while n%p==0:out[p]=out.get(p,0)+1;n//=p
        p+=1
    if n>1:out[n]=1
    return out

def mu(n):
    fs=fac(n)
    return 0 if any(e>1 for e in fs.values()) else (-1)**len(fs)

def chi(n):return 0 if n%2==0 else (1 if n%4==1 else -1)
def radical(n):return math.prod(fac(n))
def divs(n):return [d for d in range(1,n+1) if n%d==0]
def lv(x):
    x=F(x);out={p:F(e) for p,e in fac(x.numerator).items()}
    for p,e in fac(x.denominator).items():out[p]=out.get(p,F())-e
    return {p:c for p,c in out.items() if c}
def lin(*terms):
    out={}
    for scale,v in terms:
        for p,c in v.items():out[p]=out.get(p,F())+scale*c
    return {p:c for p,c in out.items() if c}
def MangoldtVec(k):
    fs=fac(k)
    return {next(iter(fs)):F(1)} if len(fs)==1 else {}
def B(D,k):
    return lin(*[(F(mu(n)),lv(F(D,n))) for n in divs(k) if n<=D and mu(n)])
def wave(x):return 1-2*int(math.floor(x)%4 in (1,2))
def gram(m,n):return F(chi(m*n)*math.gcd(m,n)**2,m*n)

def direct_gram(m,n):
    points=sorted({F(j,m) for j in range(4*m+1)}|{F(j,n) for j in range(4*n+1)})
    return sum((b-a)*wave(m*(a+b)/2)*wave(n*(a+b)/2)/4 for a,b in zip(points,points[1:]))

def ceildiv(n,d):return -((-n)//d)
class IV:
    def __init__(self,lo,hi=None):
        self.lo=int(lo);self.hi=int(lo if hi is None else hi)
        assert self.lo<=self.hi
    @classmethod
    def rational(cls,x):
        x=F(x);return cls((x.numerator*SCALE)//x.denominator,ceildiv(x.numerator*SCALE,x.denominator))
    def __add__(self,o):
        if not isinstance(o,IV):o=IV.rational(o)
        return IV(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self):return IV(-self.hi,-self.lo)
    def __sub__(self,o):return self+-o if isinstance(o,IV) else self+(-F(o))
    def __rsub__(self,o):return IV.rational(o)+-self
    def __mul__(self,o):
        if not isinstance(o,IV):o=IV.rational(o)
        vals=[self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi]
        return IV(min(vals)//SCALE,ceildiv(max(vals),SCALE))
    __rmul__=__mul__
    def reciprocal(self):
        assert self.lo>0
        return IV(SCALE*SCALE//self.hi,ceildiv(SCALE*SCALE,self.lo))
    def __truediv__(self,o):
        if not isinstance(o,IV):o=IV.rational(o)
        return self*o.reciprocal()
    def square(self):
        lo=0 if self.lo<=0<=self.hi else min(self.lo*self.lo,self.hi*self.hi)
        hi=max(self.lo*self.lo,self.hi*self.hi)
        return IV(lo//SCALE,ceildiv(hi,SCALE))
    def record(self):return {'lo_integer':str(self.lo),'hi_integer':str(self.hi),'binary_denominator_exponent':BITS}

def log_series(x):
    x=F(x);assert F(1)<=x<=2
    z=(x-1)/(x+1);count=70
    low=2*sum((z**(2*j+1)/F(2*j+1) for j in range(count)),F())
    tail=2*z**(2*count+1)/((2*count+1)*(1-z*z))
    return IV((low.numerator*SCALE)//low.denominator,ceildiv((low+tail).numerator*SCALE,(low+tail).denominator))

LOG2=log_series(F(2))
@lru_cache(None)
def logint(n):
    power=n.bit_length()-1
    return power*LOG2+log_series(F(n,1<<power))
def logratio(x):
    x=F(x);return logint(x.numerator)-logint(x.denominator)

def atan_enclosure(inv):
    count=50;x=F(1,inv)
    partial=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(count)),F())
    rem=x**(2*count+1)/F(2*count+1)
    return IV.rational(partial)+IV(0,ceildiv(rem.numerator*SCALE,rem.denominator))

PI=16*atan_enclosure(5)-4*atan_enclosure(239)
A0_NORM=IV.rational(8)/PI.square()

def sqrt_rational(x):
    x=F(x);low=math.isqrt(x.numerator*SCALE*SCALE//x.denominator)
    assert low*low*x.denominator<=x.numerator*SCALE*SCALE<(low+1)**2*x.denominator
    return IV(low,low+1)

def arithmetic_tests():
    counts={k:0 for k in ['omitted_divisor','radical_invariance','odd_first_window','dyadic_overlap','one_scale_3n','scale_low_frequencies','integrated_coefficients','direct_periodic_gram']}
    for D in range(2,49):
        for k in range(2,241):
            expected=lin((1,MangoldtVec(k)),*[(mu(n),lv(F(n,D))) for n in divs(k) if n>D and mu(n)])
            assert B(D,k)==expected;(counts.__setitem__('omitted_divisor',counts['omitted_divisor']+1))
            assert B(D,k)==B(D,radical(k));counts['radical_invariance']+=1
        for k in range(D+1,3*D):
            if k%2:
                assert B(D,k)==lin((1,MangoldtVec(k)),(mu(k),lv(F(k,D))));counts['odd_first_window']+=1
                if k>2*D:
                    assert lin((1,B(D,k)),(-1,B(2*D,k)))==lin((mu(k),lv(2)));counts['dyadic_overlap']+=1
        for E in [D+1,2*D,3*D]:
            for k in range(1,D+1):
                expected=lv(F(E,D)) if k==1 else {}
                assert lin((1,B(E,k)),(-1,B(D,k)))==expected;counts['scale_low_frequencies']+=1
            for k in [1,2,D,D+1,2*D+1,3*D+2]:
                expected=lin(*[(mu(n),lv(F(E,max(D,n)))) for n in divs(k) if n<=E and mu(n)])
                assert lin((1,B(E,k)),(-1,B(D,k)))==expected;counts['integrated_coefficients']+=1
        if D>3:
            for n in range(D//3+1,D):
                if math.gcd(n,6)==1:
                    assert lin((chi(3*n),B(D,3*n)))==lin((mu(n)*chi(n),lv(F(3*n,D))));counts['one_scale_3n']+=1
    for m in range(1,22,2):
        for n in range(1,22,2):
            assert direct_gram(m,n)==gram(m,n);counts['direct_periodic_gram']+=1
    return counts

def period_intervals():
    rows=[]
    for X in [F(1),F(2),F(5,2),F(3),F(5),F(10),F(20),F(40),F(80),F(160)]:
        ns=[n for n in range(1,math.floor(X)+1,2) if mu(n)]
        exact=sum((F(mu(m)*chi(m)*mu(n)*chi(n),m*n)*gram(m,n) for m in ns for n in ns),F())
        norm=IV.rational(exact)-A0_NORM;bound=IV.rational(11/X)
        assert norm.lo>=0 and norm.hi<bound.lo
        rows.append({'X':str(X),'rational_H_norm_squared':str(exact),'error_norm':norm.record(),'bound':bound.record()})
    return rows

def scale_intervals():
    rows=[]
    for D in [2,3,5,10,20,40,80]:
        for E in [D+1,2*D,3*D]:
            ns=[n for n in range(1,E+1,2) if mu(n)]
            coeff={n:F(mu(n)*chi(n),n)*logratio(F(E,max(D,n))) for n in ns}
            total=IV.rational(0)
            for i,m in enumerate(ns):
                total=total+gram(m,m)*coeff[m].square()
                for n in ns[i+1:]:total=total+2*gram(m,n)*coeff[m]*coeff[n]
            h=logratio(F(E,D));norm=total-h.square()*A0_NORM
            bound=F(44,D)*(1-sqrt_rational(F(D,E))).square()
            assert norm.lo>=0 and norm.hi<bound.lo
            rows.append({'D':D,'E':E,'norm':norm.record(),'bound':bound.record()})
    return rows

def smooth_pairing():
    import mpmath as mp
    mp.mp.dps=80
    rows=[]
    def bump(x):
        z=2*(x-2)
        return mp.exp(-1/(1-z*z)) if abs(z)<1 else mp.mpf(0)
    for D in [5,10,20]:
        T=mp.log(D);pairing=mp.mpf(0)
        for k in range(1,3*D):
            weight=bump(mp.mpf(k)/D)
            if not weight:continue
            frequency=mp.pi*k/2
            integral=mp.mpf(0)
            for n in range(1,D+1,2):
                if not mu(n):continue
                coeff=mu(n)*chi(n)*mp.log(mp.mpf(D)/n)/(n*T)
                direct=mp.fsum(wave(F(2*j+1,2))*(mp.sin(frequency*mp.mpf(j+1)/n)-mp.sin(frequency*mp.mpf(j)/n))/frequency for j in range(2*n))
                integral+=coeff*direct
            pairing+=k*weight*integral
        lhs=mp.fsum(chi(k)*mp.fsum(c*mp.log(p) for p,c in B(D,k).items())*bump(mp.mpf(k)/D) for k in range(1,3*D))
        rhs=mp.pi*T*pairing/4
        residual=abs(lhs-rhs)
        assert residual<mp.mpf('1e-65')
        rows.append({'D':D,'left':mp.nstr(lhs,70),'right':mp.nstr(rhs,70),'absolute_residual':mp.nstr(residual,8)})
    return rows

def digest(name):return hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
def main():
    root_half=sqrt_rational(F(1,2))
    packet_constant=(1-root_half).square()/8
    assert root_half.hi<IV.rational(F(3,4)).lo
    assert packet_constant.lo>IV.rational(F(1,128)).hi
    assert 2*16**2<23**2
    report={'status':'PASSED_FINITE_CONTROLS','original_user_archive_verified':False,
      'all_D_analytical_theorems_machine_verified':False,'infinite_bounded_subsequence_proved':False,
      'new_lean_theorems_verified':False,'fixed_point_bits':BITS,
      'exact_counts':arithmetic_tests(),'H_periodic_interval_checks':period_intervals(),
      'scale_remainder_interval_checks':scale_intervals(),'smooth_pairing_diagnostics':smooth_pairing(),
      'smooth_pairing_diagnostics_are_interval_certificates':False,
      'generic_packet_constant_certificate':{'sqrt_half':root_half.record(),'energy_coefficient':packet_constant.record(),'strict_lower_bound':'1/128','original_arithmetic_counterexample':False},
      'zero_at_origin_packet_constant_certificate':{'sqrt_two_upper':'23/16','integer_comparison':[512,529],'sine_pi_over_8_lower':'3/8','energy_coefficient_lower':'9/512','original_arithmetic_counterexample':False},
      'script_sha256':digest('check_frequency.py'),'expectations_sha256':digest('EXPECTATIONS.md')}
    (ROOT/'frequency_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':report['status'],'exact_counts':report['exact_counts'],
        'H_intervals':len(report['H_periodic_interval_checks']),
        'scale_intervals':len(report['scale_remainder_interval_checks']),
        'pairing_diagnostics':len(report['smooth_pairing_diagnostics'])}))
if __name__=='__main__':main()

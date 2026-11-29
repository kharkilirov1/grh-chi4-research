#!/usr/bin/env python3
import sys
sys.dont_write_bytecode=True
import json,time,hashlib
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import mpmath as mp
import numpy as np
import direct_reference as reference
import fft_gram_solver as core
HERE=Path(__file__).resolve().parent

@lru_cache(None)
def psi(q):return mp.digamma(mp.mpf(q.numerator)/q.denominator)
def periodic_interval_h(N,j):
    T=4*N
    points={Fraction(0),Fraction(T)}
    points.update(Fraction(N*m,j) for m in range(1,4*j,2))
    points.update(Fraction(r) for r in range(1,T) if reference.chi12(r))
    points=sorted(points);terms=[]
    for a,b in zip(points,points[1:]):
        mid=(a+b)/2
        scaled=mid*j/N
        s4=int((scaled.numerator//scaled.denominator)%4 in (1,2))
        s12=reference.S12[(mid.numerator//mid.denominator)%12]
        if s4*s12:terms.append(s4*s12*(psi(b/T)-psi(a/T))/T)
    return mp.fsum(terms)
def solve(L,b):
    n=L.rows;y=mp.matrix(n,1);x=mp.matrix(n,1)
    for i in range(n):y[i]=(b[i]-mp.fsum(L[i,j]*y[j] for j in range(i)))/L[i,i]
    for i in reversed(range(n)):x[i]=(y[i]-mp.fsum(L[j,i]*x[j] for j in range(i+1,n)))/L[i,i]
    return x
def text(x,dps):return mp.nstr(x,dps)

def main():
    results=[];coefficients={}
    for dps in [80,120]:
        mp.mp.dps=dps;psi.cache_clear();reference.psi_mp.cache_clear()
        for N in [3,9,27,24,48]:
            started=time.monotonic();A=reference.gram_mp(N);L=mp.cholesky(A)
            b=mp.matrix([mp.pi*j/(4*N) for j in range(1,N+1)])
            h=mp.matrix([periodic_interval_h(N,j) for j in range(1,N+1)])
            xb=solve(L,b);xh=solve(L,h);delta=1-(b.T*xb)[0]
            twins=[]
            for label,lam in [('exact_9_10',mp.mpf(9)/10),('exact_1_3',mp.mpf(1)/3),
                ('binary64_0_9',mp.mpf(float(.9).as_integer_ratio()[0])/float(.9).as_integer_ratio()[1]),
                ('binary64_1_3',mp.mpf(float(1/3).as_integer_ratio()[0])/float(1/3).as_integer_ratio()[1])]:
                scaled=lam*b;xs=solve(L,scaled);direct=1-(scaled.T*xs)[0];formula=1-lam*lam*(1-delta)
                twins.append({'label':label,'lambda':text(lam,dps),'direct':text(direct,dps),
                    'formula':text(formula,dps),'difference':text(direct-formula,dps),
                    'identical_working_value':direct==formula,
                    'identical_full_precision_print':text(direct,dps)==text(formula,dps),
                    'max_coefficient_scaling_difference':text(max(abs(xs[i]-lam*xb[i]) for i in range(N)),dps)})
            row={'status':'вычислено; multiprecision diagnostic, not interval','grh_proved':False,
                'N':N,'dps':dps,'delta':text(delta,dps),'epsilon':text(mp.pi/(2*mp.sqrt(3))-(h.T*xh)[0],dps),
                'eta':text(mp.log(2+mp.sqrt(3))/mp.sqrt(3)-(b.T*xh)[0],dps),'twins':twins}
            if N in [3,9,27]:
                Af,_=core.build_gram(N,workers=1,progress=False);hf=core.cross_vector(N,1)
                row['max_FFT_Gram_difference_from_mp']=text(max(abs(mp.mpf(float(Af[i,j]))-A[i,j]) for i in range(N) for j in range(N)),dps)
                row['max_jump_h_difference_from_interval_mp']=text(max(abs(mp.mpf(str(hf[i]))-h[i]) for i in range(N)),dps)
            if N in [24,48]:coefficients[(dps,N)]=xh
            row['elapsed_seconds']=time.monotonic()-started;results.append(row)
            (HERE/'high_precision_results.json').write_text(json.dumps({'status':'вычислено; diagnostic','grh_proved':False,'rows':results},indent=2)+'\n')
            print(json.dumps({'N':N,'dps':dps,'seconds':row['elapsed_seconds']}),flush=True)
    mp.mp.dps=120
    increments={}
    for dps in [80,120]:
        a,b=coefficients[(dps,24)],coefficients[(dps,48)]
        c=[b[i]-(a[(i-1)//2] if i%2 else 0) for i in range(48)]
        increments[dps]=c
    saved=json.loads((HERE/'coefficients/increment_k03.json').read_text())
    differences=[abs(mp.mpf(v)-ref) for v,ref in zip(saved['coefficients'],increments[120])]
    check={'status':'вычислено; diagnostic','grh_proved':False,'k':3,'N_coarse':24,'N_fine':48,
        'max_round2_longdouble_coefficient_difference_from_120dps':text(max(differences),120),
        'max_80dps_vs_120dps_coefficient_difference':text(max(abs(a-b) for a,b in zip(increments[80],increments[120])),120),
        'coefficients_120dps':[text(x,120) for x in increments[120]],
        'source_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),HERE/'direct_reference.py']}}
    (HERE/'high_precision_coefficient_control.json').write_text(json.dumps(check,indent=2)+'\n')
if __name__=='__main__':main()

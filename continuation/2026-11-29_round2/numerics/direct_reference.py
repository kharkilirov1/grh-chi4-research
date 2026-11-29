#!/usr/bin/env python3
"""Complete L2(0,1) Gram integrals, never a truncated-x approximation.

Numerics are diagnostics, not intervals and not an asymptotic GRH result.
The finite digamma identity and cotangent identity are documented in REPORT.md.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import time
import mpmath as mp
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import digamma

HERE = Path(__file__).resolve().parent
S12 = (0,1,1,1,1,0,0,-1,-1,-1,-1,0)

def chi4(j):
    return 0 if j % 2 == 0 else (1 if j % 4 == 1 else -1)

def chi12(j):
    return 1 if j % 12 in (1,11) else (-1 if j % 12 in (5,7) else 0)

def twice_s4(num, den):
    r = num % (4*den)
    if r == den or r == 3*den:
        return 1
    return 2 if den < r < 3*den else 0

def twice_s12(num, den):
    q, r = divmod(num, den)
    return 2*S12[q % 12] - (chi12(q) if r == 0 else 0)

def gram_double(n):
    """Lewis--Zagier cotangent matrix with exact modular phase decisions."""
    upper = np.empty((n,n))
    indices = np.arange(1,n+1, dtype=np.int64)[:,None]
    for j in range(1,n+1):
        odds = np.arange(1,2*j,2,dtype=np.int64)
        remainders = indices*odds[None,:] % (4*j)
        values = ((remainders > j)&(remainders < 3*j)).astype(float)
        values[(remainders == j)|(remainders == 3*j)] = 0.5
        co = np.where(odds % 4 == 1,1,-1)/np.tan(np.pi*odds/(4*j))
        upper[:,j-1] = values@co
    return (upper+upper.T)*(np.pi/(4*n))

def cross_double(n):
    """Jump formula; both simultaneous jumps use midpoint values."""
    T = 4*n
    js = [j for j in range(1,T) if chi12(j)]
    psi12 = digamma(np.array(js,dtype=float)/T)
    ans = np.empty(n)
    for k in range(1,n+1):
        ms = list(range(1,4*k,2))
        weights4 = np.array([chi4(m)*twice_s12(n*m,k)/2 for m in ms])
        weights12 = np.array([chi12(j)*twice_s4(k*j,n)/2 for j in js])
        assert abs(float(weights4.sum()+weights12.sum())) == 0
        ans[k-1] = -(np.dot(weights4,digamma(np.array(ms,dtype=float)/(4*k)))
                      +np.dot(weights12,psi12))/T
    return ans

def period_constants_double():
    # Independent intervals, not the jump formula used by cross_double.
    js=np.arange(1,13,dtype=np.float64)
    weights=(digamma((js+1)/12)-digamma(js/12))/12
    values=np.array([S12[int(j)%12] for j in js])
    mean=float(values@weights)
    norm=float((values*values)@weights)
    return dict(mean_interval=mean,mean_closed=np.log(2+np.sqrt(3))/np.sqrt(3),
                norm2_interval=norm,norm2_closed=np.pi/(2*np.sqrt(3)))

def double_row(n):
    started=time.monotonic()
    A=gram_double(n)
    b=np.pi*np.arange(1,n+1)/(4*n)
    h=cross_double(n)
    right=np.column_stack([b,h])
    fact=cho_factor(A)
    solutions=cho_solve(fact,right)
    delta=1-float(b@solutions[:,0])
    epsilon=np.pi/(2*np.sqrt(3))-float(h@solutions[:,1])
    eta=np.log(2+np.sqrt(3))/np.sqrt(3)-float(b@solutions[:,1])
    error=float(np.max(np.abs(A@solutions-right)))
    eigenvalues=np.linalg.eigvalsh(A)
    return dict(N=n,delta=float(delta),epsilon=float(epsilon),eta=float(eta),
                residual_correlation=float(eta/np.sqrt(delta*epsilon)),
                min_gram_eigenvalue=float(eigenvalues[0]),condition2=float(eigenvalues[-1]/eigenvalues[0]),
                max_linear_system_residual=error,
                gram_diagonal_error=float(np.max(np.abs(np.diag(A)-b))),
                elapsed_seconds=time.monotonic()-started)

@lru_cache(None)
def psi_mp(q):
    return mp.digamma(mp.mpf(q.numerator)/q.denominator)

def gram_mp(n):
    part=mp.matrix(n)
    for j in range(1,n+1):
        co=[chi4(m)*mp.cot(mp.pi*m/(4*j))/2 for m in range(1,2*j,2)]
        for k in range(1,n+1):
            part[k-1,j-1]=mp.fsum(twice_s4(m*k,j)*c for m,c in zip(range(1,2*j,2),co))
    return (part+part.T)*(mp.pi/(4*n))

def cross_mp(n):
    T=4*n
    js=[j for j in range(1,T) if chi12(j)]
    psi12=[psi_mp(Fraction(j,T)) for j in js]
    ans=mp.matrix(n,1)
    for k in range(1,n+1):
        gpart=mp.fsum(chi4(m)*twice_s12(n*m,k)*psi_mp(Fraction(m,4*k))
                     for m in range(1,4*k,2))
        hpart=mp.fsum(chi12(j)*twice_s4(k*j,n)*p for j,p in zip(js,psi12))
        ans[k-1]=-(gpart+hpart)/(2*T)
    return ans

def mp_row(n,dps):
    started=time.monotonic()
    mp.mp.dps=dps
    psi_mp.cache_clear()
    A=gram_mp(n)
    b=mp.matrix([mp.pi*k/(4*n) for k in range(1,n+1)])
    h=cross_mp(n)
    solb=mp.cholesky_solve(A,b)
    solh=mp.cholesky_solve(A,h)
    delta=1-(b.T*solb)[0]
    epsilon=mp.pi/(2*mp.sqrt(3))-(h.T*solh)[0]
    eta=mp.log(2+mp.sqrt(3))/mp.sqrt(3)-(b.T*solh)[0]
    assert min(delta,epsilon,delta*epsilon-eta*eta)>0
    return dict(N=n,dps=dps,delta=mp.nstr(delta,dps-10),epsilon=mp.nstr(epsilon,dps-10),
                eta=mp.nstr(eta,dps-10),elapsed_seconds=time.monotonic()-started)

def increments(rows):
    result=[]
    for k,(a,b) in enumerate(zip(rows,rows[1:])):
        assert b['N']==2*a['N']
        ddelta=a['delta']-b['delta']
        depsilon=a['epsilon']-b['epsilon']
        deta=a['eta']-b['eta']
        alpha=ddelta/a['delta']
        zeta=deta*deta/(ddelta*depsilon)
        gamma=deta*deta/(a['delta']*depsilon)
        assert ddelta>0 and depsilon>0 and 0<=zeta<=1
        result.append(dict(k=k,N=a['N'],next_N=b['N'],delta_drop=ddelta,epsilon_drop=depsilon,
                           eta_drop=deta,alpha=alpha,zeta=zeta,gamma=gamma,
                           kplus1_gamma=(k+1)*gamma,absolute_gain=a['delta']*gamma))
    for k,r in enumerate(result):
        r['partial_sum_gamma']=sum(q['gamma'] for q in result[:k+1])
        r['partial_sum_alpha']=sum(q['alpha'] for q in result[:k+1])
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--max-n',type=int,default=384)
    p.add_argument('--mp-scales',default='3,6,12,24,48,96')
    p.add_argument('--precisions',default='50,80')
    p.add_argument('--output',default='full_gram_results.json')
    args=p.parse_args()
    rows=[]
    n=3
    while n<=args.max_n:
        row=double_row(n)
        rows.append(row)
        print(json.dumps({'double':row}),flush=True)
        n*=2
    result=dict(status='diagnostic; complete integrals; no interval enclosure; no asymptotic conclusion',
                integral_method='finite-period cotangent and digamma jump sums, no tail truncation',
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                constants=period_constants_double(),double_rows=rows,increments=increments(rows),precision_checks=[])
    out=HERE/args.output
    out.write_text(json.dumps(result,indent=2)+'\n')
    for dps in map(int,args.precisions.split(',')):
        for n in map(int,args.mp_scales.split(',')):
            row=mp_row(n,dps)
            dbl=next(q for q in rows if q['N']==n)
            row['max_double_absolute_difference']=max(abs(float(row[key])-dbl[key]) for key in ('delta','epsilon','eta'))
            result['precision_checks'].append(row)
            print(json.dumps({'multiprecision':row}),flush=True)
            out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'increments':result['increments']}),flush=True)

if __name__=='__main__':
    main()
